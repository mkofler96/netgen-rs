//! 2D constructive solid geometry (`csg2d.hpp` / `csg2d.cpp`): solids are
//! sets of closed loops of line and rational spline edges, combined by
//! union, intersection and difference (polygon clipping after Greiner and
//! Hormann, extended to splines and degenerate cases), and turned into a
//! [`SplineGeometry2d`].
//!
//! Upstream links vertices by raw pointers; here each loop owns an arena of
//! vertices addressed by index, and a link to a vertex of another loop is a
//! [`VRef`]. Removed vertices stay in the arena. The vertex and edge
//! iterators are lazy like upstream's: each step reads the state the loop
//! body left.
//!
//! Upstream keeps the split and crossing candidates in sets ordered by
//! address; here they are ordered by loop and vertex number, which is
//! allocation order.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::point::{center2, center3};
use netgen_gprim::spline::{GeomPoint2, SplineSeg, SplineSeg3};
use netgen_gprim::{dist, dist2, math, min2, BBox, Point2, Vec2};
use netgen_mesh::Mesh;
use netgen_meshing::params::MeshingParameters;

use crate::{mesh_from_spline_2d, MeshFromSpline2dError, SplineGeometry2d, SplineSegExt};

const EPSILON: f64 = 0.000000001;
/// Default maximal mesh size (none).
pub const MAXH_DEFAULT: f64 = 1e99;

type Spline = SplineSeg3;

fn spline3(a: Point2, b: Point2, c: Point2) -> Spline {
    SplineSeg3::new(GeomPoint2::new(a, 1.0, 0.0), GeomPoint2::new(b, 1.0, 0.0), GeomPoint2::new(c, 1.0, 0.0))
}

fn spline3w(a: Point2, b: Point2, c: Point2, weight: f64) -> Spline {
    SplineSeg3 {
        p1: GeomPoint2::new(a, 1.0, 0.0),
        p2: GeomPoint2::new(b, 1.0, 0.0),
        p3: GeomPoint2::new(c, 1.0, 0.0),
        weight,
    }
}

/// `Area`: twice the signed area of the triangle `p q r`.
pub fn area(p: Point2, q: Point2, r: Point2) -> f64 {
    (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
}

/// Sets the weight of `s` so that it passes through `p` (`ComputeWeight`).
pub fn compute_weight(s: &mut Spline, p: Point2) {
    let a = s.p1.p;
    let b = s.p2.p;
    let c = s.p3.p;
    let aa = (p[1] - a[1]) * (b[0] - p[0]) - (p[0] - a[0]) * (b[1] - p[1]);
    let bb = (p[1] - c[1]) * (b[0] - p[0]) - (p[0] - c[0]) * (b[1] - p[1]);
    let det = (-aa * bb).sqrt();
    let tt = if (aa + det).abs() < EPSILON { 1.0 } else { (bb - det) / (aa + det) };
    let v = b - p;
    let dim = if v[0].abs() > v[1].abs() { 0 } else { 1 };
    let weight = (tt * (p[dim] - a[dim]) / v[dim] + 1.0 / tt * (p[dim] - c[dim]) / v[dim]).abs();
    s.weight = weight;
}

/// `CalcInverse (Mat<2,2>)` applied to `rhs`, for the matrix with columns
/// `c0`, `c1`.
fn solve2(c0: Vec2, c1: Vec2, rhs: Vec2) -> Vec2 {
    let (m00, m10, m01, m11) = (c0[0], c0[1], c1[0], c1[1]);
    let det = m00 * m11 - m01 * m10;
    if det == 0.0 {
        return Vec2::default();
    }
    let idet = 1.0 / det;
    let (i00, i01, i10, i11) = (idet * m11, -idet * m01, -idet * m10, idet * m00);
    Vec2::from([i00 * rhs[0] + i01 * rhs[1], i10 * rhs[0] + i11 * rhs[1]])
}

/// The part of `s` between `t0` and `t1` (`Split`).
fn split(s: &Spline, t0: f64, t1: f64) -> Spline {
    if t0 == 0.0 && t1 == 1.0 {
        return s.clone();
    }
    let a = if t0 != 0.0 { s.point(t0) } else { s.p1.p };
    let c = if t1 != 1.0 { s.point(t1) } else { s.p3.p };
    let tang0 = s.tangent(t0);
    let tang1 = s.tangent(t1);
    let lam = solve2(tang0, -tang1, c - a);
    let b = a + lam[0] * tang0;
    let mut res = spline3(a, b, c);
    let p = s.point(0.5 * (t0 + t1));
    compute_weight(&mut res, p);
    res
}

/// Segment intersection types (`IntersectionType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntersectionType {
    /// No intersection.
    None,
    /// Proper crossing.
    X,
    /// The start of P lies on Q.
    TQ,
    /// The start of Q lies on P.
    TP,
    /// Common start points.
    V,
    /// Overlapping in different directions.
    XOverlap,
    /// Overlapping, P inside Q.
    TOverlapQ,
    /// Overlapping, Q inside P.
    TOverlapP,
    /// Overlapping with one common point.
    VOverlap,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Label {
    None,
    Crossing,
    Bouncing,
    LeftOn,
    RightOn,
    OnOn,
    OnLeft,
    OnRight,
    DelayedCrossing,
    DelayedBouncing,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EnEx {
    Exit,
    Entry,
    Neither,
}

fn toggle(status: &mut EnEx) {
    match *status {
        EnEx::Entry => *status = EnEx::Exit,
        EnEx::Exit => *status = EnEx::Entry,
        EnEx::Neither => {}
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum IterType {
    Source,
    Intersection,
    CrossingIntersection,
    All,
}

/// Information about the edge starting at a vertex (`EdgeInfo`).
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeInfo {
    /// Control point of a spline edge.
    pub control_point: Option<Point2>,
    /// Maximal mesh size.
    pub maxh: f64,
    /// Boundary condition name ("" for none).
    pub bc: String,
}

impl Default for EdgeInfo {
    fn default() -> Self {
        Self { control_point: None, maxh: MAXH_DEFAULT, bc: String::new() }
    }
}

impl EdgeInfo {
    /// A spline edge with control point `p`.
    pub fn control(p: Point2) -> Self {
        Self { control_point: Some(p), ..Self::default() }
    }

    /// `Assign`: takes over what `other` sets.
    pub fn assign(&mut self, other: &EdgeInfo) {
        if other.control_point.is_some() {
            self.control_point = other.control_point;
        }
        if !other.bc.is_empty() {
            self.bc.clone_from(&other.bc);
        }
        if other.maxh != MAXH_DEFAULT {
            self.maxh = if other.maxh < self.maxh { other.maxh } else { self.maxh };
        }
    }
}

/// Information about a vertex (`PointInfo`).
#[derive(Clone, Debug, PartialEq)]
pub struct PointInfo {
    /// Maximal mesh size.
    pub maxh: f64,
    /// Name; named points become point elements.
    pub name: String,
}

impl Default for PointInfo {
    fn default() -> Self {
        Self { maxh: MAXH_DEFAULT, name: String::new() }
    }
}

impl PointInfo {
    /// `Assign`: the smaller size and the name if set.
    pub fn assign(&mut self, other: &PointInfo) {
        self.maxh = if other.maxh < self.maxh { other.maxh } else { self.maxh };
        if !other.name.is_empty() {
            self.name.clone_from(&other.name);
        }
    }
}

/// A vertex of another loop: the side (0: P, 1: Q), the loop and the vertex.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct VRef {
    side: u8,
    poly: u32,
    v: u32,
}

#[derive(Clone, Debug)]
struct Vertex {
    p: Point2,
    prev: usize,
    next: usize,
    pnext: Option<usize>,
    neighbour: Option<VRef>,
    lam: f64,
    is_intersection: bool,
    is_source: bool,
    label: Label,
    enex: EnEx,
    spline: Option<Spline>,
    info: EdgeInfo,
    pinfo: PointInfo,
}

impl Vertex {
    fn new(p: Point2) -> Self {
        Self {
            p,
            prev: usize::MAX,
            next: usize::MAX,
            pnext: None,
            neighbour: None,
            lam: -1.0,
            is_intersection: false,
            is_source: false,
            label: Label::None,
            enex: EnEx::Neither,
            spline: None,
            info: EdgeInfo::default(),
            pinfo: PointInfo::default(),
        }
    }
}

/// A closed loop of edges (`Loop`).
#[derive(Debug, Default)]
pub struct Loop {
    verts: Vec<Vertex>,
    first: Option<usize>,
    bbox: Option<BBox<2>>,
}

impl Clone for Loop {
    /// The copy constructor: fresh source vertices in loop order, no
    /// bounding box.
    fn clone(&self) -> Self {
        let mut l = Loop::default();
        for v in self.all() {
            l.append_vertex(&self.verts[v]);
        }
        l
    }
}

/// A lazy vertex iterator (`VertexIterator::iterator`).
struct VIter {
    root: Option<usize>,
    v: Option<usize>,
    ty: IterType,
    started: bool,
}

impl Loop {
    fn matches(&self, v: usize, ty: IterType) -> bool {
        let x = &self.verts[v];
        match ty {
            IterType::All => true,
            IterType::Source => x.is_source,
            IterType::Intersection => x.is_intersection,
            IterType::CrossingIntersection => x.is_intersection && x.label == Label::Crossing,
        }
    }

    fn viter(&self, ty: IterType, first: Option<usize>) -> VIter {
        VIter { root: first.or(self.first), v: None, ty, started: false }
    }

    /// `nextVertex` of the vertex iterator.
    fn vnext(&self, it: &mut VIter) -> Option<usize> {
        let root = it.root?;
        let mut v;
        let mut found = false;
        if it.started {
            v = it.v?;
        } else {
            it.started = true;
            v = root;
            found = self.matches(v, it.ty);
        }
        while !found {
            loop {
                v = self.verts[v].next;
                if it.ty == IterType::All || self.matches(v, it.ty) || v == root {
                    break;
                }
            }
            if v == root {
                it.root = None;
                it.v = None;
                return None;
            }
            found = self.matches(v, it.ty);
        }
        it.v = Some(v);
        Some(v)
    }

    /// All vertices, collected (for loops whose bodies do not change the
    /// list).
    fn all(&self) -> Vec<usize> {
        let mut it = self.viter(IterType::All, None);
        let mut res = Vec::new();
        while let Some(v) = self.vnext(&mut it) {
            res.push(v);
        }
        res
    }

    /// `Vertex::Insert`: a new vertex after `this`, or for `lam > -1` after
    /// the non-source vertices with smaller parameter.
    fn insert(&mut self, this: usize, p: Point2, lam: f64) -> usize {
        let mut vnew = Vertex::new(p);
        vnew.lam = lam;
        let mut current = this;
        if lam > -1.0 {
            loop {
                current = self.verts[current].next;
                if self.verts[current].is_source || self.verts[current].lam >= lam {
                    break;
                }
            }
        } else {
            current = self.verts[current].next;
        }
        let pre = self.verts[current].prev;
        if lam > -1.0 {
            vnew.info = self.verts[pre].info.clone();
        }
        let id = self.verts.len();
        vnew.prev = pre;
        vnew.next = current;
        vnew.pnext = self.verts[pre].pnext;
        self.verts.push(vnew);
        self.verts[pre].next = id;
        self.verts[current].prev = id;
        self.verts[pre].pnext = Some(id);
        id
    }

    /// `Append (p, source)`.
    fn append(&mut self, p: Point2, source: bool) -> usize {
        let vnew = match self.first {
            None => {
                let id = self.verts.len();
                let mut v = Vertex::new(p);
                v.prev = id;
                v.next = id;
                self.verts.push(v);
                self.first = Some(id);
                id
            }
            Some(f) => {
                let last = self.verts[f].prev;
                self.insert(last, p, -1.0)
            }
        };
        self.verts[vnew].is_source = source;
        if let Some(b) = &mut self.bbox {
            b.add(&p);
        }
        vnew
    }

    /// `AppendVertex`.
    fn append_vertex(&mut self, v: &Vertex) -> usize {
        let vnew = self.append(v.p, true);
        let x = &mut self.verts[vnew];
        x.info = v.info.clone();
        x.pinfo = v.pinfo.clone();
        if let Some(s) = &v.spline {
            x.spline = Some(s.clone());
        }
        if let Some(b) = &mut self.bbox {
            b.add(&v.p);
        }
        vnew
    }

    /// `Remove`.
    fn remove(&mut self, v: usize) {
        let (prev, next, pnext) = (self.verts[v].prev, self.verts[v].next, self.verts[v].pnext);
        self.verts[prev].next = next;
        self.verts[next].prev = prev;
        if self.first == Some(v) {
            self.first = pnext;
        } else {
            self.verts[prev].pnext = pnext;
        }
        self.bbox = None;
    }

    /// `Clear`.
    fn clear(&mut self) {
        self.first = None;
    }

    /// Number of vertices (`Size`).
    pub fn size(&self) -> usize {
        if self.first.is_none() {
            0
        } else {
            self.all().len()
        }
    }

    /// Sets the boundary condition of all edges (`SetBC`).
    pub fn set_bc(&mut self, bc: &str) {
        for v in self.all() {
            self.verts[v].info.bc = bc.to_owned();
        }
    }

    /// The bounding box of the vertices and control points, cached until a
    /// vertex is removed (`GetBoundingBox`).
    fn bounding_box(&mut self) -> BBox<2> {
        if self.bbox.is_none() {
            let mut b = BBox::empty();
            for v in self.all() {
                b.add(&self.verts[v].p);
                if let Some(s) = &self.verts[v].spline {
                    b.add(&s.p2.p);
                }
            }
            self.bbox = Some(b);
        }
        self.bbox.unwrap_or_else(|| unreachable!())
    }

    /// Winding test (`IsInside`).
    pub fn is_inside(&self, r: Point2) -> bool {
        let mut w = 0;
        let all = self.all();
        if all.is_empty() {
            return false;
        }
        for &v in &all {
            let n = self.verts[v].next;
            let (p0, p1) = (self.verts[v].p, self.verts[n].p);
            let w_simple = calc_side(p0, p1, r);
            match &self.verts[v].spline {
                None => w += w_simple,
                Some(s) => {
                    let mut s = s.clone();
                    let (s0, s1, s2) = (s.p1.p, s.p2.p, s.p3.p);
                    if !is_close_to_trig(&[s0, s1, s2], r, 1e-4) {
                        w += w_simple;
                    } else {
                        let old_weight = s.weight;
                        compute_weight(&mut s, r);
                        if s.weight >= old_weight {
                            w += w_simple;
                        } else {
                            w += calc_side(s0, s1, r) + calc_side(s1, s2, r);
                        }
                    }
                }
            }
        }
        w % 2 != 0
    }

    fn all_on_on(&self) -> bool {
        self.all().iter().all(|&v| self.verts[v].label == Label::OnOn)
    }

    fn no_crossing_vertex(&self, union_case: bool) -> bool {
        for v in self.all() {
            let x = &self.verts[v];
            if x.is_intersection {
                if x.label == Label::Crossing || x.label == Label::DelayedCrossing {
                    return false;
                }
                if union_case && (x.label == Label::Bouncing || x.label == Label::DelayedBouncing) {
                    return false;
                }
            }
        }
        true
    }
}

/// `CalcSide`: the winding contribution of the edge `p0 p1` for a ray from
/// `r` in positive x direction.
fn calc_side(p0: Point2, p1: Point2, r: Point2) -> i32 {
    let up = i32::from(p1[1] > p0[1]);
    if (p0[1] < r[1]) != (p1[1] < r[1]) {
        if p0[0] >= r[0] {
            if p1[0] > r[0] || (area(p0, p1, r) > 0.0) == (p1[1] > p0[1]) {
                return 2 * up - 1;
            }
        } else if p1[0] > r[0] && (area(p0, p1, r) > 0.0) == (p1[1] > p0[1]) {
            return 2 * up - 1;
        }
    }
    0
}

fn is_inside_trig(t: &[Point2; 3], r: Point2) -> bool {
    let trig = [t[0], t[1], t[2], t[0]];
    let mut w = 0;
    for i in 0..3 {
        w += calc_side(trig[i], trig[i + 1], r);
    }
    w % 2 != 0
}

fn is_close_to_trig(t: &[Point2; 3], mut r: Point2, eps: f64) -> bool {
    r += eps * (center3(&t[0], &t[1], &t[2]) - r);
    is_inside_trig(t, r)
}

fn is_left(s: &Spline, p: Point2) -> bool {
    let (a, b, c) = (s.p1.p, s.p2.p, s.p3.p);
    let is_left = area(p, a, c) > 0.0;
    if !is_close_to_trig(&[a, b, c], p, 1e-4) {
        return is_left;
    }
    let bp = p - b;
    if bp.length2() < EPSILON {
        return is_left;
    }
    let sab = area(p, a, b);
    let sbc = area(p, b, c);
    if sab.abs() < EPSILON || sbc.abs() < EPSILON {
        return is_left;
    }
    let old_weight = s.weight;
    let mut s_tmp = s.clone();
    compute_weight(&mut s_tmp, p);
    if s_tmp.weight > old_weight {
        return is_left;
    }
    let sabc = area(a, b, c);
    if sabc > 0.0 {
        sab > 0.0 && sbc > 0.0
    } else {
        !(sab < 0.0 && sbc < 0.0)
    }
}

fn classify_non_overlapping(alpha: f64, beta: f64) -> IntersectionType {
    let (mut a0, mut a01) = (false, false);
    if alpha > EPSILON && alpha < 1.0 - EPSILON {
        a01 = true;
    } else if alpha.abs() <= EPSILON {
        a0 = true;
    }
    let (mut b0, mut b01) = (false, false);
    if beta > EPSILON && beta < 1.0 - EPSILON {
        b01 = true;
    } else if beta.abs() <= EPSILON {
        b0 = true;
    }
    if a01 && b01 {
        return IntersectionType::X;
    }
    if a0 && b01 {
        return IntersectionType::TQ;
    }
    if b0 && a01 {
        return IntersectionType::TP;
    }
    if a0 && b0 {
        return IntersectionType::V;
    }
    IntersectionType::None
}

/// `ClassifyOverlappingIntersection`, with upstream's test of `alpha` where
/// `beta` is meant.
fn classify_overlapping(alpha: f64, beta: f64) -> IntersectionType {
    let (mut a0, mut a01, mut anot) = (false, false, false);
    if alpha > EPSILON && alpha < 1.0 - EPSILON {
        a01 = true;
    } else if alpha.abs() <= EPSILON {
        a0 = true;
    } else {
        anot = true;
    }
    let (mut b0, mut b01, mut bnot) = (false, false, false);
    if beta > EPSILON && beta < 1.0 - EPSILON {
        b01 = true;
    } else if alpha.abs() <= EPSILON {
        b0 = true;
    } else {
        bnot = true;
    }
    if a01 && b01 {
        return IntersectionType::XOverlap;
    }
    if anot && b01 {
        return IntersectionType::TOverlapQ;
    }
    if bnot && a01 {
        return IntersectionType::TOverlapP;
    }
    if a0 && b0 {
        return IntersectionType::VOverlap;
    }
    IntersectionType::None
}

/// Intersection of the segments `P1 P2` and `Q1 Q2` (`intersect`).
pub fn intersect(p1: Point2, p2: Point2, q1: Point2, q2: Point2, alpha: &mut f64, beta: &mut f64) -> IntersectionType {
    let ap1 = area(p1, q1, q2);
    let ap2 = area(p2, q1, q2);
    if (ap1 - ap2).abs() > EPSILON {
        let aq1 = area(q1, p1, p2);
        let aq2 = area(q2, p1, p2);
        *alpha = ap1 / (ap1 - ap2);
        *beta = aq1 / (aq1 - aq2);
        return classify_non_overlapping(*alpha, *beta);
    }
    if ap1.abs() < EPSILON {
        let dp = p2 - p1;
        let dq = q2 - q1;
        let pq = q1 - p1;
        *alpha = (pq * dp) / (dp * dp);
        *beta = -(pq * dq) / (dq * dq);
        return classify_overlapping(*alpha, *beta);
    }
    IntersectionType::None
}

fn spline_coeffs(s: &Spline, r0: Point2, r1: Point2) -> (f64, f64, f64, Vec2) {
    let (p0, p1, p2) = (s.p1.p, s.p2.p, s.p3.p);
    let vr = r1 - r0;
    let a0 = vr[1] * (p0[0] - r0[0]) - vr[0] * (p0[1] - r0[1]);
    let mut a1 = vr[1] * (p1[0] - r0[0]) - vr[0] * (p1[1] - r0[1]);
    let a2 = vr[1] * (p2[0] - r0[0]) - vr[0] * (p2[1] - r0[1]);
    a1 *= s.weight;
    (a0 - a1 + a2, a1 - 2.0 * a0, a0, vr)
}

fn intersect_spline_segment(s: &Spline, r0: Point2, r1: Point2, alpha: &mut f64, beta: &mut f64) -> IntersectionType {
    let (a_, b_, c_, vr) = spline_coeffs(s, r0, r1);
    let det = b_ * b_ - 4.0 * a_ * c_;
    if det < 0.0 {
        return IntersectionType::None;
    }
    let mut t;
    if a_.abs() > EPSILON {
        let sqrt_det = det.sqrt();
        let t1 = 1.0 / (2.0 * a_) * (-b_ + sqrt_det);
        let t2 = 1.0 / (2.0 * a_) * (-b_ - sqrt_det);
        t = if t2 < t1 { t2 } else { t1 };
        if t < *alpha {
            t = if t1 < t2 { t2 } else { t1 };
        }
    } else {
        t = -c_ / b_;
    }
    if t + EPSILON < *alpha {
        return IntersectionType::None;
    }
    *alpha = t;
    let dim = if vr[0].abs() > vr[1].abs() { 0 } else { 1 };
    *beta = 1.0 / vr[dim] * (s.point(t)[dim] - r0[dim]);
    classify_non_overlapping(*alpha, *beta)
}

fn intersect_spline_segment1(
    s: &Spline,
    r0: Point2,
    r1: Point2,
    alpha: &mut f64,
    beta: &mut f64,
    first: bool,
) -> IntersectionType {
    let (a_, b_, c_, vr) = spline_coeffs(s, r0, r1);
    let mut det = b_ * b_ - 4.0 * a_ * c_;
    if det < -EPSILON {
        return IntersectionType::None;
    }
    if det < EPSILON {
        det = 0.0;
    }
    let sqrt_det = det.sqrt();
    let mut vbeta = [0.0; 2];
    if a_.abs() > EPSILON {
        vbeta[0] = 1.0 / (2.0 * a_) * (-b_ + sqrt_det);
        vbeta[1] = 1.0 / (2.0 * a_) * (-b_ - sqrt_det);
    } else {
        vbeta[0] = -c_ / b_;
        vbeta[1] = vbeta[0];
    }
    let dim = if vr[0].abs() > vr[1].abs() { 0 } else { 1 };
    let mut valpha =
        [1.0 / vr[dim] * (s.point(vbeta[0])[dim] - r0[dim]), 1.0 / vr[dim] * (s.point(vbeta[1])[dim] - r0[dim])];
    let mut vtype = [classify_non_overlapping(valpha[0], vbeta[0]), classify_non_overlapping(valpha[1], vbeta[1])];
    if valpha[0] > valpha[1] {
        valpha.swap(0, 1);
        vbeta.swap(0, 1);
        vtype.swap(0, 1);
    }
    let mut choice = 0;
    if !first {
        if vtype[0] == IntersectionType::None && vtype[1] != IntersectionType::None {
            choice = 1;
        }
        if valpha[0] < *alpha + EPSILON {
            choice = 1;
        }
    }
    if valpha[choice] < *alpha + EPSILON {
        return IntersectionType::None;
    }
    *alpha = valpha[choice];
    *beta = vbeta[choice];
    vtype[choice]
}

fn is_overlapping(p: &Spline, s: &Spline, alpha: &mut f64, beta: &mut f64, typ: &mut IntersectionType) -> bool {
    let p_mid = center2(&p.p1.p, &p.p3.p);
    let s_mid = center2(&s.p1.p, &s.p3.p);
    let mut lam0 = -1e3 * EPSILON;
    let mut lam1 = -1e3 * EPSILON;
    let mut lam2 = -1e3 * EPSILON;
    let mut lam3 = -1e3 * EPSILON;
    *alpha = -1e8;
    *beta = -1e8;
    let mut alpha_mid = -1e8;
    let mut beta_mid = -1e8;
    if dist(&s.p1.p, &p.p1.p) < EPSILON {
        lam0 = 0.0;
        *alpha = 0.0;
    } else if dist(&s.p1.p, &p.p3.p) < EPSILON {
        lam0 = 0.0;
        *alpha = 1.0;
    } else {
        intersect_spline_segment1(p, s.p1.p, p_mid, &mut lam0, alpha, true);
    }
    if dist(&p.p1.p, &s.p1.p) < EPSILON {
        lam1 = 0.0;
        *beta = 0.0;
    } else if dist(&p.p1.p, &s.p3.p) < EPSILON {
        lam1 = 0.0;
        *beta = 1.0;
    } else {
        intersect_spline_segment1(s, p.p1.p, s_mid, &mut lam1, beta, true);
    }
    intersect_spline_segment1(p, s.point(0.4), p_mid, &mut lam2, &mut alpha_mid, true);
    intersect_spline_segment1(s, p.point(0.4), s_mid, &mut lam3, &mut beta_mid, true);
    let tang0 = s.tangent(0.);
    let tang1 = p.tangent(*alpha);
    let mut err = tang0 * tang1;
    err *= err;
    err *= 1.0 / (tang0.length2() * tang1.length2());
    let eps = 1e3 * EPSILON;
    if lam0.abs() > eps || lam1.abs() > eps || lam2.abs() > eps || lam3.abs() > eps {
        return false;
    }
    if (1.0 - err).abs() > eps {
        return false;
    }
    *typ = classify_overlapping(*alpha, *beta);
    true
}

fn intersect_trig(p0: Point2, p1: Point2, trig: &[Point2; 3]) -> bool {
    let lt = [trig[0], trig[1], trig[2], trig[0]];
    let (mut alpha, mut beta) = (0.0, 0.0);
    (0..3).any(|i| intersect(p0, p1, lt[i], lt[i + 1], &mut alpha, &mut beta) != IntersectionType::None)
}

fn intersect_trigs(trig0: &[Point2; 3], trig1: &[Point2; 3]) -> bool {
    let lt0 = [trig0[0], trig0[1], trig0[2], trig0[0]];
    for i in 0..3 {
        if intersect_trig(lt0[i], lt0[i + 1], trig1) {
            return true;
        }
        if is_inside_trig(trig0, trig1[i]) {
            return true;
        }
        if is_inside_trig(trig1, trig0[i]) {
            return true;
        }
    }
    false
}

fn hull(s: &Spline) -> [Point2; 3] {
    [s.p1.p, s.p2.p, s.p3.p]
}

#[allow(clippy::too_many_arguments)]
fn bisect_intersect(p: &Spline, s: &Spline, t: &mut [f64; 2], u: &mut [f64; 2], depth: i32) -> bool {
    if depth == 0 {
        u[0] = u[1];
        t[0] = t[1];
        return true;
    }
    let side = depth % 2 == 0;
    let (lam, lam_other) = if side { (*t, *u) } else { (*u, *t) };
    let spline = if side { p } else { s };
    let spline_other = if side { s } else { p };
    let lam_mid = 0.5 * (lam[0] + lam[1]);
    let left = split(spline, lam[0], lam_mid);
    let right = split(spline, lam_mid, lam[1]);
    let curr = split(spline_other, lam_other[0], lam_other[1]);
    let mut left_hit = intersect_trigs(&hull(&left), &hull(&curr));
    let right_hit = intersect_trigs(&hull(&right), &hull(&curr));
    if !left_hit && !right_hit {
        return false;
    }
    let set = |t: &mut [f64; 2], u: &mut [f64; 2], i: usize, v: f64| {
        if side {
            t[i] = v;
        } else {
            u[i] = v;
        }
    };
    if left_hit && right_hit {
        let temp_lam = lam[1];
        set(t, u, 1, lam_mid);
        let mut t_ = *t;
        let mut u_ = *u;
        if bisect_intersect(p, s, &mut t_, &mut u_, depth + 1) {
            *t = t_;
            *u = u_;
            return true;
        }
        set(t, u, 1, temp_lam);
        left_hit = false;
    }
    if left_hit {
        set(t, u, 1, lam_mid);
    } else {
        set(t, u, 0, lam_mid);
    }
    bisect_intersect(p, s, t, u, depth + 1)
}

fn newton_intersect(p: &Spline, s: &Spline, alpha: &mut f64, beta: &mut f64) {
    let (p0, dp, _) = p.derivatives(*alpha);
    let (s0, ds, _) = s.derivatives(*beta);
    let h = solve2(dp, -ds, s0 - p0);
    *alpha += h[0];
    *beta += h[1];
}

/// Intersection of two splines (`Intersect (Spline, Spline)`).
fn intersect_splines(p: &Spline, s: &Spline, alpha: &mut f64, beta: &mut f64) -> IntersectionType {
    if !intersect_trigs(&hull(p), &hull(s)) {
        return IntersectionType::None;
    }
    {
        let mut alpha_ = *alpha;
        let mut beta_ = *beta;
        let mut overlap_type = IntersectionType::None;
        if is_overlapping(p, s, &mut alpha_, &mut beta_, &mut overlap_type) {
            *alpha = alpha_;
            *beta = beta_;
            return overlap_type;
        }
    }
    let have_intersection;
    if *alpha > 0.0 {
        // one intersection found already
        let p_ = spline3w(p.p3.p, p.p2.p, p.p1.p, p.weight);
        let mut t = [0.0, 1.0 - *alpha];
        let mut u = [0.0, 1.0];
        have_intersection = bisect_intersect(&p_, s, &mut t, &mut u, -50);
        *alpha = 1.0 - t[0];
        *beta = u[0];
    } else {
        let mut t = [*alpha, 1.0];
        let mut u = [*beta, 1.0];
        have_intersection = bisect_intersect(p, s, &mut t, &mut u, -50);
        *alpha = t[0];
        *beta = u[0];
    }
    if have_intersection {
        for _ in 0..10 {
            newton_intersect(p, s, alpha, beta);
        }
        return classify_non_overlapping(*alpha, *beta);
    }
    IntersectionType::None
}

/// The two solids (or loops) being intersected; side 0 is P, side 1 is Q.
struct Sides<'a> {
    s: [&'a mut Vec<Loop>; 2],
}

impl Sides<'_> {
    fn v(&self, r: VRef) -> &Vertex {
        &self.s[r.side as usize][r.poly as usize].verts[r.v as usize]
    }
    fn vm(&mut self, r: VRef) -> &mut Vertex {
        &mut self.s[r.side as usize][r.poly as usize].verts[r.v as usize]
    }
    fn lp(&mut self, r: VRef) -> &mut Loop {
        &mut self.s[r.side as usize][r.poly as usize]
    }
    fn at(r: VRef, v: usize) -> VRef {
        VRef { v: v as u32, ..r }
    }
    fn next(&self, r: VRef) -> VRef {
        Self::at(r, self.v(r).next)
    }
    fn prev(&self, r: VRef) -> VRef {
        Self::at(r, self.v(r).prev)
    }
    fn insert(&mut self, r: VRef, p: Point2, lam: f64) -> VRef {
        let v = self.lp(r).insert(r.v as usize, p, lam);
        Self::at(r, v)
    }
    fn link(&mut self, a: VRef, b: VRef) {
        let x = self.vm(a);
        x.neighbour = Some(b);
        x.is_intersection = true;
        let y = self.vm(b);
        y.neighbour = Some(a);
        y.is_intersection = true;
    }
    fn nb(&self, r: VRef) -> VRef {
        self.v(r).neighbour.expect("intersection vertex without neighbour")
    }

    /// `intersect (Edge, Edge)`.
    fn intersect_edges(&self, ep: (VRef, VRef), eq: (VRef, VRef), alpha: &mut f64, beta: &mut f64) -> IntersectionType {
        let (p1, p2) = (self.v(ep.0).p, self.v(ep.1).p);
        let (q1, q2) = (self.v(eq.0).p, self.v(eq.1).p);
        match (&self.v(ep.0).spline, &self.v(eq.0).spline) {
            (Some(sp), Some(sq)) => intersect_splines(sp, sq, alpha, beta),
            (Some(sp), None) => intersect_spline_segment(sp, q1, q2, alpha, beta),
            (None, Some(sq)) => intersect_spline_segment1(sq, p1, p2, alpha, beta, false),
            (None, None) => intersect(p1, p2, q1, q2, alpha, beta),
        }
    }

    /// `AddIntersectionPoint`.
    fn add_intersection_point(
        &mut self,
        ep: (VRef, VRef),
        eq: (VRef, VRef),
        i: IntersectionType,
        alpha: f64,
        beta: f64,
    ) {
        let (p1, q1) = (ep.0, eq.0);
        match i {
            IntersectionType::X => {
                let ip = match &self.v(p1).spline {
                    Some(s) => s.point(alpha),
                    None => self.v(p1).p + alpha * (self.v(ep.1).p - self.v(p1).p),
                };
                let i_p = self.insert(p1, ip, alpha);
                let i_q = self.insert(q1, ip, beta);
                self.link(i_p, i_q);
            }
            IntersectionType::XOverlap => {
                let pp = self.v(p1).p;
                let i_q = self.insert(q1, pp, beta);
                self.link(p1, i_q);
                let qp = self.v(q1).p;
                let i_p = self.insert(p1, qp, alpha);
                self.link(i_p, q1);
            }
            IntersectionType::TQ | IntersectionType::TOverlapQ => {
                let pp = self.v(p1).p;
                let i_q = self.insert(q1, pp, beta);
                self.link(p1, i_q);
            }
            IntersectionType::TP | IntersectionType::TOverlapP => {
                let qp = self.v(q1).p;
                let i_p = self.insert(p1, qp, alpha);
                self.link(i_p, q1);
            }
            IntersectionType::V | IntersectionType::VOverlap => self.link(p1, q1),
            IntersectionType::None => {}
        }
    }

    /// `ComputeIntersections (Edge, Loop)` with loop `q` of side 1.
    fn compute_intersections_edge(&mut self, ep: (VRef, VRef), q: u32) {
        let qr = VRef { side: 1, poly: q, v: 0 };
        let Some(root) = self.s[1][q as usize].first else { return };
        let next_source = |sides: &Sides<'_>, c: usize| -> usize {
            let l = &sides.s[1][q as usize];
            let mut c = c;
            loop {
                c = l.verts[c].next;
                if l.verts[c].is_source {
                    return c;
                }
            }
        };
        let mut one = root;
        let mut two = next_source(self, one);
        if two == one {
            return;
        }
        loop {
            let eq = (Self::at(qr, one), Self::at(qr, two));
            let mut alpha = -EPSILON;
            let mut beta = -EPSILON;
            let mut i = self.intersect_edges(ep, eq, &mut alpha, &mut beta);
            self.add_intersection_point(ep, eq, i, alpha, beta);
            if i == IntersectionType::X && (self.v(ep.0).spline.is_some() || self.v(eq.0).spline.is_some()) {
                let mut alpha1 = alpha + 1e2 * EPSILON;
                let mut beta1 = 0.0;
                i = self.intersect_edges(ep, eq, &mut alpha1, &mut beta1);
                if i != IntersectionType::None && alpha + EPSILON < alpha1 {
                    let alpha_mid = 0.5 * (alpha + alpha1);
                    let beta_mid = 0.5 * (beta + beta1);
                    let mp = if let Some(s) = self.v(ep.0).spline.clone() {
                        let mp = s.point(alpha_mid);
                        self.insert(ep.0, mp, alpha_mid);
                        mp
                    } else {
                        self.v(eq.0).spline.as_ref().unwrap_or_else(|| unreachable!()).point(beta_mid)
                    };
                    if self.v(eq.0).spline.is_some() {
                        self.insert(eq.0, mp, beta_mid);
                    }
                    self.add_intersection_point(ep, eq, i, alpha1, beta1);
                }
            }
            if two == root {
                return;
            }
            one = two;
            two = next_source(self, one);
        }
    }

    /// `ComputeIntersections (Solid2d, Solid2d)`: every source edge of P
    /// with every loop of Q, then the splines split at the new vertices.
    fn compute_intersections(&mut self) {
        for l1 in 0..self.s[0].len() {
            let Some(root) = self.s[0][l1].first else { continue };
            let pr = VRef { side: 0, poly: l1 as u32, v: 0 };
            let next_source = |sides: &Sides<'_>, c: usize| -> usize {
                let l = &sides.s[0][l1];
                let mut c = c;
                loop {
                    c = l.verts[c].next;
                    if l.verts[c].is_source {
                        return c;
                    }
                }
            };
            let mut one = root;
            let mut two = next_source(self, one);
            if two == one {
                continue;
            }
            loop {
                let ep = (Self::at(pr, one), Self::at(pr, two));
                for l2 in 0..self.s[1].len() {
                    self.compute_intersections_edge(ep, l2 as u32);
                }
                if two == root {
                    break;
                }
                one = two;
                two = next_source(self, one);
            }
        }
        for side in 0..2 {
            for l in self.s[side].iter_mut() {
                split_splines(l);
            }
        }
    }
}

/// `RemoveDuplicates`: drops vertices coinciding with their successor.
fn remove_duplicates(poly: &mut Loop) {
    let Some(first) = poly.first else { return };
    let mut last = poly.verts[first].prev;
    for v in poly.all() {
        if dist2(&poly.verts[v].p, &poly.verts[last].p) < EPSILON * EPSILON {
            poly.remove(last);
        }
        last = v;
    }
}

/// `SplitSplines`: splines with intersection vertices become one spline
/// per piece.
fn split_splines(l: &mut Loop) {
    let mut it = l.viter(IterType::Source, None);
    while let Some(v) = l.vnext(&mut it) {
        let Some(ori) = l.verts[v].spline.clone() else { continue };
        let mut curr = v;
        loop {
            let next = l.verts[curr].next;
            if !l.verts[curr].is_source || !l.verts[next].is_source {
                let t0 = if l.verts[curr].is_source { 0.0 } else { l.verts[curr].lam };
                let t1 = if l.verts[next].is_source { 1.0 } else { l.verts[next].lam };
                let c = &mut l.verts[curr];
                c.spline = Some(split(&ori, t0, t1));
                c.lam = -1.0;
                c.is_source = true;
            }
            curr = next;
            if l.verts[curr].is_source {
                break;
            }
        }
    }
    remove_duplicates(l);
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RelPos {
    Left,
    Right,
    IsPm,
    IsPp,
}

fn oracle_decide(s1: f64, s2: f64, s3: f64) -> RelPos {
    if s3 > 0.0 {
        if s1 > 0.0 && s2 > 0.0 {
            RelPos::Left
        } else {
            RelPos::Right
        }
    } else if s1 < 0.0 && s2 < 0.0 {
        RelPos::Right
    } else {
        RelPos::Left
    }
}

impl Sides<'_> {
    /// The position of the neighbour's predecessor (`prev`) or successor
    /// relative to the corner `P1 P2 P3` (`oracle`).
    fn oracle(&self, prev: bool, p2: VRef) -> RelPos {
        let nb = self.nb(p2);
        let q = if prev { self.prev(nb) } else { self.next(nb) };
        let sq = if prev { self.v(q).spline.is_some() } else { self.v(self.prev(q)).spline.is_some() };
        let p1 = self.prev(p2);
        let p3 = self.next(p2);
        if self.v(p1).is_intersection && self.v(p1).neighbour == Some(q) {
            return RelPos::IsPm;
        }
        if self.v(p3).is_intersection && self.v(p3).neighbour == Some(q) {
            return RelPos::IsPp;
        }
        let (vq, vp1, vp2, vp3) = (self.v(q), self.v(p1), self.v(p2), self.v(p3));
        if vp1.spline.is_none() && vp2.spline.is_none() && vq.spline.is_none() {
            let s1 = area(vq.p, vp1.p, vp2.p);
            let s2 = area(vq.p, vp2.p, vp3.p);
            let s3 = area(vp1.p, vp2.p, vp3.p);
            return oracle_decide(s1, s2, s3);
        }
        let mut qt = vq.p;
        let mut p1t = vp1.p;
        let mut p3t = vp3.p;
        // upstream reads Q's spline whenever sq is set; it is only used
        // below when Q has one
        if sq {
            if let Some(s) = &vq.spline {
                qt = s.p2.p;
            }
        }
        if let Some(s) = &vp1.spline {
            p1t = s.p2.p;
        }
        if let Some(s) = &vp2.spline {
            p3t = s.p2.p;
        }
        if vp1.spline.is_none() && vp2.spline.is_none() && vq.spline.is_some() {
            // oracle_spline_q
            let mut s1 = area(qt, vp1.p, vp2.p);
            let mut s2 = area(qt, vp2.p, vp3.p);
            let s3 = area(vp1.p, vp2.p, vp3.p);
            if s1.abs() < EPSILON {
                s1 = area(vq.p, vp1.p, vp2.p);
            }
            if s2.abs() < EPSILON {
                s2 = area(vq.p, vp2.p, vp3.p);
            }
            return oracle_decide(s1, s2, s3);
        }
        if (vp1.spline.is_some() || vp2.spline.is_none()) && vq.spline.is_none() {
            // oracle_spline_p
            let mut s1 = area(vq.p, p1t, vp2.p);
            let mut s2 = area(vq.p, vp2.p, p3t);
            if s1.abs() < EPSILON {
                p1t = vp1.p;
                s1 = area(vq.p, p1t, vp2.p);
            }
            if s2.abs() < EPSILON {
                p3t = vp3.p;
                s2 = area(vq.p, vp2.p, p3t);
            }
            let s3 = area(p1t, vp2.p, p3t);
            return oracle_decide(s1, s2, s3);
        }
        // oracle_spline
        let squ = if prev { vq.spline.as_ref() } else { self.v(self.prev(q)).spline.as_ref() };
        let qt = squ.expect("spline of Q").p2.p;
        let mut p1t = vp1.p;
        let mut p3t = vp3.p;
        if let Some(s) = &vp1.spline {
            p1t = s.p2.p;
        }
        if let Some(s) = &vp2.spline {
            p3t = s.p2.p;
        }
        let mut s1 = area(qt, p1t, vp2.p);
        let mut s2 = area(qt, vp2.p, p3t);
        let s3 = area(p1t, vp2.p, p3t);
        if s1.abs() < EPSILON {
            s1 = match &vp1.spline {
                Some(s) => {
                    if is_left(s, vq.p) {
                        1.0
                    } else {
                        -1.0
                    }
                }
                None => area(vq.p, vp1.p, vp2.p),
            };
        }
        if s2.abs() < EPSILON {
            s2 = match &vp2.spline {
                Some(s) => {
                    if is_left(s, vq.p) {
                        1.0
                    } else {
                        -1.0
                    }
                }
                None => area(vq.p, vp2.p, vp3.p),
            };
        }
        oracle_decide(s1, s2, s3)
    }

    /// The intersection vertices of loop `poly` on `side`, iterated lazily
    /// from `start`.
    fn intersections(&self, side: usize, poly: usize, start: Option<usize>) -> Vec<usize> {
        let l = &self.s[side][poly];
        let mut it = l.viter(IterType::Intersection, start);
        let mut res = Vec::new();
        while let Some(v) = l.vnext(&mut it) {
            res.push(v);
        }
        res
    }

    fn is_inside_any(&self, side: usize, r: Point2) -> bool {
        let mut inside = false;
        for q in self.s[side].iter() {
            if q.is_inside(r) {
                inside = !inside;
            }
        }
        inside
    }

    /// `getNonIntersectionPoint`.
    fn non_intersection_point(&self, side: usize, poly: usize) -> Point2 {
        let l = &self.s[side][poly];
        let all = l.all();
        for &v in &all {
            if !l.verts[v].is_intersection {
                return l.verts[v].p;
            }
        }
        for &v in &all {
            let r = VRef { side: side as u8, poly: poly as u32, v: v as u32 };
            let nb = self.nb(r);
            let next_nb = self.v(self.next(r)).neighbour;
            if next_nb != Some(self.prev(nb)) && next_nb != Some(self.next(nb)) {
                return center2(&l.verts[v].p, &self.v(self.next(r)).p);
            }
        }
        panic!("no point found");
    }

    /// `getNonIntersectionVertex`: may insert a vertex.
    fn non_intersection_vertex(&mut self, side: usize, poly: usize) -> Option<usize> {
        let all = self.s[side][poly].all();
        for &v in &all {
            if !self.s[side][poly].verts[v].is_intersection {
                return Some(v);
            }
        }
        for &v in &all {
            let r = VRef { side: side as u8, poly: poly as u32, v: v as u32 };
            let nb = self.nb(r);
            let next_nb = self.v(self.next(r)).neighbour;
            if next_nb != Some(self.prev(nb)) && next_nb != Some(self.next(nb)) {
                let l = &mut self.s[side][poly];
                let info = l.verts[v].info.clone();
                if let Some(s) = l.verts[v].spline.clone() {
                    let p = s.point(0.5);
                    l.verts[v].spline = Some(split(&s, 0.0, 0.5));
                    let vnew = l.insert(v, p, -1.0);
                    l.verts[vnew].info = info;
                    l.verts[vnew].spline = Some(split(&s, 0.5, 1.0));
                    return Some(vnew);
                }
                let p = center2(&l.verts[v].p, &l.verts[l.verts[v].next].p);
                let vnew = l.insert(v, p, -1.0);
                l.verts[vnew].info = info;
                return Some(vnew);
            }
        }
        None
    }

    /// `LabelIntersections`: classifies the intersection vertices, collects
    /// the loops without crossings into `rr`, and marks entries and exits.
    fn label_intersections(&mut self, rr: &mut Vec<Loop>, union: bool) {
        // phase 1: classify each intersection
        for pi in 0..self.s[0].len() {
            for i in self.intersections(0, pi, None) {
                let r = VRef { side: 0, poly: pi as u32, v: i as u32 };
                let qm = self.oracle(true, r);
                let qp = self.oracle(false, r);
                use RelPos::{IsPm, IsPp, Left, Right};
                let x = &mut self.vm(r).label;
                if (qm == Left && qp == Right) || (qm == Right && qp == Left) {
                    *x = Label::Crossing;
                }
                if (qm == Left && qp == Left) || (qm == Right && qp == Right) {
                    *x = Label::Bouncing;
                }
                if (qp == IsPp && qm == Right) || (qm == IsPp && qp == Right) {
                    *x = Label::LeftOn;
                }
                if (qp == IsPp && qm == Left) || (qm == IsPp && qp == Left) {
                    *x = Label::RightOn;
                }
                if (qp == IsPp && qm == IsPm) || (qm == IsPp && qp == IsPm) {
                    *x = Label::OnOn;
                }
                if (qm == IsPm && qp == Right) || (qp == IsPm && qm == Right) {
                    *x = Label::OnLeft;
                }
                if (qm == IsPm && qp == Left) || (qp == IsPm && qm == Left) {
                    *x = Label::OnRight;
                }
            }
        }
        // phase 2: delayed crossings and bouncings of overlapping chains
        for pi in 0..self.s[0].len() {
            let l = &self.s[0][pi];
            let mut it = l.viter(IterType::Intersection, None);
            while let Some(i0) = self.s[0][pi].vnext(&mut it) {
                let l = &mut self.s[0][pi];
                let lab = l.verts[i0].label;
                if lab == Label::LeftOn || lab == Label::RightOn {
                    let x = if lab == Label::LeftOn { RelPos::Left } else { RelPos::Right };
                    let xv = i0;
                    let mut i = i0;
                    loop {
                        l.verts[i].label = Label::None;
                        i = l.verts[i].next;
                        if l.verts[i].label != Label::OnOn {
                            break;
                        }
                    }
                    let y = if l.verts[i].label == Label::OnLeft { RelPos::Left } else { RelPos::Right };
                    let chain = if x != y { Label::DelayedCrossing } else { Label::DelayedBouncing };
                    l.verts[xv].label = chain;
                    l.verts[i].label = chain;
                }
            }
        }
        // copy labels to the neighbours
        for pi in 0..self.s[0].len() {
            for i in self.intersections(0, pi, None) {
                let r = VRef { side: 0, poly: pi as u32, v: i as u32 };
                let lab = self.v(r).label;
                let nb = self.nb(r);
                self.vm(nb).label = lab;
            }
        }

        // phase 3: loops without crossings
        let mut no_intersection: [HashSet<usize>; 2] = [HashSet::new(), HashSet::new()];
        let mut identical: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for i in 0..2 {
            let other = 1 - i;
            for pi in 0..self.s[i].len() {
                if self.s[i][pi].no_crossing_vertex(union) {
                    no_intersection[i].insert(pi);
                    if self.s[i][pi].all_on_on() {
                        identical[i].push(pi);
                    } else {
                        let p = self.non_intersection_point(i, pi);
                        let is_inside = self.is_inside_any(other, p);
                        if is_inside ^ union {
                            rr.push(self.s[i][pi].clone());
                        }
                    }
                }
            }
        }
        for &p in &identical[0] {
            let pfirst = self.s[0][p].first.expect("empty loop");
            let pfirst_p = self.s[0][p].verts[pfirst].p;
            let mut p_is_hole = false;
            for (k, pp) in self.s[0].iter().enumerate() {
                if k != p && pp.first.is_some() && pp.is_inside(pfirst_p) {
                    p_is_hole = !p_is_hole;
                }
            }
            let target = self.v(VRef { side: 0, poly: p as u32, v: pfirst as u32 }).neighbour;
            'q: for &q in &identical[1] {
                for v in self.s[1][q].all() {
                    if Some(VRef { side: 1, poly: q as u32, v: v as u32 }) == target {
                        let qfirst = self.s[1][q].first.expect("empty loop");
                        let qfirst_p = self.s[1][q].verts[qfirst].p;
                        let mut q_is_hole = false;
                        for (k, qq) in self.s[1].iter().enumerate() {
                            if k != q && qq.first.is_some() && qq.is_inside(qfirst_p) {
                                q_is_hole = !q_is_hole;
                            }
                        }
                        if p_is_hole == q_is_hole {
                            rr.push(self.s[0][p].clone());
                        }
                        break 'q;
                    }
                }
            }
        }

        // phase 4: entry/exit marking
        let mut split: [BTreeSet<VRef>; 2] = [BTreeSet::new(), BTreeSet::new()];
        let mut crossing: [BTreeSet<VRef>; 2] = [BTreeSet::new(), BTreeSet::new()];
        for i in 0..2 {
            let other = 1 - i;
            for pi in 0..self.s[i].len() {
                if no_intersection[i].contains(&pi) {
                    continue;
                }
                let v = self.non_intersection_vertex(i, pi);
                let vp = self.s[i][pi].verts[v.expect("no vertex found")].p;
                let mut status = EnEx::Entry;
                for q in self.s[other].iter() {
                    if q.is_inside(vp) {
                        toggle(&mut status);
                    }
                }
                let mut first_chain_vertex = true;
                let l = &self.s[i][pi];
                let mut it = l.viter(IterType::Intersection, v);
                while let Some(iv) = self.s[i][pi].vnext(&mut it) {
                    let r = VRef { side: i as u8, poly: pi as u32, v: iv as u32 };
                    let x = &mut self.s[i][pi].verts[iv];
                    if x.label == Label::Crossing {
                        x.enex = status;
                        toggle(&mut status);
                    }
                    if x.label == Label::Bouncing && ((status == EnEx::Exit) ^ union) {
                        split[i].insert(r);
                    }
                    if x.label == Label::DelayedCrossing {
                        x.enex = status;
                        if first_chain_vertex {
                            if (status == EnEx::Exit) ^ union {
                                x.label = Label::Crossing;
                            }
                            first_chain_vertex = false;
                        } else {
                            if (status == EnEx::Entry) ^ union {
                                x.label = Label::Crossing;
                            }
                            first_chain_vertex = true;
                            toggle(&mut status);
                        }
                    }
                    if x.label == Label::DelayedBouncing {
                        x.enex = status;
                        if first_chain_vertex {
                            if (status == EnEx::Exit) ^ union {
                                crossing[i].insert(r);
                            }
                            first_chain_vertex = false;
                        } else {
                            if (status == EnEx::Entry) ^ union {
                                crossing[i].insert(r);
                            }
                            first_chain_vertex = true;
                        }
                        toggle(&mut status);
                    }
                }
            }
        }

        // split vertex pairs
        let split0: Vec<VRef> = split[0].iter().copied().collect();
        for i_p in split0 {
            let i_q = self.nb(i_p);
            if !split[1].contains(&i_q) {
                continue;
            }
            let tangent_or = |sides: &Sides<'_>, edge_start: VRef, other: VRef| -> Point2 {
                match &sides.v(edge_start).spline {
                    Some(s) => s.p2.p,
                    None => sides.v(other).p,
                }
            };
            let p_prev = tangent_or(self, self.prev(i_p), self.prev(i_p));
            let p_next = tangent_or(self, i_p, self.next(i_p));
            let q_prev = tangent_or(self, self.prev(i_q), self.prev(i_q));
            let q_next = tangent_or(self, i_q, self.next(i_q));
            let s_p = area(p_prev, self.v(i_p).p, p_next);
            let s_q = area(q_prev, self.v(i_q).p, q_next);
            let (pp, plam) = (self.v(i_p).p, self.v(i_p).lam);
            let v_p = self.insert(i_p, pp, plam);
            let (sp, pinfo) = (self.v(i_p).spline.clone(), self.v(i_p).pinfo.clone());
            self.vm(v_p).spline = sp;
            self.vm(v_p).pinfo = pinfo;
            let (qp, qlam) = (self.v(i_q).p, self.v(i_q).lam);
            let v_q = self.insert(i_q, qp, qlam);
            let (sq, qinfo) = (self.v(i_q).spline.clone(), self.v(i_q).pinfo.clone());
            self.vm(v_q).spline = sq;
            self.vm(v_q).pinfo = qinfo;
            if s_p * s_q > 0.0 {
                self.link(i_p, v_q);
                self.link(i_q, v_p);
            } else {
                self.link(v_p, v_q);
            }
            let (a, b) = if union { (EnEx::Entry, EnEx::Exit) } else { (EnEx::Exit, EnEx::Entry) };
            self.vm(i_p).enex = a;
            self.vm(v_p).enex = b;
            self.vm(i_q).enex = a;
            self.vm(v_q).enex = b;
            for r in [i_p, v_p, i_q, v_q] {
                self.vm(r).label = Label::Crossing;
            }
        }
        for i_p in crossing[0].iter().copied().collect::<Vec<_>>() {
            let i_q = self.nb(i_p);
            if crossing[1].contains(&i_q) {
                self.vm(i_p).label = Label::Crossing;
                self.vm(i_q).label = Label::Crossing;
            }
        }
    }

    /// `CreateResult`: traces the result loops from the crossing vertices
    /// of P.
    fn create_result(&mut self, rr: &mut Vec<Loop>, union: bool) {
        for pi in 0..self.s[0].len() {
            let l = &self.s[0][pi];
            let mut it = l.viter(IterType::CrossingIntersection, None);
            while let Some(iv) = self.s[0][pi].vnext(&mut it) {
                let start = VRef { side: 0, poly: pi as u32, v: iv as u32 };
                let mut r = Loop::default();
                let mut v = start;
                self.vm(v).is_intersection = false;
                loop {
                    let mut status = self.v(v).enex;
                    toggle(&mut status);
                    while self.v(v).enex != status {
                        let vnew = r.append_vertex(self.v(v));
                        if (status == EnEx::Exit) ^ union {
                            let x = self.v(v).clone();
                            let y = &mut r.verts[vnew];
                            y.info = x.info;
                            y.pinfo = x.pinfo;
                            y.spline = x.spline;
                            v = self.next(v);
                            self.vm(v).is_intersection = false;
                        } else {
                            v = self.prev(v);
                            let x = self.v(v).clone();
                            let y = &mut r.verts[vnew];
                            y.spline = x.spline.map(|s| spline3w(s.p3.p, s.p2.p, s.p1.p, s.weight));
                            y.info = x.info;
                            y.pinfo = x.pinfo;
                            self.vm(v).is_intersection = false;
                        }
                        if v == start {
                            break;
                        }
                    }
                    if v != start {
                        v = self.nb(v);
                        self.vm(v).is_intersection = false;
                    }
                    if v == start {
                        break;
                    }
                }
                rr.push(r);
            }
        }
    }
}

/// `ClipSolids`: union (`+`), intersection (`*`) or difference (`-`).
fn clip_solids(mut s1: Solid2d, mut s2: Solid2d, op: char) -> Solid2d {
    let intersect = op == '*' || op == '-';
    let mut res = Solid2d { name: s1.name.clone(), ..Solid2d::default() };
    let n1 = s1.polys.len();
    let n2 = s2.polys.len();
    let mut res_polys: Vec<Loop> = Vec::new();

    let s1_box = s1.bounding_box();
    let mut tree1: BoxTree<2, usize> = BoxTree::from_bbox(&s1_box);
    for li in 0..n1 {
        let b = s1.polys[li].bounding_box();
        tree1.insert_bbox(&b, li);
    }
    let s2_box = s2.bounding_box();
    let mut tree2: BoxTree<2, usize> = BoxTree::from_bbox(&s2.bounding_box());
    for li in 0..n2 {
        let b = s2.polys[li].bounding_box();
        tree2.insert_bbox(&b, li);
    }

    for li in 0..n1 {
        let b = s1.polys[li].bounding_box();
        let mut have = false;
        tree2.get_first_intersecting(b.pmin(), b.pmax(), |_| {
            have = true;
            true
        });
        if !have {
            if op == '+' || op == '-' {
                res_polys.push(std::mem::take(&mut s1.polys[li]));
            } else {
                s1.polys[li].clear();
            }
        }
    }
    for li in 0..n1 {
        while s1.polys.len() > li && s1.polys[li].size() == 0 {
            s1.polys.swap_remove(li);
        }
    }
    for li in 0..n2 {
        let b = s2.polys[li].bounding_box();
        let mut have = false;
        tree1.get_first_intersecting(b.pmin(), b.pmax(), |_| {
            have = true;
            true
        });
        if !have {
            if op == '+' {
                res_polys.push(std::mem::take(&mut s2.polys[li]));
            } else {
                s2.polys[li].clear();
            }
        }
    }
    for li in 0..n2 {
        while s2.polys.len() > li && s2.polys[li].size() == 0 {
            s2.polys.swap_remove(li);
        }
    }
    if s1.polys.is_empty() || s2.polys.is_empty() {
        res.polys = res_polys;
        return res;
    }

    if op == '-' {
        let mut b = s1_box;
        b.add(s2_box.pmin());
        b.add(s2_box.pmax());
        b.increase(2.0);
        let (pmin, pmax) = (*b.pmin(), *b.pmax());
        let mut r = Loop::default();
        r.append(Point2::from([pmin[0], pmin[1]]), false);
        r.append(Point2::from([pmax[0], pmin[1]]), false);
        r.append(Point2::from([pmax[0], pmax[1]]), false);
        r.append(Point2::from([pmin[0], pmax[1]]), false);
        r.set_bc("JUST_FOR_CLIPPING");
        s2.polys.push(r.clone());
    }
    for s in [&mut s1, &mut s2] {
        for poly in &mut s.polys {
            for v in poly.all() {
                let x = &mut poly.verts[v];
                x.is_source = true;
                x.neighbour = None;
                x.lam = -1.0;
                x.is_intersection = false;
                x.label = Label::None;
                x.enex = EnEx::Neither;
            }
        }
    }

    {
        let mut sides = Sides { s: [&mut s1.polys, &mut s2.polys] };
        sides.compute_intersections();
        sides.label_intersections(&mut res.polys, !intersect);
        sides.create_result(&mut res.polys, !intersect);
    }
    // CleanUpResult (no vertex is removable upstream) and RemoveDuplicates
    res.polys.retain(|l| l.size() != 0);
    for p in &mut res.polys {
        remove_duplicates(p);
    }
    res.polys.append(&mut res_polys);
    res
}

/// An item of a solid's boundary description (`std::variant<Point<2>,
/// EdgeInfo, PointInfo>`).
#[derive(Clone, Debug)]
pub enum Item {
    /// A vertex.
    Point(Point2),
    /// Information about the edge from the last vertex.
    Edge(EdgeInfo),
    /// Information about the last vertex.
    PointInfo(PointInfo),
}

/// A 2D solid: loops with a material (`Solid2d`).
#[derive(Clone, Debug)]
pub struct Solid2d {
    /// The boundary loops.
    pub polys: Vec<Loop>,
    /// Mesh layer.
    pub layer: i32,
    /// Material name.
    pub name: String,
    /// Maximal mesh size.
    pub maxh: f64,
}

impl Default for Solid2d {
    fn default() -> Self {
        Self { polys: Vec::new(), layer: 1, name: String::new(), maxh: MAXH_DEFAULT }
    }
}

impl Solid2d {
    /// The solid bounded by the loop of `items`, edges without a boundary
    /// condition getting `bc`.
    ///
    /// # Panics
    ///
    /// If an edge or point info comes before the first point.
    pub fn new(items: &[Item], name: &str, bc: &str) -> Self {
        let mut l = Loop::default();
        for item in items {
            match item {
                Item::Point(p) => {
                    l.append(*p, true);
                }
                Item::Edge(e) => {
                    let last = l.verts[l.first.expect("edge info before the first point")].prev;
                    l.verts[last].info.assign(e);
                }
                Item::PointInfo(pi) => {
                    let last = l.verts[l.first.expect("point info before the first point")].prev;
                    l.verts[last].pinfo.assign(pi);
                }
            }
        }
        for v in l.all() {
            if l.verts[v].info.bc.is_empty() {
                l.verts[v].info.bc = bc.to_owned();
            }
            if let Some(cp) = l.verts[v].info.control_point {
                let next = l.verts[v].next;
                l.verts[v].spline = Some(spline3(l.verts[v].p, cp, l.verts[next].p));
            }
        }
        Self { polys: vec![l.clone()], name: name.to_owned(), ..Self::default() }
    }

    /// The union (`operator+`).
    #[must_use]
    pub fn union(&self, other: &Solid2d) -> Solid2d {
        clip_solids(self.clone(), other.clone(), '+')
    }

    /// The intersection (`operator*`).
    #[must_use]
    pub fn intersection(&self, other: &Solid2d) -> Solid2d {
        clip_solids(self.clone(), other.clone(), '*')
    }

    /// The difference (`operator-`).
    #[must_use]
    pub fn difference(&self, other: &Solid2d) -> Solid2d {
        clip_solids(self.clone(), other.clone(), '-')
    }

    /// Applies `func` to all vertices and spline control points, the
    /// spline weights fitted to the image of their midpoint (`Transform`).
    /// Cached bounding boxes stay, like upstream.
    pub fn transform(&mut self, func: impl Fn(Point2) -> Point2) -> &mut Self {
        for poly in &mut self.polys {
            for v in poly.all() {
                let x = &mut poly.verts[v];
                x.p = func(x.p);
                if let Some(s) = &mut x.spline {
                    let pmid = func(s.point(0.5));
                    *s = spline3(func(s.p1.p), func(s.p2.p), func(s.p3.p));
                    compute_weight(s, pmid);
                }
            }
        }
        self
    }

    /// Translates by `v` (`Move`).
    pub fn translate(&mut self, v: Vec2) -> &mut Self {
        self.transform(|p| p + v)
    }

    /// Scales by `s` about the origin (`Scale`).
    pub fn scale(&mut self, s: f64) -> &mut Self {
        self.transform(|p| Point2::from([p[0] * s, p[1] * s]))
    }

    /// Scales by `s[i]` in direction `i` (`Scale (Vec<2>)`).
    pub fn scale_xy(&mut self, s: Vec2) -> &mut Self {
        self.transform(|p| Point2::from([p[0] * s[0], p[1] * s[1]]))
    }

    /// Rotates by `ang` radians about `center` (`RotateRad`).
    pub fn rotate_rad(&mut self, ang: f64, center: Point2) -> &mut Self {
        let sina = math::sin(ang);
        let cosa = math::cos(ang);
        let c = center.to_vector();
        self.transform(|mut p| {
            p -= c;
            let (x, y) = (p[0], p[1]);
            p[0] = cosa * x - sina * y;
            p[1] = sina * x + cosa * y;
            p += c;
            p
        })
    }

    /// Rotates by `ang` degrees about `center` (`RotateDeg`).
    pub fn rotate_deg(&mut self, ang: f64, center: Point2) -> &mut Self {
        self.rotate_rad(ang / 180. * std::f64::consts::PI, center)
    }

    /// Sets the boundary condition of all edges (`BC`).
    pub fn bc(&mut self, bc: &str) -> &mut Self {
        for p in &mut self.polys {
            p.set_bc(bc);
        }
        self
    }

    /// Sets the maximal mesh size of the solid and all edges (`Maxh`).
    pub fn set_maxh(&mut self, maxh: f64) -> &mut Self {
        self.maxh = maxh;
        for p in &mut self.polys {
            for v in p.all() {
                p.verts[v].info.maxh = maxh;
            }
        }
        self
    }

    /// Sets the material (`Mat`).
    pub fn mat(&mut self, mat: &str) -> &mut Self {
        self.name = mat.to_owned();
        self
    }

    /// Sets the mesh layer (`Layer`).
    pub fn set_layer(&mut self, layer: i32) -> &mut Self {
        self.layer = layer;
        self
    }

    /// Is `r` inside (odd number of loops containing it)? (`IsInside`)
    pub fn is_inside(&self, r: Point2) -> bool {
        self.polys.iter().filter(|p| p.is_inside(r)).count() % 2 != 0
    }

    /// The point just left (`left`) or right of the middle of the edge
    /// starting at vertex `v` of loop `poly`, tested for being inside
    /// (`IsLeftInside` / `IsRightInside`).
    fn side_inside(&self, poly: usize, v: usize, left: bool) -> bool {
        let l = &self.polys[poly];
        let p0 = &l.verts[v];
        let p1 = &l.verts[p0.next];
        let normal = |v: Vec2| if left { Vec2::from([-v[1], v[0]]) } else { Vec2::from([v[1], -v[0]]) };
        let q = match &p0.spline {
            Some(s) => s.point(0.5) + 1e-6 * normal(s.tangent(0.5)),
            None => {
                let d = p1.p - p0.p;
                p0.p + 0.5 * d + 1e-6 * normal(d)
            }
        };
        self.is_inside(q)
    }

    /// The bounding box of all loops (`GetBoundingBox`); caches the loops'
    /// boxes.
    pub fn bounding_box(&mut self) -> BBox<2> {
        let mut b = BBox::empty();
        for p in &mut self.polys {
            let pb = p.bounding_box();
            b.add(pb.pmin());
            b.add(pb.pmax());
        }
        b
    }
}

impl std::ops::Add for &Solid2d {
    type Output = Solid2d;
    fn add(self, other: &Solid2d) -> Solid2d {
        self.union(other)
    }
}

impl std::ops::Mul for &Solid2d {
    type Output = Solid2d;
    fn mul(self, other: &Solid2d) -> Solid2d {
        self.intersection(other)
    }
}

impl std::ops::Sub for &Solid2d {
    type Output = Solid2d;
    fn sub(self, other: &Solid2d) -> Solid2d {
        self.difference(other)
    }
}

impl std::ops::AddAssign<&Solid2d> for Solid2d {
    /// `operator+=`: the left solid is moved, not copied.
    fn add_assign(&mut self, other: &Solid2d) {
        let s = std::mem::take(self);
        *self = clip_solids(s, other.clone(), '+');
    }
}

impl std::ops::MulAssign<&Solid2d> for Solid2d {
    fn mul_assign(&mut self, other: &Solid2d) {
        let s = std::mem::take(self);
        *self = clip_solids(s, other.clone(), '*');
    }
}

impl std::ops::SubAssign<&Solid2d> for Solid2d {
    fn sub_assign(&mut self, other: &Solid2d) {
        let s = std::mem::take(self);
        *self = clip_solids(s, other.clone(), '-');
    }
}

/// The rectangle with corners `p0` and `p1` (`Rectangle`).
pub fn rectangle(p0: Point2, p1: Point2, mat: &str, bc: &str) -> Solid2d {
    Solid2d::new(
        &[
            Item::Point(p0),
            Item::Point(Point2::from([p1[0], p0[1]])),
            Item::Point(p1),
            Item::Point(Point2::from([p0[0], p1[1]])),
        ],
        mat,
        bc,
    )
}

/// The circle of four spline quarters (`Circle`).
pub fn circle(center: Point2, r: f64, name: &str, bc: &str) -> Solid2d {
    let (x, y) = (center[0], center[1]);
    let p = |a: f64, b: f64| Point2::from([a, b]);
    Solid2d::new(
        &[
            Item::Point(p(x + r, y)),
            Item::Edge(EdgeInfo::control(p(x + r, y + r))),
            Item::Point(p(x, y + r)),
            Item::Edge(EdgeInfo::control(p(x - r, y + r))),
            Item::Point(p(x - r, y)),
            Item::Edge(EdgeInfo::control(p(x - r, y - r))),
            Item::Point(p(x, y - r)),
            Item::Edge(EdgeInfo::control(p(x + r, y - r))),
        ],
        name,
        bc,
    )
}

/// A set of solids, each a domain (`CSG2d`).
#[derive(Clone, Debug, Default)]
pub struct Csg2d {
    /// The solids.
    pub solids: Vec<Solid2d>,
}

impl Csg2d {
    /// Adds a solid (`Add`).
    pub fn add(&mut self, s: &Solid2d) {
        self.solids.push(s.clone());
    }

    /// The spline geometry of the solids (`GenerateSplineGeometry`):
    /// loops of different solids are intersected with each other, equal
    /// points and edges merged, and each edge gets the solids on its left
    /// and right side as domains.
    pub fn generate_spline_geometry(&mut self) -> SplineGeometry2d {
        #[derive(Clone, Copy)]
        struct Seg {
            left: i32,
            right: i32,
            bc: i32,
            p0: i32,
            p1: i32,
            p2: i32,
            weight: f64,
            maxh: f64,
        }
        let mut geo = SplineGeometry2d::new();
        let mut seg_map: BTreeMap<(i32, i32, i32), Seg> = BTreeMap::new();
        let mut bcnames: Vec<String> = Vec::new();

        let mut bx: BBox<2> = BBox::empty();
        for s in &mut self.solids {
            let sb = s.bounding_box();
            bx.add(sb.pmin());
            bx.add(sb.pmax());
        }
        let mut solid_tree: BoxTree<2, usize> = BoxTree::from_bbox(&bx);
        let mut loop_list: Vec<(usize, usize)> = Vec::new();
        for i in 0..self.solids.len() {
            for li in 0..self.solids[i].polys.len() {
                let b = self.solids[i].polys[li].bounding_box();
                solid_tree.insert_bbox(&b, loop_list.len());
                loop_list.push((i, li));
            }
        }
        for i1 in 0..self.solids.len() {
            for li1 in 0..self.solids[i1].polys.len() {
                let b = self.solids[i1].polys[li1].bounding_box();
                let mut hits = Vec::new();
                // the callback intersects as it goes; collect, then apply
                solid_tree.get_first_intersecting(b.pmin(), b.pmax(), |ii| {
                    hits.push(ii);
                    false
                });
                for ii in hits {
                    let (i2, li2) = loop_list[ii];
                    if i1 < i2 {
                        let mut a = vec![std::mem::take(&mut self.solids[i1].polys[li1])];
                        let mut c = vec![std::mem::take(&mut self.solids[i2].polys[li2])];
                        {
                            let mut sides = Sides { s: [&mut a, &mut c] };
                            sides.compute_intersections();
                        }
                        remove_duplicates(&mut a[0]);
                        remove_duplicates(&mut c[0]);
                        self.solids[i1].polys[li1] = a.pop().unwrap_or_else(|| unreachable!());
                        self.solids[i2].polys[li2] = c.pop().unwrap_or_else(|| unreachable!());
                    }
                }
            }
        }

        let mut ptree: BoxTree<2, usize> = BoxTree::from_bbox(&bx);
        let get_point = |ptree: &BoxTree<2, usize>, p: Point2| -> i32 {
            let mut res = -1;
            ptree.get_first_intersecting(&p, &p, |pi| {
                res = pi as i32;
                true
            });
            res
        };
        let insert_point = |geo: &mut SplineGeometry2d, ptree: &mut BoxTree<2, usize>, p: Point2, pinfo: &PointInfo| {
            let mut pi = get_point(ptree, p);
            if pi == -1 {
                geo.geompoints.push(GeomPoint2::new(p, 1.0, 0.0));
                pi = geo.geompoints.len() as i32 - 1;
                ptree.insert(&p, &p, pi as usize);
            }
            let gp = &mut geo.geompoints[pi as usize];
            gp.hmax = min2(gp.hmax, pinfo.maxh);
            if !pinfo.name.is_empty() {
                gp.name.clone_from(&pinfo.name);
            }
        };
        for s in &self.solids {
            for poly in &s.polys {
                for v in poly.all() {
                    let x = &poly.verts[v];
                    bx.add(&x.p);
                    insert_point(&mut geo, &mut ptree, x.p, &x.pinfo);
                    if let Some(sp) = &x.spline {
                        insert_point(&mut geo, &mut ptree, sp.p2.p, &PointInfo::default());
                    }
                }
            }
        }

        let mut dom = 0;
        let mut bc = 1;
        for s in &self.solids {
            dom += 1;
            let mut is_solid_degenerated = true;
            for (pi_, poly) in s.polys.iter().enumerate() {
                for v in poly.all() {
                    let x = &poly.verts[v];
                    let p1 = poly.verts[x.next].p;
                    let mut pi0 = get_point(&ptree, x.p);
                    let mut pi1 = get_point(&ptree, p1);
                    let mut pi2 = -1;
                    let mut weight = 0.0;
                    if let Some(sp) = &x.spline {
                        pi2 = get_point(&ptree, sp.p2.p);
                        weight = sp.weight;
                    }
                    let mut flip = false;
                    if pi1 < pi0 {
                        flip = true;
                        std::mem::swap(&mut pi0, &mut pi1);
                    }
                    // upstream never resets its "first" flag: tested per edge
                    let li = s.side_inside(pi_, v, true);
                    let ri = s.side_inside(pi_, v, false);
                    let ls = seg_map.entry((pi0, pi1, pi2)).or_insert(Seg {
                        left: 0,
                        right: 0,
                        bc: 0,
                        p0: 0,
                        p1: 0,
                        p2: 0,
                        weight: 0.0,
                        maxh: 1e99,
                    });
                    ls.p0 = pi0;
                    ls.p1 = pi1;
                    ls.p2 = pi2;
                    ls.weight = weight;
                    if ls.bc == 0 || !x.info.bc.is_empty() {
                        ls.bc = bc;
                        bc += 1;
                        bcnames.push(x.info.bc.clone());
                    }
                    ls.maxh = if x.info.maxh < ls.maxh { x.info.maxh } else { ls.maxh };
                    if li != ri {
                        if li != flip {
                            ls.left = dom;
                        } else {
                            ls.right = dom;
                        }
                        is_solid_degenerated = false;
                    }
                }
            }
            if is_solid_degenerated {
                dom -= 1;
            } else {
                geo.set_material(dom, &s.name);
                geo.set_domain_maxh(dom, s.maxh);
                if s.layer != 1 {
                    if dom as usize > geo.layer.len() {
                        geo.layer.resize(dom as usize, 1);
                    }
                    geo.layer[dom as usize - 1] = s.layer;
                }
            }
        }
        for (k, name) in bcnames.iter().enumerate() {
            geo.set_bc_name(k as i32 + 1, name);
        }
        for ls in seg_map.values() {
            let gp = |i: i32| geo.geompoints[i as usize].clone();
            let seg = if ls.p2 != -1 {
                SplineSeg::Spline3(SplineSeg3 { p1: gp(ls.p0), p2: gp(ls.p2), p3: gp(ls.p1), weight: ls.weight })
            } else {
                SplineSeg::line(gp(ls.p0), gp(ls.p1))
            };
            let mut ext = SplineSegExt::new(seg);
            ext.leftdom = ls.left;
            ext.rightdom = ls.right;
            ext.bc = ls.bc;
            ext.reffak = 1.0;
            ext.copyfrom = -1;
            ext.hmax = ls.maxh;
            ext.hpref_left = 0.0;
            ext.hpref_right = 0.0;
            geo.splines.push(ext);
        }
        geo
    }

    /// Meshes the solids (`GenerateMesh`).
    ///
    /// # Errors
    ///
    /// See [`mesh_from_spline_2d`].
    pub fn generate_mesh(&mut self, mp: &MeshingParameters) -> Result<Mesh, MeshFromSpline2dError> {
        let geo = self.generate_spline_geometry();
        let mut mesh = Mesh::new();
        mesh_from_spline_2d(&geo, &mut mesh, mp)?;
        Ok(mesh)
    }
}
