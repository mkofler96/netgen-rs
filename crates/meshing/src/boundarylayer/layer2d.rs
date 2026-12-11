//! Boundary layers of planar (2D) meshes (`InsertBoundaryLayer2d`,
//! `InsertBoundaryLayers2d`, `FinalizeBoundaryLayers2d` of
//! `boundarylayer2d.cpp`), inserted into the edge mesh before the domains
//! are meshed: quads along the chosen boundaries of a domain, the domain
//! then meshed in front of them.

use std::collections::BTreeMap;

use netgen_gprim::math::atan2;
use netgen_gprim::{Inverse, Mat, Point2, Point3, Vec2, Vec3};
use netgen_mesh::{
    EdgeRegion, EdgeRegionIndex, Element2d, ElementType, FaceRegion, Mesh, PointGeomInfo, PointIndex, PointType,
    Segment, SegmentIndex,
};

use super::{err, name_matches, pidx, BoundaryLayerError, BoundaryLayerParameters, NewMaterial, Selection};

/// What a 2D boundary layer did (`BoundaryLayer2dInfo`), for
/// [`finalize_boundary_layers_2d`].
#[derive(Clone, Debug, Default)]
pub struct BoundaryLayer2dInfo {
    /// The domain grown into.
    pub domain: i32,
    /// The domain of the layer.
    pub new_domain: i32,
    /// Does the layer stay a domain of its own?
    pub make_new_domain: bool,
    /// The number of edge descriptors to keep.
    pub n_edge_descriptors: i32,
    /// Segments in front of the layer.
    pub front_edge_descriptors: Vec<i32>,
    /// Boundaries the layer was grown from.
    pub moved_edge_descriptors: Vec<i32>,
    /// Boundary under the layer ...
    pub bl_edge_descriptors: Vec<i32>,
    /// ... and where it came from.
    pub bl_edge_descriptors_orig: Vec<i32>,
}

fn set_edge_domains(ed: &mut EdgeRegion, dom0: i32, dom1: i32) {
    ed.set_surfnr(0, dom0);
    ed.set_surfnr(1, dom1);
    ed.set_domain_in(dom0);
    ed.set_domain_out(dom1);
}

/// Combines direction `b` into `a`: the vector with scalar product |a|^2
/// with `a` and |b|^2 with `b` (`AddDirection`).
fn add_direction(a: &mut Vec3, b: Vec3) {
    if a.length2() == 0.0 {
        *a = b;
        return;
    }
    if b.length2() == 0.0 {
        return;
    }
    let ab = *a * b;
    if ab.abs() > 1.0 - 1e-8 {
        return;
    }
    let mut m: Mat<2, 2> = Mat::splat(0.0);
    m[(0, 0)] = a[0];
    m[(0, 1)] = a[1];
    m[(1, 0)] = b[0];
    m[(1, 1)] = b[1];
    let dot = |x: Vec3, y: Vec3| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let rhs = Vec2::new(dot(*a, *a), dot(b, b));
    let lam = m.inverse() * rhs;
    *a = Vec3::new(lam[0], lam[1], 0.0);
}

/// Segment intersection types (`IntersectionType` of `csg2d.hpp`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Intersection {
    None,
    X,
    TQ,
    TP,
    V,
    XOverlap,
    TOverlapQ,
    TOverlapP,
    VOverlap,
}

const EPSILON: f64 = 0.000000001;

fn area(p: Point2, q: Point2, r: Point2) -> f64 {
    (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
}

fn classify_non_overlapping(alpha: f64, beta: f64) -> Intersection {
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
        return Intersection::X;
    }
    if a0 && b01 {
        return Intersection::TQ;
    }
    if b0 && a01 {
        return Intersection::TP;
    }
    if a0 && b0 {
        return Intersection::V;
    }
    Intersection::None
}

/// `ClassifyOverlappingIntersection`, with upstream's test of `alpha`
/// where `beta` is meant.
fn classify_overlapping(alpha: f64, beta: f64) -> Intersection {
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
        return Intersection::XOverlap;
    }
    if anot && b01 {
        return Intersection::TOverlapQ;
    }
    if bnot && a01 {
        return Intersection::TOverlapP;
    }
    if a0 && b0 {
        return Intersection::VOverlap;
    }
    Intersection::None
}

/// Intersection of segments `p1 p2` and `q1 q2` at `p1 + alpha (p2 - p1)`
/// and `q1 + beta (q2 - q1)` (`intersect` of `csg2d.cpp`).
pub(crate) fn intersect(
    p1: Point2,
    p2: Point2,
    q1: Point2,
    q2: Point2,
    alpha: &mut f64,
    beta: &mut f64,
) -> Intersection {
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
        let dp: Vec2 = p2 - p1;
        let dq: Vec2 = q2 - q1;
        let pq: Vec2 = q1 - p1;
        *alpha = (pq * dp) / (dp * dp);
        *beta = -(pq * dq) / (dq * dq);
        return classify_overlapping(*alpha, *beta);
    }
    Intersection::None
}

fn p2(p: Point3) -> Point2 {
    Point2::new(p[0], p[1])
}

/// Inserts a boundary layer of the given thicknesses on `boundaries` (edge
/// numbers, all if empty) into `domain` (`InsertBoundaryLayer2d`).
///
/// # Errors
///
/// As upstream throws: a boundary where the layer ends that does not lead
/// into the domain or is not straight, or a layer thicker than it.
pub fn insert_boundary_layer_2d(
    mesh: &mut Mesh,
    domain: i32,
    thicknesses: &[f64],
    should_make_new_domain: bool,
    boundaries: &[i32],
) -> Result<BoundaryLayer2dInfo, BoundaryLayerError> {
    mesh.update_topology();
    let np = mesh.points().len();
    let nseg = mesh.segments().len();
    let mut total_thickness = 0.0;
    for t in thicknesses {
        total_thickness += t;
    }
    let mut mapto: Vec<Vec<PointIndex>> = vec![Vec::new(); np];
    let mut segs_done = vec![false; nseg];
    let mut moved_segs: Vec<usize> = Vec::new();
    let mut edge_to_new_edge: BTreeMap<i32, i32> = BTreeMap::new();
    let mut growthvectors = vec![Vec3::splat(0.0); np];
    let pt = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();
    let ed_of = |m: &Mesh, s: &Segment| m.edge_descriptor(s.index()).expect("edge descriptor").clone();
    let touches = |ed: &EdgeRegion| ed.surfnr(0) == domain || ed.surfnr(1) == domain;

    // the topology's segments at each vertex, ascending
    let mut vert_segs: Vec<Vec<usize>> = vec![Vec::new(); np];
    for (i, s) in mesh.segments().iter().enumerate() {
        vert_segs[pidx(s[0])].push(i);
        vert_segs[pidx(s[1])].push(i);
    }

    let (mut max_edge_nr, mut max_domain) = (-1, -1);
    for seg in mesh.segments() {
        let ed = ed_of(mesh, seg);
        max_edge_nr = max_edge_nr.max(ed.edgenr());
        max_domain = max_domain.max(ed.surfnr(0)).max(ed.surfnr(1));
    }
    let new_domain = max_domain + 1;
    let mut next_edge_nr = max_edge_nr + 1;

    let mut active_boundaries = vec![boundaries.is_empty(); (max_edge_nr + 1).max(0) as usize];
    for &e in boundaries {
        if let Some(b) = usize::try_from(e).ok().and_then(|e| active_boundaries.get_mut(e)) {
            *b = true;
        }
    }
    let active_b = |e: i32| usize::try_from(e).ok().and_then(|e| active_boundaries.get(e)).copied().unwrap_or(false);
    let mut active_segments = vec![false; nseg];
    for (si, seg) in mesh.segments().iter().enumerate() {
        let ed = ed_of(mesh, seg);
        if active_b(ed.edgenr()) && touches(&ed) {
            active_segments[si] = true;
        }
    }

    while (mesh.nfd() as i32) < new_domain {
        let mut fd = FaceRegion::new(0, 0, 0, -1);
        fd.set_bcproperty(mesh.nfd() as i32 + 1);
        mesh.add_face_descriptor(fd);
    }
    if should_make_new_domain {
        let name = format!("layer_{}", mesh.material(domain));
        mesh.set_material(new_domain, &name);
    }

    for (si, seg) in mesh.segments().iter().enumerate() {
        if segs_done[si] {
            continue;
        }
        segs_done[si] = true;
        let ed = ed_of(mesh, seg);
        if !touches(&ed) || !active_b(ed.edgenr()) {
            continue;
        }
        moved_segs.push(si);
    }

    // growth vectors: the combined normals of the adjacent segments
    for &si in &moved_segs {
        let seg = mesh.segments()[si];
        let mut n = pt(mesh, seg[1]) - pt(mesh, seg[0]);
        n = Vec3::new(-n[1], n[0], 0.0);
        n.normalize();
        if ed_of(mesh, &seg).surfnr(1) == domain {
            n = -n;
        }
        add_direction(&mut growthvectors[pidx(seg[0])], n);
        add_direction(&mut growthvectors[pidx(seg[1])], n);
    }

    // where the layer ends on another boundary, grow along it
    let mut is_junction = vec![false; np];
    for si in 0..nseg {
        if active_segments[si] {
            continue;
        }
        let seg = mesh.segments()[si];
        let ed = ed_of(mesh, &seg);
        if !touches(&ed) {
            continue;
        }
        for pi in [seg[0], seg[1]] {
            if !vert_segs[pidx(pi)].iter().any(|&sj| active_segments[sj]) {
                continue;
            }
            let mut n = growthvectors[pidx(pi)];
            if n.length2() == 0.0 {
                continue;
            }
            n.normalize();
            let other = if seg[0] == pi { seg[1] } else { seg[0] };
            let mut t = pt(mesh, other) - pt(mesh, pi);
            if t.length2() == 0.0 {
                continue;
            }
            t.normalize();
            let tn = t[0] * n[0] + t[1] * n[1] + t[2] * n[2];
            if tn < 1e-8 {
                return Err(err(format!(
                    "Boundary layer in 2d: boundary {} has no layer and does not lead into domain {domain} at the end of the layer",
                    ed.edgenr()
                )));
            }
            growthvectors[pidx(pi)] = (1.0 / tn) * t;
            is_junction[pidx(pi)] = true;
        }
    }

    // average growth vectors along straight lines
    let mut points_done = vec![false; np];
    let next_active = |m: &Mesh, pi: PointIndex, from: usize, to: &mut usize| -> PointIndex {
        for &sj in &vert_segs[pidx(pi)] {
            if !active_segments[sj] || sj == from {
                continue;
            }
            *to = sj;
            let sg = m.segments()[sj];
            return if sg[0] == pi { sg[1] } else { sg[0] };
        }
        PointIndex::INVALID
    };
    for &si in &moved_segs {
        let s = mesh.segments()[si];
        if points_done[pidx(s[0])] {
            continue;
        }
        let mut chain = vec![s[0], s[1]];
        let mut closed = false;
        let (mut current_si, mut current) = (si, s[1]);
        loop {
            let mut next_si = 0;
            let next = next_active(mesh, current, current_si, &mut next_si);
            if !next.is_valid() {
                break;
            }
            if next == chain[0] {
                closed = true;
                break;
            }
            chain.push(next);
            current = next;
            current_si = next_si;
        }
        if !closed {
            let (mut current_si, mut current) = (si, s[0]);
            loop {
                let mut next_si = 0;
                let next = next_active(mesh, current, current_si, &mut next_si);
                if !next.is_valid() {
                    break;
                }
                chain.insert(0, next);
                current = next;
                current_si = next_si;
            }
        }
        for &pi in &chain {
            points_done[pidx(pi)] = true;
        }
        let n = chain.len();
        let get_angle = |a: &[PointIndex], i: usize| -> f64 {
            let n = a.len();
            if !closed && (i == 0 || i + 1 >= n) {
                return std::f64::consts::PI;
            }
            let (p0, p1, pp2) = (pt(mesh, a[(i + n - 1) % n]), pt(mesh, a[i]), pt(mesh, a[(i + 1) % n]));
            let v0 = p1 - p0;
            let v1 = pp2 - p1;
            let mut angle = (atan2(v1[0], v1[1]) - atan2(v0[0], v0[1])).abs();
            if angle > std::f64::consts::PI {
                angle = 2.0 * std::f64::consts::PI - angle;
            }
            angle
        };
        let pis: Vec<PointIndex> = if closed {
            let mut ifirst = 0;
            while ifirst < n && get_angle(&chain, ifirst) < 1e-5 {
                ifirst += 1;
            }
            if ifirst == n {
                ifirst = 0;
            }
            let mut v: Vec<PointIndex> = chain[ifirst..n].to_vec();
            v.extend_from_slice(&chain[..ifirst]);
            v.push(v[0]);
            v
        } else {
            chain.clone()
        };
        let nseg_chain = pis.len() - 1;
        let lengths: Vec<f64> = (0..nseg_chain).map(|i| (pt(mesh, pis[i + 1]) - pt(mesh, pis[i])).length()).collect();
        let mut icurrent = 0;
        while icurrent < nseg_chain {
            let mut ilast = icurrent + 1;
            while ilast < nseg_chain && get_angle(&pis, ilast) < 1e-5 {
                ilast += 1;
            }
            if icurrent != ilast && icurrent + 1 < ilast {
                // averageGrowthVectors (icurrent, ilast)
                let mut total_len = 0.0;
                for l in &lengths[icurrent..ilast] {
                    total_len += l;
                }
                let mut len = lengths[icurrent];
                let v0 = growthvectors[pidx(pis[icurrent])];
                let v1 = growthvectors[pidx(pis[ilast])];
                for i in icurrent + 1..ilast {
                    let pi = pis[i];
                    if is_junction[pidx(pi)] {
                        continue;
                    }
                    growthvectors[pidx(pi)] = (len / total_len) * v1 + (1.0 - len / total_len) * v0;
                    len += lengths[i];
                }
            }
            icurrent = ilast;
        }
    }

    // reduce growth vectors to avoid overlaps and slim regions
    let mut growth = vec![1.0f64; np];
    let dot = |a: Vec3, b: Vec3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let segs = mesh.segments().to_vec();
    let restrict = |growth: &mut Vec<f64>, segi0: usize, segi1: usize| {
        if !active_segments[segi0] {
            return;
        }
        let (seg0, seg1) = (segs[segi0], segs[segi1]);
        let (ed0, ed1) = (ed_of(mesh, &seg0), ed_of(mesh, &seg1));
        if !touches(&ed0) || !touches(&ed1) || segi0 == segi1 {
            return;
        }
        if seg0[0] == seg1[0] || seg0[0] == seg1[1] || seg0[1] == seg1[0] || seg0[1] == seg1[1] {
            return;
        }
        let gv = |pi: PointIndex| growthvectors[pidx(pi)];
        let (p10, p11) = (pt(mesh, seg1[0]), pt(mesh, seg1[1]));
        for pi in [seg0[0], seg0[1]] {
            if gv(pi).length2() == 0.0 {
                continue;
            }
            let pi1 = if seg0[0] == pi { seg0[1] } else { seg0[0] };
            let p1 = pt(mesh, pi1);
            let p = pt(mesh, pi);
            let points = [
                p10,
                p11,
                p10 + total_thickness * gv(seg1[0]),
                p11 + total_thickness * gv(seg1[1]),
                p1 + total_thickness * gv(pi1),
            ];
            let mut gn = Vec3::new(gv(pi)[1], -gv(pi)[0], 0.0);
            if dot(gn, p1 - p) < 0.0 {
                gn = -gn;
            }
            let mut d0 = dot(gn, p.to_vector());
            let mut d1 = dot(gn, p1.to_vector());
            if d0 > d1 {
                std::mem::swap(&mut d0, &mut d1);
            }
            let (mut all_left, mut all_right) = (true, true);
            for q in &points[..4] {
                let d = dot(gn, q.to_vector());
                if d > d0 {
                    all_left = false;
                }
                if d < d1 {
                    all_right = false;
                }
            }
            if all_left || all_right {
                return;
            }
            let t = 1.3 * total_thickness;
            let qs = [p10, p10 + t * gv(seg1[0]), p11, p11 + t * gv(seg1[1])];
            let q0 = pt(mesh, pi);
            let q1 = q0 + t * gv(pi);
            let mut intersections: Vec<(f64, f64)> = Vec::new();
            let (mut alpha, mut beta) = (0.0, 0.0);
            let check = |a: Point3, b: Point3, c: Point3, d: Point3, alpha: &mut f64, beta: &mut f64| {
                matches!(
                    intersect(p2(a), p2(b), p2(c), p2(d), alpha, beta),
                    Intersection::X | Intersection::TP | Intersection::TQ
                )
            };
            if check(q0, q1, qs[0], qs[2], &mut alpha, &mut beta) {
                intersections.push((alpha, 0.0));
            }
            if check(q0, q1, qs[1], qs[3], &mut alpha, &mut beta) {
                intersections.push((alpha, 1.0));
            }
            if check(q0, q1, qs[0], qs[1], &mut alpha, &mut beta) {
                intersections.push((alpha, beta));
            }
            if check(q0, q1, qs[2], qs[3], &mut alpha, &mut beta) {
                intersections.push((alpha, beta));
            }
            intersections.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            for (alpha, beta) in intersections {
                if !active_segments[segi1] {
                    growth[pidx(pi)] = growth[pidx(pi)].min(alpha);
                } else {
                    let mean = 0.5 * (alpha + beta);
                    growth[pidx(pi)] = growth[pidx(pi)].min(mean);
                    growth[pidx(seg1[0])] = growth[pidx(seg1[0])].min(mean);
                    growth[pidx(seg1[1])] = growth[pidx(seg1[1])].min(mean);
                }
            }
        }
    };
    for segi in 0..segs.len() {
        let seg = segs[segi];
        let (mut alpha, mut beta) = (0.0, 0.0);
        let (a, b) = (pt(mesh, seg[0]), pt(mesh, seg[1]));
        if intersect(
            p2(a),
            p2(a + total_thickness * growthvectors[pidx(seg[0])]),
            p2(b),
            p2(b + total_thickness * growthvectors[pidx(seg[1])]),
            &mut alpha,
            &mut beta,
        ) != Intersection::None
        {
            if beta > 0.0 && alpha > 0.0 && alpha < 1.1 {
                growth[pidx(seg[0])] = growth[pidx(seg[0])].min(0.8 * alpha);
            }
            if alpha > 0.0 && beta > 0.0 && beta < 1.1 {
                growth[pidx(seg[1])] = growth[pidx(seg[1])].min(0.8 * beta);
            }
        }
        for segj in 0..segs.len() {
            if segi != segj {
                restrict(&mut growth, segi, segj);
            }
        }
    }
    for pi in 0..np {
        growthvectors[pi] *= growth[pi];
    }

    // the new points
    for pi in 0..np {
        if growthvectors[pi].length2() != 0.0 {
            let mut dist = 0.0;
            for &t in thicknesses {
                dist += t;
                let p = *mesh.points()[pi].point() + dist * growthvectors[pi];
                let pnew = mesh.add_point(p);
                mesh.point_mut(pnew).expect("point").set_typ(PointType::Fixed);
                mapto[pi].push(pnew);
            }
        }
    }

    // segments under the layer where it ends on another boundary
    let mut ed_to_bl_ed: BTreeMap<i32, i32> = BTreeMap::new();
    for pik in 0..np {
        let pi = PointIndex::from_usize(pik);
        if !is_junction[pik] || mapto[pik].is_empty() {
            continue;
        }
        let gv = growthvectors[pik];
        let gv_len = gv.length();
        if gv_len < 1e-12 {
            continue;
        }
        let gv_dir = (1.0 / gv_len) * gv;
        let bl_len = total_thickness * gv_len;
        let mut wsegs: Vec<usize> = Vec::new();
        let mut wpts = vec![pi];
        let mut wdist = vec![0.0];
        let mut wparam = vec![0.0];
        let (mut current, mut previous) = (pi, PointIndex::INVALID);
        let mut ed_idx = -1;
        for _ in 0..nseg {
            let mut found = None;
            let mut next = PointIndex::INVALID;
            for segi in 0..nseg {
                if active_segments[segi] {
                    continue;
                }
                let sg = mesh.segments()[segi];
                if sg[0] != current && sg[1] != current {
                    continue;
                }
                if !touches(&ed_of(mesh, &sg)) {
                    continue;
                }
                let other = if sg[0] == current { sg[1] } else { sg[0] };
                if other == previous {
                    continue;
                }
                found = Some(segi);
                next = other;
                break;
            }
            let Some(found) = found else { break };
            if !next.is_valid() {
                break;
            }
            let sg = mesh.segments()[found];
            if ed_idx == -1 {
                ed_idx = sg.index().nr1();
                wparam[0] = sg.epgeominfo(if sg[0] == pi { 0 } else { 1 }).dist;
            } else if sg.index().nr1() != ed_idx {
                break;
            }
            let v = pt(mesh, next) - pt(mesh, pi);
            let d = dot(v, gv_dir);
            if (v - d * gv_dir).length() > 1e-8 * d.max(1.0) {
                let edgenr = mesh.edge_descriptor(EdgeRegionIndex::from_nr1(ed_idx)).expect("edge descriptor").edgenr();
                return Err(err(format!(
                    "Boundary layer in 2d: boundary {edgenr} is not straight where the layer of domain {domain} ends on it"
                )));
            }
            wsegs.push(found);
            wpts.push(next);
            wdist.push(d);
            wparam.push(sg.epgeominfo(if sg[0] == next { 0 } else { 1 }).dist);
            previous = current;
            current = next;
            if d > 2.0 * bl_len {
                break;
            }
        }
        let mut j = 1;
        while j < wdist.len() && wdist[j] <= bl_len + 1e-12 {
            j += 1;
        }
        if j >= wdist.len() {
            return Err(err(format!(
                "Boundary layer in 2d: the layer of domain {domain} is thicker than the boundary it ends on"
            )));
        }
        if j + 1 < wdist.len() && wdist[j] - bl_len < 0.3 * (wdist[j] - wdist[j - 1]) {
            j += 1;
        }
        let param_at = |d: f64| {
            let mut k = 0;
            while k + 1 < wdist.len() - 1 && wdist[k + 1] < d {
                k += 1;
            }
            let dd = wdist[k + 1] - wdist[k];
            let f = if dd > 0.0 { (d - wdist[k]) / dd } else { 0.0 };
            (1.0 - f) * wparam[k] + f * wparam[k + 1]
        };
        let forward = mesh.segments()[wsegs[0]][0] == pi;
        let bl_ed_idx = match ed_to_bl_ed.get(&ed_idx) {
            Some(&v) => v,
            None => {
                let ed = mesh.edge_descriptor(EdgeRegionIndex::from_nr1(ed_idx)).expect("edge descriptor").clone();
                let mut new_ed = EdgeRegion::default();
                new_ed.set_edgenr(ed.edgenr());
                set_edge_domains(
                    &mut new_ed,
                    if ed.surfnr(0) == domain { new_domain } else { ed.surfnr(0) },
                    if ed.surfnr(1) == domain { new_domain } else { ed.surfnr(1) },
                );
                new_ed.name.set(Some(ed.name.get().to_owned()));
                let v = mesh.add_edge_descriptor(new_ed).nr1();
                ed_to_bl_ed.insert(ed_idx, v);
                v
            }
        };
        let mut newpts = vec![pi];
        let mut newparam = vec![wparam[0]];
        let mut dist = 0.0;
        for (i, &t) in thicknesses.iter().enumerate() {
            dist += t;
            newpts.push(mapto[pik][i]);
            newparam.push(param_at(dist * gv_len));
        }
        newpts.push(wpts[j]);
        newparam.push(wparam[j]);
        for i in 0..newpts.len() - 1 {
            let mut s = mesh.segments()[wsegs[0]];
            s.set_index(EdgeRegionIndex::from_nr1(if i + 2 < newpts.len() { bl_ed_idx } else { ed_idx }));
            let a = if forward { 0 } else { 1 };
            s[a] = newpts[i];
            s[1 - a] = newpts[i + 1];
            s.epgeominfo_mut(a).dist = newparam[i];
            s.epgeominfo_mut(1 - a).dist = newparam[i + 1];
            *s.geominfo_mut(0) = PointGeomInfo::default();
            *s.geominfo_mut(1) = PointGeomInfo::default();
            if i < j {
                *mesh.segment_mut(SegmentIndex::from_usize(wsegs[i])).expect("segment") = s;
            } else {
                mesh.add_segment(s);
            }
        }
        for i in newpts.len() - 1..j {
            let sg = mesh.segment_mut(SegmentIndex::from_usize(wsegs[i])).expect("segment");
            sg[0] = PointIndex::INVALID;
            sg[1] = PointIndex::INVALID;
        }
    }

    // the quads, and the segments in front of the layer
    for &si in &moved_segs {
        let seg = mesh.segments()[si];
        let mut swap = false;
        let (pm0, pm1) = (mapto[pidx(seg[0])].clone(), mapto[pidx(seg[1])].clone());
        let mut s = seg;
        *s.geominfo_mut(0) = PointGeomInfo::default();
        *s.geominfo_mut(1) = PointGeomInfo::default();
        s[0] = *pm0.last().expect("new point");
        s[1] = *pm1.last().expect("new point");
        s[2] = PointIndex::INVALID;
        let key = seg.index().nr1();
        let front = *edge_to_new_edge.entry(key).or_insert_with(|| {
            let orig_ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor").clone();
            let mut ed = EdgeRegion::default();
            ed.set_edgenr(next_edge_nr);
            next_edge_nr += 1;
            set_edge_domains(
                &mut ed,
                if orig_ed.surfnr(0) == domain { domain } else { new_domain },
                if orig_ed.surfnr(1) == domain { domain } else { new_domain },
            );
            ed.name.set(Some(format!("moved_{}", orig_ed.name.get())));
            mesh.add_edge_descriptor(ed).nr1()
        });
        s.set_index(EdgeRegionIndex::from_nr1(front));
        mesh.add_segment(s);
        for i in 0..thicknesses.len() {
            let (pi0, pi1) = if i == 0 { (seg[0], seg[1]) } else { (pm0[i - 1], pm1[i - 1]) };
            let (pi2, pi3) = (pm1[i], pm0[i]);
            if i == 0 {
                let (q0, q1, r0) = (pt(mesh, pi0), pt(mesh, pi1), pt(mesh, pi2));
                let n = [-q1[1] + q0[1], q1[0] - q0[0]];
                let v = [r0[0] - q0[0], r0[1] - q0[1]];
                if n[0] * v[0] + n[1] * v[1] < 0.0 {
                    swap = true;
                }
            }
            let mut newel = Element2d::new(ElementType::Quad).expect("quad");
            newel[0] = pi0;
            newel[1] = pi1;
            newel[2] = pi2;
            newel[3] = pi3;
            newel.set_index(netgen_mesh::FaceRegionIndex::from_nr1(new_domain));
            if swap {
                let (a, b, c, d) = (newel[0], newel[1], newel[2], newel[3]);
                newel[0] = b;
                newel[1] = a;
                newel[2] = d;
                newel[3] = c;
            }
            for gi in newel.geominfo_mut() {
                *gi = PointGeomInfo::default();
            }
            mesh.add_surface_element(newel);
        }
        let old = mesh.edge_descriptor_mut(mesh.segments()[si].index()).expect("edge descriptor");
        let (s0, s1) = (old.surfnr(0), old.surfnr(1));
        set_edge_domains(old, if s0 == domain { new_domain } else { s0 }, if s1 == domain { new_domain } else { s1 });
    }

    let mut info = BoundaryLayer2dInfo {
        domain,
        new_domain,
        make_new_domain: should_make_new_domain,
        n_edge_descriptors: max_edge_nr,
        ..Default::default()
    };
    for &si in &moved_segs {
        let idx = mesh.segments()[si].index().nr1();
        if !info.moved_edge_descriptors.contains(&idx) {
            info.moved_edge_descriptors.push(idx);
        }
    }
    info.front_edge_descriptors = edge_to_new_edge.values().copied().collect();
    for (&o, &b) in &ed_to_bl_ed {
        info.bl_edge_descriptors.push(b);
        info.bl_edge_descriptors_orig.push(o);
    }
    mesh.compress();
    mesh.calc_surfaces_of_node();
    Ok(info)
}

/// Inserts the boundary layers of `layers` (`InsertBoundaryLayers2d`).
///
/// # Errors
///
/// See [`insert_boundary_layer_2d`]; also for no thickness or no matching
/// domain.
pub fn insert_boundary_layers_2d(
    mesh: &mut Mesh,
    layers: &[BoundaryLayerParameters],
    face_names: &[String],
) -> Result<Vec<BoundaryLayer2dInfo>, BoundaryLayerError> {
    let mut infos = Vec::new();
    for blp in layers {
        let thicknesses = blp.thickness.clone();
        let mut domains: Vec<i32> = Vec::new();
        match &blp.domain {
            Selection::Nr(d) => domains.push(*d),
            Selection::Name(s) => {
                for i in 1..=mesh.n_domains() {
                    if name_matches(mesh.material(i), s) {
                        domains.push(i);
                    }
                }
                for (i, name) in face_names.iter().enumerate() {
                    if name_matches(name, s) && !domains.contains(&(i as i32 + 1)) {
                        domains.push(i as i32 + 1);
                    }
                }
                if domains.is_empty() {
                    return Err(err(format!("Boundary layer in 2d: no domain matches '{s}'")));
                }
            }
            Selection::List(ds) => domains.extend_from_slice(ds),
        }
        let mut boundaries: Vec<i32> = Vec::new();
        match &blp.boundary {
            Selection::Nr(b) => boundaries.push(*b),
            Selection::Name(s) => {
                for ed in mesh.edge_descriptors() {
                    if name_matches(ed.name.get(), s) && !boundaries.contains(&ed.edgenr()) {
                        boundaries.push(ed.edgenr());
                    }
                }
            }
            Selection::List(bs) => boundaries.extend_from_slice(bs),
        }
        if thicknesses.is_empty() {
            return Err(err("Boundary layer in 2d: no thickness given"));
        }
        let make_new_domain = blp.new_material.is_some();
        for domain in domains {
            let info = insert_boundary_layer_2d(mesh, domain, &thicknesses, make_new_domain, &boundaries)?;
            if make_new_domain {
                if let Some(NewMaterial::Single(mat)) = &blp.new_material {
                    mesh.set_material(info.new_domain, mat);
                }
            }
            infos.push(info);
        }
    }
    Ok(infos)
}

/// Merges layers that make no domain of their own back into their domain
/// (`FinalizeBoundaryLayers2d`).
pub fn finalize_boundary_layers_2d(mesh: &mut Mesh, infos: &[BoundaryLayer2dInfo]) {
    let mut any = false;
    let mut n_edge_descriptors = mesh.edge_descriptors().len() as i32;
    for info in infos {
        if info.make_new_domain {
            continue;
        }
        any = true;
        n_edge_descriptors = n_edge_descriptors.min(info.n_edge_descriptors);
        for k in 0..mesh.surface_elements().len() {
            let sei = netgen_mesh::SurfaceElementIndex::from_usize(k);
            let el = mesh.surface_element_mut(sei).expect("element");
            if el.index() == netgen_mesh::FaceRegionIndex::from_nr1(info.new_domain) {
                el.set_index(netgen_mesh::FaceRegionIndex::from_nr1(info.domain));
            }
        }
        for k in 0..mesh.segments().len() {
            let s = mesh.segment_mut(SegmentIndex::from_usize(k)).expect("segment");
            if info.front_edge_descriptors.contains(&s.index().nr1()) {
                s[0] = PointIndex::INVALID;
                s[1] = PointIndex::INVALID;
            }
        }
        for i in 0..info.bl_edge_descriptors.len() {
            for k in 0..mesh.segments().len() {
                let s = mesh.segment_mut(SegmentIndex::from_usize(k)).expect("segment");
                if s.index().nr1() == info.bl_edge_descriptors[i] {
                    s.set_index(EdgeRegionIndex::from_nr1(info.bl_edge_descriptors_orig[i]));
                }
            }
        }
        for &edi in &info.moved_edge_descriptors {
            let ed = mesh.edge_descriptor_mut(EdgeRegionIndex::from_nr1(edi)).expect("edge descriptor");
            let (s0, s1) = (ed.surfnr(0), ed.surfnr(1));
            set_edge_domains(
                ed,
                if s0 == info.new_domain { info.domain } else { s0 },
                if s1 == info.new_domain { info.domain } else { s1 },
            );
        }
    }
    if !any {
        return;
    }
    mesh.compress();
    mesh.edge_descriptors_mut().truncate(n_edge_descriptors.max(0) as usize);
    mesh.calc_surfaces_of_node();
}
