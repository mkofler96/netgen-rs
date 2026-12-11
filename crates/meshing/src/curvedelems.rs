//! Curved (high-order) elements (`CurvedElements::BuildCurvedElements` of
//! `curvedelems.cpp`): every topology edge and face on the geometry gets
//! the coefficients of its bubble functions, fitted by least squares
//! (edges) or by projection onto an orthogonal basis (faces) to the
//! geometry at Gauss points, the coefficients the mesh stores
//! ([`netgen_mesh::curved::CurvedElements`]).
//!
//! Upstream's dense inverse for four or more unknowns is compiled out
//! (`CHOL`), so edges of order five and higher get zero coefficients and
//! stay straight; the port does the same. Evaluating curved elements
//! (`CalcElementTransformation` and friends) is not ported yet.

use std::collections::HashMap;

use netgen_gprim::math::cos;
use netgen_gprim::{Point3, Vec3};
use netgen_mesh::curved::CurvedElements;
use netgen_mesh::identifications::IdType;
use netgen_mesh::{EdgePointGeomInfo, ElementType, Mesh, PointGeomInfo, PointIndex};

use crate::basegeom::NetgenGeometry;
use crate::geometry::RefinementGeometry;

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

/// Gauss-Legendre points and weights on (0, 1) (`ComputeGaussRule`).
fn compute_gauss_rule(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut xi = vec![0.0; n];
    let mut wi = vec![0.0; n];
    let m = n.div_ceil(2);
    for i in 1..=m {
        let mut z = cos(std::f64::consts::PI * (i as f64 - 0.25) / (n as f64 + 0.5));
        let mut pp;
        loop {
            let (mut p1, mut p2) = (1.0, 0.0);
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / j as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-14 {
                break;
            }
        }
        xi[i - 1] = 0.5 * (1.0 - z);
        xi[n - i] = 0.5 * (1.0 + z);
        let w = 1.0 / ((1.0 - z * z) * pp * pp);
        wi[i - 1] = w;
        wi[n - i] = w;
    }
    (xi, wi)
}

/// Integrated Legendre polynomials from order 2 to `n` at `x` in (-1, 1)
/// (`CalcEdgeShape`).
fn calc_edge_shape(n: i32, x: f64, shape: &mut [f64]) {
    let (mut p1, mut p2, mut p3);
    p1 = x;
    p2 = -1.0;
    for j in 2..=n {
        p3 = p2;
        p2 = p1;
        p1 = ((2 * j - 3) as f64 * x * p2 - (j - 3) as f64 * p3) / j as f64;
        shape[(j - 2) as usize] = p1;
    }
}

/// `L_i(x / t) t^i` (`CalcScaledEdgeShape`).
fn calc_scaled_edge_shape(n: i32, x: f64, t: f64, shape: &mut [f64]) {
    let (mut p1, mut p2) = (x, -1.0);
    let tt = t * t;
    for j in 0..=n - 2 {
        let p3 = p2;
        p2 = p1;
        let c0 = (2 * j + 1) as f64 / (j + 2) as f64;
        let c1 = -((j - 1) as f64) / (j + 2) as f64;
        p1 = c0 * x * p2 + c1 * tt * p3;
        shape[j as usize] = p1;
    }
}

/// Three-term recursion of the Jacobi polynomials `P^(al, be)`
/// (`JacobiRecPol`).
struct JacobiRecPol {
    a: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
}

impl JacobiRecPol {
    fn new(maxorder: usize, al: f64, be: f64) -> Self {
        let (mut a, mut b, mut c) = (vec![0.0; maxorder + 1], vec![0.0; maxorder + 1], vec![0.0; maxorder + 1]);
        for i in 0..=maxorder {
            let fi = i as f64;
            let den = 2.0 * (fi + 1.0) * (fi + al + be + 1.0) * (2.0 * fi + al + be);
            a[i] = (2.0 * fi + al + be + 1.0) * (al * al - be * be) / den;
            b[i] = (2.0 * fi + al + be) * (2.0 * fi + al + be + 1.0) * (2.0 * fi + al + be + 2.0) / den;
            c[i] = 2.0 * (fi + al) * (fi + be) * (2.0 * fi + al + be + 2.0) / den;
        }
        Self { a, b, c }
    }

    fn evaluate(&self, n: i32, x: f64, values: &mut [f64]) {
        let (mut p1, mut p2) = (1.0, 0.0);
        if n >= 0 {
            p2 = 1.0;
            values[0] = 1.0;
        }
        if n >= 1 {
            p1 = self.a[0] + self.b[0] * x;
            values[1] = p1;
        }
        for i in 1..n.max(0) as usize {
            let p3 = p2;
            p2 = p1;
            p1 = (self.a[i] + self.b[i] * x) * p2 - self.c[i] * p3;
            values[i + 1] = p1;
        }
    }

    fn evaluate_scaled(&self, n: i32, x: f64, y: f64, values: &mut [f64]) {
        let (mut p1, mut p2) = (1.0, 0.0);
        if n >= 0 {
            p2 = 1.0;
            values[0] = 1.0;
        }
        if n >= 1 {
            p1 = self.a[0] * y + self.b[0] * x;
            values[1] = p1;
        }
        for i in 1..n.max(0) as usize {
            let p3 = p2;
            p2 = p1;
            p1 = (self.a[i] * y + self.b[i] * x) * p2 - self.c[i] * y * y * p3;
            values[i + 1] = p1;
        }
    }
}

/// Face bubbles of a triangle up to order `n` (`CalcTrigShape`).
fn calc_trig_shape(n: i32, x: f64, y: f64, shape: &mut [f64], jac: &dyn Fn(usize) -> JacobiRecPol) {
    if n < 3 {
        return;
    }
    let mut hx = vec![0.0; 50];
    let mut hy = vec![0.0; 50 * 50];
    jac(2).evaluate_scaled(n - 3, x, 1.0 - y, &mut hx);
    for ix in 0..=(n - 3) as usize {
        jac(2 * ix + 5).evaluate(n - 3, 2.0 * y - 1.0, &mut hy[50 * ix..]);
    }
    let bub = (1.0 + x - y) * y * (1.0 - x - y);
    for h in hx.iter_mut().take((n - 3) as usize + 1) {
        *h *= bub;
    }
    let mut ii = 0;
    for ix in 0..=(n - 3) as usize {
        for iy in 0..=(n - 3) as usize - ix {
            shape[ii] = hx[ix] * hy[iy + 50 * ix];
            ii += 1;
        }
    }
}

/// Tensor-product Jacobi(2,2) bubbles of a quad (`CalcQuadShapeLambda`).
fn calc_quad_shape(n: i32, x: f64, y: f64, shape: &mut [f64], jac22: &JacobiRecPol) {
    if n < 2 {
        return;
    }
    let bub = (1.0 - x * x) * (1.0 - y * y);
    let mut vx = vec![0.0; n.max(1) as usize];
    let mut vy = vec![0.0; n.max(1) as usize];
    jac22.evaluate(n - 2, x, &mut vx);
    jac22.evaluate(n - 2, y, &mut vy);
    let mut ii = 0;
    for ix in 0..=(n - 2) as usize {
        for iy in 0..=(n - 2) as usize {
            shape[ii] = bub * vx[ix] * vy[iy];
            ii += 1;
        }
    }
}

/// `CalcInverse` of a dense matrix (row-major): the closed forms up to
/// 3 x 3; larger matrices are left zero, as upstream's compiled-out general
/// case leaves them.
/// `CalcInverse (Mat<2,2>)`: zero for a singular matrix.
fn inverse2(m: &[[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    if det == 0.0 {
        return [[0.0; 2]; 2];
    }
    let idet = 1.0 / det;
    [[idet * m[1][1], -idet * m[0][1]], [-idet * m[1][0], idet * m[0][0]]]
}

/// `CalcInverse (Mat<3,2>, Mat<2,3>)`: (A^T A)^-1 A^T.
fn pseudo_inverse32(m: &[[f64; 2]; 3]) -> [[f64; 3]; 2] {
    let mut a = [[0.0f64; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            let mut sum = 0.0;
            for k in 0..3 {
                sum += m[k][i] * m[k][j];
            }
            a[i][j] = sum;
        }
    }
    let ainv = inverse2(&a);
    let mut inv = [[0.0f64; 3]; 2];
    for i in 0..2 {
        for j in 0..3 {
            let mut sum = 0.0;
            for k in 0..2 {
                sum += ainv[i][k] * m[j][k];
            }
            inv[i][j] = sum;
        }
    }
    inv
}

/// The weight of a rational quadratic edge through `p1`, `p3`, `p2`: the
/// line search of upstream for the weight whose midpoint is closest to its
/// projection.
fn rational_weight(p1: &Point3, p2: &Point3, p3: &Point3, mut project: impl FnMut(&mut Point3)) -> f64 {
    let (mut wold, mut w, mut dw) = (1.0f64, 1.0f64, 0.1f64);
    let mut dold = 1e99;
    while dw.abs() > 1e-12 {
        let mut v05 = 0.25 * p1.to_vector() + (0.5 * w) * p3.to_vector() + 0.25 * p2.to_vector();
        let den = 1.0 + (w - 1.0) * 0.5;
        for k in 0..3 {
            v05[k] /= den;
        }
        let p05 = v05.to_point();
        let mut pp05 = p05;
        project(&mut pp05);
        let d = netgen_gprim::dist(&pp05, &p05);
        if d < dold {
            dold = d;
            wold = w;
            w += dw;
        } else {
            dw *= -0.7;
            w = wold + dw;
        }
    }
    w
}

fn calc_inverse(m: &[f64], n: usize) -> Vec<f64> {
    let mut inv = vec![0.0; n * n];
    match n {
        1 => {
            if m[0] != 0.0 {
                inv[0] = 1.0 / m[0];
            }
        }
        2 => {
            let det = m[0] * m[3] - m[1] * m[2];
            if det != 0.0 {
                let d = 1.0 / det;
                inv[0] = d * m[3];
                inv[3] = d * m[0];
                inv[1] = -d * m[1];
                inv[2] = -d * m[2];
            }
        }
        3 => {
            let det = m[0] * m[4] * m[8] + m[1] * m[5] * m[6] + m[2] * m[3] * m[7]
                - m[0] * m[5] * m[7]
                - m[1] * m[3] * m[8]
                - m[2] * m[4] * m[6];
            if det != 0.0 {
                let d = 1.0 / det;
                inv[0] = d * (m[4] * m[8] - m[5] * m[7]);
                inv[3] = (-d) * (m[3] * m[8] - m[5] * m[6]);
                inv[6] = d * (m[3] * m[7] - m[4] * m[6]);
                inv[1] = (-d) * (m[1] * m[8] - m[2] * m[7]);
                inv[4] = d * (m[0] * m[8] - m[2] * m[6]);
                inv[7] = (-d) * (m[0] * m[7] - m[1] * m[6]);
                inv[2] = d * (m[1] * m[5] - m[2] * m[4]);
                inv[5] = (-d) * (m[0] * m[5] - m[2] * m[3]);
                inv[8] = d * (m[0] * m[4] - m[1] * m[3]);
            }
        }
        _ => {}
    }
    inv
}

/// The topology queries curving needs, from the mesh's numbering.
#[derive(Clone)]
pub(crate) struct Topo {
    pub(crate) edges: Vec<[PointIndex; 2]>,
    pub(crate) faces: Vec<[PointIndex; 4]>,
    edge_of: HashMap<[PointIndex; 2], usize>,
    face_of: HashMap<Vec<PointIndex>, usize>,
    vert2element: Vec<Vec<usize>>,
    vert2surfel: Vec<Vec<usize>>,
}

impl Topo {
    pub(crate) fn new(mesh: &Mesh) -> Self {
        let t = mesh.topology_numbering();
        let mut edge_of = HashMap::new();
        for (i, e) in t.edges.iter().enumerate() {
            edge_of.insert(Self::sorted2(e[0], e[1]), i);
        }
        let mut face_of = HashMap::new();
        for (i, f) in t.faces.iter().enumerate() {
            face_of.insert(Self::key(&f[..if f[3].is_valid() { 4 } else { 3 }]), i);
        }
        let np = mesh.points().len();
        let mut vert2element = vec![Vec::new(); np];
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            for &v in el.vertices() {
                vert2element[pidx(v)].push(i);
            }
        }
        let mut vert2surfel = vec![Vec::new(); np];
        for (i, el) in mesh.surface_elements().iter().enumerate() {
            for &v in el.vertices() {
                vert2surfel[pidx(v)].push(i);
            }
        }
        Self { edges: t.edges.clone(), faces: t.faces.clone(), edge_of, face_of, vert2element, vert2surfel }
    }

    pub(crate) fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
        if b < a {
            [b, a]
        } else {
            [a, b]
        }
    }

    pub(crate) fn key(v: &[PointIndex]) -> Vec<PointIndex> {
        let mut k = v.to_vec();
        k.sort();
        k
    }

    pub(crate) fn edge(&self, a: PointIndex, b: PointIndex) -> usize {
        self.edge_of[&Self::sorted2(a, b)]
    }

    pub(crate) fn face_vertices(&self, f: usize) -> Vec<PointIndex> {
        let fv = self.faces[f];
        fv[..if fv[3].is_valid() { 4 } else { 3 }].to_vec()
    }

    pub(crate) fn face_is_trig(&self, f: usize) -> bool {
        !self.faces[f][3].is_valid()
    }

    /// `GetEdges` of a surface or volume element: the topology edges in the
    /// element type's local edge order.
    pub(crate) fn element_edges(&self, typ: ElementType, pnums: &[PointIndex]) -> Vec<usize> {
        typ.edges().iter().map(|e| self.edge(pnums[e[0] as usize], pnums[e[1] as usize])).collect()
    }

    /// `GetFaces` of a volume element: the topology faces in the element
    /// type's local face order.
    pub(crate) fn element_faces(&self, typ: ElementType, pnums: &[PointIndex]) -> Vec<usize> {
        typ.faces()
            .iter()
            .map(|f| {
                let nv = if f[3] < 0 { 3 } else { 4 };
                let v: Vec<PointIndex> = f[..nv].iter().map(|&k| pnums[k as usize]).collect();
                self.face_of[&Self::key(&v)]
            })
            .collect()
    }

    pub(crate) fn surface_face(&self, mesh: &Mesh, sei: usize) -> usize {
        self.face_of[&Self::key(mesh.surface_elements()[sei].vertices())]
    }

    /// `GetFace2SurfaceElement`: the last surface element with face `f`.
    fn face2surfel(&self, mesh: &Mesh, f: usize) -> Option<usize> {
        let key = Self::key(&self.face_vertices(f));
        (0..mesh.surface_elements().len()).rev().find(|&i| Self::key(mesh.surface_elements()[i].vertices()) == key)
    }

    /// `GetFaceEdges(fnr)`: the face's edges in the order of the reference
    /// face's edges, from the first volume element with the face (else
    /// its surface element's edges).
    fn face_edges(&self, mesh: &Mesh, f: usize) -> Vec<usize> {
        let pi = self.face_vertices(f);
        let face_type = if self.face_is_trig(f) { ElementType::Trig } else { ElementType::Quad };
        let nfa = face_type.edges().len();
        for &ei in &self.vert2element[pidx(pi[0])] {
            let el = &mesh.volume_elements()[ei];
            let ref_faces = el.typ().faces();
            let mut fa = None;
            for (m, rf) in ref_faces.iter().enumerate() {
                let mut cntv = 0;
                let mut j = 0;
                while j < nfa && rf[j] >= 0 {
                    for &p in &pi {
                        if el[rf[j] as usize] == p {
                            cntv += 1;
                        }
                    }
                    j += 1;
                }
                if cntv == pi.len() {
                    fa = Some(m);
                    break;
                }
            }
            if let Some(fa) = fa {
                let fa_ref_edges = face_type.edges();
                let mut fedges = vec![usize::MAX; nfa];
                let eledges = self.element_edges(el.typ(), el.pnums());
                for &e in &eledges {
                    let [vi1, vi2] = self.edges[e];
                    if pi.contains(&vi1) && pi.contains(&vi2) {
                        for k in 0..nfa {
                            let w1 = el[ref_faces[fa][fa_ref_edges[k][0] as usize] as usize];
                            let w2 = el[ref_faces[fa][fa_ref_edges[k][1] as usize] as usize];
                            if (w1 == vi1 && w2 == vi2) || (w1 == vi2 && w2 == vi1) {
                                fedges[k] = e;
                            }
                        }
                    }
                }
                return fedges;
            }
        }
        if let Some(sei) = self.face2surfel(mesh, f) {
            let el = &mesh.surface_elements()[sei];
            return self.element_edges(el.typ(), el.pnums());
        }
        Vec::new()
    }
}

impl NetgenGeometry {
    /// Curves the mesh's elements on this geometry, see
    /// [`build_curved_elements`].
    pub fn build_curved_elements(&self, mesh: &mut Mesh, aorder: i32, arational: bool) {
        build_curved_elements(self, mesh, aorder, arational);
    }
}

/// Curves the mesh's elements to order `aorder` on geometry `geo`
/// (`BuildCurvedElements(&refinement, aorder, arational)`); the result
/// is `mesh.curved`.
pub fn build_curved_elements(geo: &dyn RefinementGeometry, mesh: &mut Mesh, aorder: i32, arational: bool) {
    let mut ce = CurvedElements::new();
    ce.ishighorder = false;
    ce.order = aorder;
    mesh.update_topology();
    let top = Topo::new(mesh);
    ce.rational = arational;
    let rational = arational;
    let nedges = top.edges.len();
    let nfaces = top.faces.len();
    ce.edgeorder = vec![1; nedges];
    ce.faceorder = vec![1; nfaces];
    if rational {
        ce.edgeweight = vec![1.0; nedges];
    }
    if aorder <= 1 {
        if mesh.volume_elements().iter().any(|e| e.typ() == ElementType::Tet10) {
            ce.ishighorder = true;
        }
        mesh.curved = ce;
        return;
    }
    let aorder = if rational { 2 } else { aorder };

    if mesh.dimension() == 3 {
        for sel in mesh.surface_elements() {
            for e in top.element_edges(sel.typ(), sel.pnums()) {
                ce.edgeorder[e] = aorder;
            }
            ce.faceorder[top.face_of[&Topo::key(sel.vertices())]] = aorder;
        }
    }
    for seg in mesh.segments() {
        ce.edgeorder[top.edge(seg[0], seg[1])] = aorder;
    }

    // offset points of boundary layers
    let mut offset_map: Option<Vec<PointIndex>> = None;
    let idents = mesh.identifications();
    for identnr in 1..=idents.max_nr() {
        if idents.typ(identnr) == IdType::OFFSET_POINT {
            let tmp = idents.map(identnr, mesh.points().len(), false);
            match &mut offset_map {
                None => offset_map = Some(tmp),
                Some(m) => {
                    for (i, &p) in tmp.iter().enumerate() {
                        if p.is_valid() {
                            m[i] = p;
                        }
                    }
                }
            }
        }
    }
    let bl_valid = |pi: PointIndex| offset_map.as_ref().is_some_and(|m| pidx(pi) < m.len() && m[pidx(pi)].is_valid());
    if offset_map.is_some() {
        for e in 0..nedges {
            let [p1, p2] = top.edges[e];
            if bl_valid(p1) || bl_valid(p2) {
                ce.edgeorder[e] = ce.edgeorder[e].max(aorder);
            }
        }
        for f in 0..nfaces {
            if top.face_vertices(f).iter().any(|&v| bl_valid(v)) {
                ce.faceorder[f] = ce.faceorder[f].max(aorder);
            }
        }
    }
    if rational {
        ce.edgeorder.iter_mut().for_each(|o| *o = 2);
        ce.faceorder.iter_mut().for_each(|o| *o = 1);
    }

    let mut nd = 0;
    ce.edgecoeffsindex = vec![0; nedges + 1];
    for i in 0..nedges {
        ce.edgecoeffsindex[i] = nd;
        nd += (ce.edgeorder[i] - 1).max(0);
    }
    ce.edgecoeffsindex[nedges] = nd;
    ce.edgecoeffs = vec![Vec3::splat(0.0); nd as usize];
    nd = 0;
    ce.facecoeffsindex = vec![0; nfaces + 1];
    for i in 0..nfaces {
        ce.facecoeffsindex[i] = nd;
        let o = ce.faceorder[i];
        nd += if top.face_is_trig(i) { ((o - 1) * (o - 2) / 2).max(0) } else { ((o - 1) * (o - 1)).max(0) };
    }
    ce.facecoeffsindex[nfaces] = nd;
    ce.facecoeffs = vec![Vec3::splat(0.0); nd as usize];

    let (xi, weight) = compute_gauss_rule((aorder + 4) as usize);
    let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();

    // least squares fit of an edge's bubbles to the points between
    let fit_edge = |ce: &mut CurvedElements, e: usize, order1: i32, between: &dyn Fn(f64) -> (Point3, Point3)| {
        let ndof = (order1 - 1).max(0) as usize;
        let mut shape = vec![0.0; ndof];
        let mut mat = vec![0.0; ndof * ndof];
        let mut rhs = vec![0.0; ndof * 3];
        for j in 0..xi.len() {
            let (p, pp) = between(xi[j]);
            let dist = pp - p;
            calc_edge_shape(order1, 2.0 * xi[j] - 1.0, &mut shape);
            for k in 0..ndof {
                for l in 0..ndof {
                    mat[k * ndof + l] += weight[j] * shape[k] * shape[l];
                }
            }
            for k in 0..ndof {
                for l in 0..3 {
                    rhs[k * 3 + l] += weight[j] * shape[k] * dist[l];
                }
            }
        }
        let inv = calc_inverse(&mat, ndof);
        let first = ce.edgecoeffsindex[e] as usize;
        for i in 0..ndof {
            for k in 0..3 {
                // Mult (inv, rhs, sol)
                let mut sum = 0.0;
                for l in 0..ndof {
                    sum += inv[i * ndof + l] * rhs[l * 3 + k];
                }
                ce.edgecoeffs[first + i][k] = sum;
            }
        }
    };

    // edges of surface elements, from the faces' PointBetween
    if mesh.dimension() == 3 || rational {
        let mut surfnr = vec![-1i32; nedges];
        let mut gi0 = vec![PointGeomInfo::default(); nedges];
        let mut gi1 = vec![PointGeomInfo::default(); nedges];
        for el in mesh.surface_elements() {
            let edgenrs = top.element_edges(el.typ(), el.pnums());
            let edges = el.typ().edges();
            for (i2, &enr) in edgenrs.iter().enumerate() {
                surfnr[enr] = mesh.face_descriptor(el.index()).map_or(0, |fd| fd.surfnr());
                let (a, b) = (edges[i2][0] as usize, edges[i2][1] as usize);
                if el[a] < el[b] {
                    gi0[enr] = el.geominfo()[a];
                    gi1[enr] = el.geominfo()[b];
                } else {
                    gi1[enr] = el.geominfo()[a];
                    gi0[enr] = el.geominfo()[b];
                }
            }
        }
        for e in 0..nedges {
            if surfnr[e] == -1 {
                continue;
            }
            let [pi1, pi2] = top.edges[e];
            let swap = pi1 > pi2;
            let (p1, p2) = (pt(pi1), pt(pi2));
            let order1 = ce.edgeorder[e];
            if rational && order1 >= 2 {
                // the middle control point from the normals at the ends,
                // the weight by a line search on the projected midpoint
                let pm = netgen_gprim::point::center2(&p1, &p2);
                let n1 = geo.normal(surfnr[e], &p1, Some(&gi0[e]));
                let n2 = geo.normal(surfnr[e], &p2, Some(&gi1[e]));
                let m = [[n1 * n1, n1 * n2], [n1 * n2, n2 * n2]];
                let rhs = [n1 * (p1 - pm), n2 * (p2 - pm)];
                let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
                let p3 = if det.abs() > 1e-10 {
                    let inv = inverse2(&m);
                    let mut sol = [0.0; 2];
                    for i in 0..2 {
                        for j in 0..2 {
                            sol[i] += inv[i][j] * rhs[j];
                        }
                    }
                    pm + sol[0] * n1 + sol[1] * n2
                } else {
                    pm
                };
                ce.edgecoeffs[ce.edgecoeffsindex[e] as usize] = p3.to_vector();
                let w = rational_weight(&p1, &p2, &p3, |pp| {
                    geo.project_point_gi(surfnr[e], pp, &mut gi0[e]);
                });
                ce.edgeweight[e] = w;
                continue;
            }
            let between = |x: f64| {
                if swap {
                    (p1 + x * (p2 - p1), geo.point_between(&p1, &p2, x, surfnr[e], &gi0[e], &gi1[e]).0)
                } else {
                    (p2 + x * (p1 - p2), geo.point_between(&p2, &p1, x, surfnr[e], &gi1[e], &gi0[e]).0)
                }
            };
            fit_edge(&mut ce, e, order1, &between);
        }
    }

    // edges of segments, from the edges' PointBetween
    let mut use_edge = vec![false; nedges];
    let mut edge_gi0 = vec![EdgePointGeomInfo::default(); nedges];
    let mut edge_gi1 = vec![EdgePointGeomInfo::default(); nedges];
    let mut edge_geoedgenr = vec![-1i32; nedges];
    let mut edge_surfnr1 = vec![0i32; nedges];
    let mut edge_surfnr2 = vec![0i32; nedges];
    let mut swap_edge = vec![false; nedges];
    for seg in mesh.segments() {
        let e = top.edge(seg[0], seg[1]);
        use_edge[e] = true;
        edge_gi0[e] = *seg.epgeominfo(0);
        edge_gi1[e] = *seg.epgeominfo(1);
        let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
        edge_surfnr1[e] = ed.surfnr(0);
        edge_surfnr2[e] = ed.surfnr(1);
        edge_geoedgenr[e] = ed.edgenr();
        swap_edge[e] = seg[0] > seg[1];
    }
    for e in 0..nedges {
        if !use_edge[e] {
            continue;
        }
        let [mut pi1, mut pi2] = top.edges[e];
        let swap = swap_edge[e];
        if swap {
            std::mem::swap(&mut pi1, &mut pi2);
        }
        let (p1, p2) = (pt(pi1), pt(pi2));
        let order1 = ce.edgeorder[e];
        let edgenr = edge_geoedgenr[e];
        if rational {
            // the middle control point where the end tangents meet
            let tau1 = geo.tangent(&p1, edge_surfnr2[e], edge_surfnr1[e], &edge_gi0[e], edgenr);
            let tau2 = geo.tangent(&p2, edge_surfnr2[e], edge_surfnr1[e], &edge_gi1[e], edgenr);
            let mut m = [[0.0f64; 2]; 3];
            let mut rhs = [0.0f64; 3];
            for j in 0..3 {
                m[j][0] = tau1[j];
                m[j][1] = -tau2[j];
                rhs[j] = p2[j] - p1[j];
            }
            let inv = pseudo_inverse32(&m);
            let mut sol = [0.0f64; 2];
            for i in 0..2 {
                for j in 0..3 {
                    sol[i] += inv[i][j] * rhs[j];
                }
            }
            let p3 = p1 + sol[0] * tau1;
            ce.edgecoeffs[ce.edgecoeffsindex[e] as usize] = p3.to_vector();
            let (s1, s2) = (edge_surfnr1[e], edge_surfnr2[e]);
            let w = rational_weight(&p1, &p2, &p3, |pp| {
                geo.project_point_edge(s1, s2, pp, Some(&mut edge_gi0[e]), edgenr);
            });
            ce.edgeweight[e] = w;
            continue;
        }
        let pbe = |a: &Point3, b: &Point3, x: f64, g1: &EdgePointGeomInfo, g2: &EdgePointGeomInfo| {
            geo.point_between_edge(a, b, x, edge_surfnr2[e], edge_surfnr1[e], edgenr, g1, g2).0
        };
        let between = |x: f64| {
            if swap {
                (p1 + x * (p2 - p1), pbe(&p1, &p2, x, &edge_gi0[e], &edge_gi1[e]))
            } else {
                (p2 + x * (p1 - p2), pbe(&p2, &p1, x, &edge_gi1[e], &edge_gi0[e]))
            }
        };
        fit_edge(&mut ce, e, order1, &between);
    }

    // faces
    let mut surfnr = vec![-1i32; nfaces];
    for i in 0..mesh.surface_elements().len() {
        let f = top.surface_face(mesh, i);
        surfnr[f] = mesh.face_descriptor(mesh.surface_elements()[i].index()).map_or(0, |fd| fd.surfnr());
    }
    if mesh.dimension() == 3 {
        let jac = |al: usize| JacobiRecPol::new(100, al as f64, 2.0);
        let jac22 = JacobiRecPol::new(100, 2.0, 2.0);
        for f in 0..nfaces {
            if surfnr[f] == -1 {
                continue;
            }
            let is_trig = top.face_is_trig(f);
            let has_inner = (is_trig && ce.order >= 3) || (!is_trig && ce.order >= 2);
            if !has_inner {
                continue;
            }
            let verts = top.face_vertices(f);
            let mut fnums = [0usize, 1, 2, 4];
            if is_trig {
                if verts[fnums[0]] > verts[fnums[1]] {
                    fnums.swap(0, 1);
                }
                if verts[fnums[1]] > verts[fnums[2]] {
                    fnums.swap(1, 2);
                }
                if verts[fnums[0]] > verts[fnums[1]] {
                    fnums.swap(0, 1);
                }
            } else {
                let mut fmin = 0;
                for j in 1..4 {
                    if verts[j] < verts[fmin] {
                        fmin = j;
                    }
                }
                fnums = [fmin, (fmin + 1) % 4, (fmin + 2) % 4, (fmin + 3) % 4];
                if verts[fnums[3]] < verts[fnums[1]] {
                    fnums.swap(1, 3);
                }
            }
            let order1 = ce.faceorder[f];
            let ndof =
                if is_trig { ((order1 - 1) * (order1 - 2) / 2).max(0) } else { ((order1 - 1) * (order1 - 1)).max(0) }
                    as usize;
            let mut shape = vec![0.0; ndof.max(1)];
            let mut dmat = vec![0.0; ndof];
            let mut rhs = vec![0.0; ndof * 3];
            let n = xi.len();
            let mut xia = Vec::with_capacity(n * n);
            for jx in 0..n {
                for jy in 0..n {
                    xia.push(if is_trig { [(1.0 - xi[jy]) * xi[jx], xi[jy]] } else { [xi[jx], xi[jy]] });
                }
            }
            let edgenrs = top.face_edges(mesh, f);
            let quad_lami =
                |x: [f64; 2]| [(1.0 - x[0]) * (1.0 - x[1]), x[0] * (1.0 - x[1]), x[0] * x[1], (1.0 - x[0]) * x[1]];
            let quad_mui =
                |x: [f64; 2]| [(1.0 - x[0]) + (1.0 - x[1]), x[0] + (1.0 - x[1]), x[0] + x[1], (1.0 - x[0]) + x[1]];
            let mut xa = Vec::with_capacity(n * n);
            for x in &xia {
                let mut pp = Point3::new(0.0, 0.0, 0.0);
                let (lami, mui) = if is_trig {
                    ([x[0], x[1], 1.0 - x[0] - x[1], 0.0], [0.0; 4])
                } else {
                    (quad_lami(*x), quad_mui(*x))
                };
                for k in 0..verts.len() {
                    pp += lami[k] * pt(verts[k]).to_vector();
                }
                for &e in &edgenrs {
                    let eorder = ce.edgeorder[e];
                    if eorder < 2 {
                        continue;
                    }
                    let first = ce.edgecoeffsindex[e] as usize;
                    let mut eshape = vec![0.0; (eorder - 1) as usize];
                    let [mut vi1, mut vi2] = top.edges[e];
                    if vi1 > vi2 {
                        std::mem::swap(&mut vi1, &mut vi2);
                    }
                    let v1 = verts.iter().position(|&v| v == vi1).expect("edge vertex");
                    let v2 = verts.iter().position(|&v| v == vi2).expect("edge vertex");
                    if is_trig {
                        calc_scaled_edge_shape(eorder, lami[v1] - lami[v2], lami[v1] + lami[v2], &mut eshape);
                    } else {
                        calc_edge_shape(eorder, mui[v1] - mui[v2], &mut eshape);
                        let s = lami[v1] + lami[v2];
                        eshape.iter_mut().for_each(|v| *v *= s);
                    }
                    for (k, es) in eshape.iter().enumerate() {
                        pp += *es * ce.edgecoeffs[first + k];
                    }
                }
                xa.push(pp);
            }
            let sei = top.face2surfel(mesh, f);
            let mut jj = 0;
            for jx in 0..n {
                for jy in 0..n {
                    let mut pp = xa[jj];
                    let (lami, wi): ([f64; 4], f64) = if is_trig {
                        let y = xi[jy];
                        let x = (1.0 - y) * xi[jx];
                        ([x, y, 1.0 - x - y, 0.0], weight[jx] * weight[jy] * (1.0 - y))
                    } else {
                        (quad_lami(xia[jj]), weight[jx] * weight[jy])
                    };
                    match sei {
                        Some(sei) => {
                            let sel = &mesh.surface_elements()[sei];
                            let nv = if is_trig { 3 } else { 4 };
                            let mut gc: Vec<PointGeomInfo> = sel.geominfo()[..nv].to_vec();
                            let mut gi = sel.geominfo()[0];
                            for k in 1..nv {
                                let (a, b) = gc.split_at_mut(k);
                                geo.align_geom_info(surfnr[f], &mut a[k - 1], &mut b[0]);
                            }
                            if is_trig {
                                gi.u = lami[fnums[0]] * gc[0].u + lami[fnums[1]] * gc[1].u + lami[fnums[2]] * gc[2].u;
                                gi.v = lami[fnums[0]] * gc[0].v + lami[fnums[1]] * gc[1].v + lami[fnums[2]] * gc[2].v;
                            } else {
                                gi.u = 0.0;
                                gi.v = 0.0;
                                for k in 0..4 {
                                    gi.u += lami[k] * gc[k].u;
                                    gi.v += lami[k] * gc[k].v;
                                }
                            }
                            if !geo.project_point_gi(surfnr[f], &mut pp, &mut gi) {
                                geo.project_point(surfnr[f], &mut pp);
                            }
                        }
                        None => {
                            geo.project_point(surfnr[f], &mut pp);
                        }
                    }
                    let mut dist = pp - xa[jj];
                    if is_trig {
                        calc_trig_shape(
                            order1,
                            lami[fnums[1]] - lami[fnums[0]],
                            1.0 - lami[fnums[1]] - lami[fnums[0]],
                            &mut shape,
                            &jac,
                        );
                    } else {
                        let mui = quad_mui(xia[jj]);
                        calc_quad_shape(
                            order1,
                            mui[fnums[1]] - mui[fnums[0]],
                            mui[fnums[3]] - mui[fnums[0]],
                            &mut shape,
                            &jac22,
                        );
                    }
                    for k in 0..ndof {
                        dmat[k] += wi * shape[k] * shape[k];
                    }
                    dist *= wi;
                    for k in 0..ndof {
                        for l in 0..3 {
                            rhs[k * 3 + l] += shape[k] * dist[l];
                        }
                    }
                    jj += 1;
                }
            }
            let first = ce.facecoeffsindex[f] as usize;
            for j in 0..ndof {
                for k in 0..3 {
                    ce.facecoeffs[first + j][k] = rhs[j * 3 + k] / dmat[j];
                }
            }
        }
    }

    // boundary layers: offset edges and faces copy their base's curvature
    if let Some(om) = &offset_map {
        for e in 0..nedges {
            let [p1, p2] = top.edges[e];
            if !bl_valid(p1) || !bl_valid(p2) {
                continue;
            }
            let (b1, b2) = (om[pidx(p1)], om[pidx(p2)]);
            if b1 == p1 && b2 == p2 {
                continue;
            }
            let Some(&base_edge) = top.edge_of.get(&Topo::sorted2(b1, b2)) else { continue };
            let ndof = ce.edgecoeffsindex[e + 1] - ce.edgecoeffsindex[e];
            let base_ndof = ce.edgecoeffsindex[base_edge + 1] - ce.edgecoeffsindex[base_edge];
            if base_ndof == 0 || ndof == 0 {
                continue;
            }
            let (first, base_first) = (ce.edgecoeffsindex[e] as usize, ce.edgecoeffsindex[base_edge] as usize);
            let base_len = (pt(b1) - pt(b2)).length();
            let offset_len = (pt(p1) - pt(p2)).length();
            let scale = if base_len > 1e-16 { offset_len / base_len } else { 1.0 };
            for j in 0..ndof.min(base_ndof) as usize {
                ce.edgecoeffs[first + j] = scale * ce.edgecoeffs[base_first + j];
            }
        }
        for f in 0..nfaces {
            let verts = top.face_vertices(f);
            if !verts.iter().all(|&v| bl_valid(v)) {
                continue;
            }
            let base_verts: Vec<PointIndex> = verts.iter().map(|&v| om[pidx(v)]).collect();
            if base_verts == verts {
                continue;
            }
            let mut base_face = None;
            for &sei in &top.vert2surfel[pidx(base_verts[0])] {
                let bf = top.surface_face(mesh, sei);
                let bfverts = top.face_vertices(bf);
                if bfverts.len() != verts.len() {
                    continue;
                }
                if base_verts.iter().all(|b| bfverts.contains(b)) {
                    base_face = Some(bf);
                    break;
                }
            }
            let Some(base_face) = base_face else { continue };
            let ndof = ce.facecoeffsindex[f + 1] - ce.facecoeffsindex[f];
            let base_ndof = ce.facecoeffsindex[base_face + 1] - ce.facecoeffsindex[base_face];
            if base_ndof == 0 || ndof == 0 {
                continue;
            }
            let area = |fv: &[PointIndex]| (pt(fv[1]) - pt(fv[0])).cross(&(pt(fv[2]) - pt(fv[0]))).length();
            let (base_area, offset_area) = (area(&base_verts), area(&verts));
            let scale = if base_area > 1e-30 { (offset_area / base_area).sqrt() } else { 1.0 };
            let (first, base_first) = (ce.facecoeffsindex[f] as usize, ce.facecoeffsindex[base_face] as usize);
            for j in 0..ndof.min(base_ndof) as usize {
                ce.facecoeffs[first + j] = scale * ce.facecoeffs[base_first + j];
            }
        }
    }

    compress_coefficients(&mut ce);
    ce.ishighorder = ce.order > 1;
    mesh.curved = ce;
    // Mesh::BuildCurvedElements
    mesh.update_curved_flags();
}

/// Drops the coefficients of straight edges and flat faces
/// (`CompressCoefficients`); the arrays keep their length.
pub(crate) fn compress_coefficients(ce: &mut CurvedElements) {
    let mut newbase = 0;
    for i in 0..ce.edgeorder.len() {
        let oldbase = ce.edgecoeffsindex[i];
        let nd = ce.edgecoeffsindex[i + 1] - oldbase;
        let mut curved = (0..nd).any(|j| ce.edgecoeffs[(oldbase + j) as usize].length() > 1e-12);
        if ce.rational {
            curved = true;
        }
        if curved && newbase != oldbase {
            for j in 0..nd {
                ce.edgecoeffs[(newbase + j) as usize] = ce.edgecoeffs[(oldbase + j) as usize];
            }
        }
        ce.edgecoeffsindex[i] = newbase;
        if !curved {
            ce.edgeorder[i] = 1;
        } else {
            newbase += nd;
        }
    }
    if let Some(l) = ce.edgecoeffsindex.last_mut() {
        *l = newbase;
    }
    newbase = 0;
    for i in 0..ce.faceorder.len() {
        let oldbase = ce.facecoeffsindex[i];
        let nd = ce.facecoeffsindex[i + 1] - oldbase;
        let curved = (0..nd).any(|j| ce.facecoeffs[(oldbase + j) as usize].length() > 1e-12);
        if curved && newbase != oldbase {
            for j in 0..nd {
                ce.facecoeffs[(newbase + j) as usize] = ce.facecoeffs[(oldbase + j) as usize];
            }
        }
        ce.facecoeffsindex[i] = newbase;
        if !curved {
            ce.faceorder[i] = 1;
        } else {
            newbase += nd;
        }
    }
    if let Some(l) = ce.facecoeffsindex.last_mut() {
        *l = newbase;
    }
}

/// The arithmetic the shape functions use, for plain numbers and for
/// ngcore's `AutoDiff<2>` (`AutoDiffRec`), whose division by a number is a
/// multiplication by its inverse.
pub trait Scalar: Copy {
    /// A constant.
    fn cst(v: f64) -> Self;
    /// `self + o`
    fn add(self, o: Self) -> Self;
    /// `self - o`
    fn sub(self, o: Self) -> Self;
    /// `self * o`
    fn mul(self, o: Self) -> Self;
    /// `s * self`
    fn smul(self, s: f64) -> Self;
    /// `self / s`
    fn sdiv(self, s: f64) -> Self;
    /// `s - self`
    fn rsub(self, s: f64) -> Self;
    /// `self - s`
    fn subs(self, s: f64) -> Self;
    /// `self / o`
    fn div(self, o: Self) -> Self;
    /// `ClampPyramidApex`: keeps `1 - z > 0` (the value only)
    fn clamp_apex(self) -> Self;
}

impl Scalar for f64 {
    fn cst(v: f64) -> Self {
        v
    }
    fn add(self, o: Self) -> Self {
        self + o
    }
    fn sub(self, o: Self) -> Self {
        self - o
    }
    fn mul(self, o: Self) -> Self {
        self * o
    }
    fn smul(self, s: f64) -> Self {
        s * self
    }
    fn sdiv(self, s: f64) -> Self {
        self / s
    }
    fn rsub(self, s: f64) -> Self {
        s - self
    }
    fn subs(self, s: f64) -> Self {
        self - s
    }
    fn div(self, o: Self) -> Self {
        self / o
    }
    fn clamp_apex(self) -> Self {
        let zmax = 1.0 - 1e-12;
        if self > zmax {
            zmax
        } else {
            self
        }
    }
}

/// `AutoDiff<N, double>` (ngcore's `AutoDiffRec`): a value and its `N`
/// partial derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ad<const N: usize> {
    /// The value.
    pub v: f64,
    /// The derivatives.
    pub d: [f64; N],
}

/// `AutoDiff<2>`.
pub type Ad2 = Ad<2>;

impl<const N: usize> Ad<N> {
    /// The variable `diffindex` with value `v`.
    pub fn var(v: f64, diffindex: usize) -> Self {
        let mut d = [0.0; N];
        d[diffindex] = 1.0;
        Self { v, d }
    }
}

impl<const N: usize> Scalar for Ad<N> {
    fn cst(v: f64) -> Self {
        Self { v, d: [0.0; N] }
    }
    fn add(self, o: Self) -> Self {
        Self { v: self.v + o.v, d: std::array::from_fn(|k| self.d[k] + o.d[k]) }
    }
    fn sub(self, o: Self) -> Self {
        Self { v: self.v - o.v, d: std::array::from_fn(|k| self.d[k] - o.d[k]) }
    }
    fn mul(self, o: Self) -> Self {
        Self { v: self.v * o.v, d: std::array::from_fn(|k| self.v * o.d[k] + o.v * self.d[k]) }
    }
    fn smul(self, s: f64) -> Self {
        Self { v: s * self.v, d: std::array::from_fn(|k| s * self.d[k]) }
    }
    fn sdiv(self, s: f64) -> Self {
        self.smul(1.0 / s)
    }
    fn rsub(self, s: f64) -> Self {
        Self { v: s - self.v, d: std::array::from_fn(|k| -self.d[k]) }
    }
    fn subs(self, s: f64) -> Self {
        Self { v: self.v - s, d: self.d }
    }
    /// `x * Inv1 (y)`
    fn div(self, o: Self) -> Self {
        let iv = 1.0 / o.v;
        let inv = Self { v: 1.0 / o.v, d: std::array::from_fn(|k| (-(iv * iv)) * o.d[k]) };
        self.mul(inv)
    }
    fn clamp_apex(mut self) -> Self {
        self.v = self.v.clamp_apex();
        self
    }
}

/// `CalcEdgeShapeLambda`.
fn edge_shape_lambda<T: Scalar>(n: i32, x: T, mut func: impl FnMut(usize, T)) {
    let (mut p1, mut p2) = (x, T::cst(-1.0));
    for j in 2..=n {
        let p3 = p2;
        p2 = p1;
        p1 = x.smul((2 * j - 3) as f64).mul(p2).sub(p3.smul((j - 3) as f64)).sdiv(j as f64);
        func((j - 2) as usize, p1);
    }
}

/// `CalcScaledEdgeShapeLambda`.
fn scaled_edge_shape_lambda<T: Scalar>(n: i32, x: T, t: T, mut func: impl FnMut(usize, T)) {
    let (mut p1, mut p2) = (x, T::cst(-1.0));
    let tt = t.mul(t);
    for j in 0..=n - 2 {
        let p3 = p2;
        p2 = p1;
        let c0 = (2 * j + 1) as f64 / (j + 2) as f64;
        let c1 = -((j - 1) as f64) / (j + 2) as f64;
        p1 = x.smul(c0).mul(p2).add(tt.smul(c1).mul(p3));
        func(j as usize, p1);
    }
}

impl JacobiRecPol {
    /// `EvaluateLambda`.
    fn evaluate_lambda<T: Scalar>(&self, n: i32, x: T, mut func: impl FnMut(usize, T)) {
        let (mut p1, mut p2) = (T::cst(1.0), T::cst(0.0));
        if n >= 0 {
            p2 = T::cst(1.0);
            func(0, p2);
        }
        if n >= 1 {
            p1 = T::cst(self.a[0]).add(x.smul(self.b[0]));
            func(1, p1);
        }
        for i in 1..n.max(0) as usize {
            let p3 = p2;
            p2 = p1;
            p1 = T::cst(self.a[i]).add(x.smul(self.b[i])).mul(p2).sub(p3.smul(self.c[i]));
            func(i + 1, p1);
        }
    }

    /// `EvaluateScaledLambda`.
    fn evaluate_scaled_lambda<T: Scalar>(&self, n: i32, x: T, y: T, mut func: impl FnMut(usize, T)) {
        let (mut p1, mut p2) = (T::cst(1.0), T::cst(0.0));
        if n >= 0 {
            p2 = T::cst(1.0);
            func(0, p2);
        }
        if n >= 1 {
            p1 = y.smul(self.a[0]).add(x.smul(self.b[0]));
            func(1, p1);
        }
        for i in 1..n.max(0) as usize {
            let p3 = p2;
            p2 = p1;
            p1 = y.smul(self.a[i]).add(x.smul(self.b[i])).mul(p2).sub(y.smul(self.c[i]).mul(y).mul(p3));
            func(i + 1, p1);
        }
    }
}

/// Evaluates curved elements (`CalcSegmentTransformation`,
/// `CalcSurfaceTransformation`) of a mesh with an up-to-date topology
/// numbering.
pub struct CurvedEvaluator<'m> {
    mesh: &'m Mesh,
    ce: &'m CurvedElements,
    topo: std::borrow::Cow<'m, Topo>,
}

/// The edge and face lookups of a mesh's topology numbering that
/// evaluators need; build it once per topology update and create
/// evaluators with [`CurvedEvaluator::with_topology`].
#[derive(Clone)]
pub struct EvaluatorTopology(Topo);

impl EvaluatorTopology {
    /// The lookups of `mesh`'s current topology numbering.
    pub fn new(mesh: &Mesh) -> Self {
        Self(Topo::new(mesh))
    }
}

/// The Jacobi polynomials `P^(i, 2)`, `i < 100` (`jacpols2`).
fn jacpols2() -> &'static [JacobiRecPol] {
    static T: std::sync::OnceLock<Vec<JacobiRecPol>> = std::sync::OnceLock::new();
    T.get_or_init(|| (0..100).map(|i| JacobiRecPol::new(100, i as f64, 2.0)).collect())
}

/// The Jacobi polynomials `P^(2, 2)` (`jacpol22`).
fn jacpol22() -> &'static JacobiRecPol {
    static T: std::sync::OnceLock<JacobiRecPol> = std::sync::OnceLock::new();
    T.get_or_init(|| JacobiRecPol::new(100, 2.0, 2.0))
}

impl<'m> CurvedEvaluator<'m> {
    /// An evaluator for `mesh` (call [`Mesh::update_topology`] first).
    pub fn new(mesh: &'m Mesh) -> Self {
        Self { mesh, ce: &mesh.curved, topo: std::borrow::Cow::Owned(Topo::new(mesh)) }
    }

    /// An evaluator for `mesh` with its coefficients and a prebuilt
    /// topology (cheap to create, unlike [`CurvedEvaluator::new`]).
    pub fn with_topology(mesh: &'m Mesh, topo: &'m EvaluatorTopology) -> Self {
        Self { mesh, ce: &mesh.curved, topo: std::borrow::Cow::Borrowed(&topo.0) }
    }

    /// An evaluator for `mesh` with the coefficients `ce` and the topology
    /// `topo` of the mesh.
    pub(crate) fn with_parts(mesh: &'m Mesh, ce: &'m CurvedElements, topo: &'m Topo) -> Self {
        Self { mesh, ce, topo: std::borrow::Cow::Borrowed(topo) }
    }

    fn pt(&self, pi: PointIndex) -> Point3 {
        *self.mesh.points()[pidx(pi)].point()
    }

    /// The point of segment `si` at `xi` and its derivative
    /// (`CalcSegmentTransformation`).
    pub fn segment_transformation(&self, si: usize, xi: f64) -> (Point3, Vec3) {
        let ce = &self.ce;
        let seg = self.mesh.segments()[si];
        if ce.order == 1 {
            let (p0, p1) = (self.pt(seg[0]).to_vector(), self.pt(seg[1]).to_vector());
            if !seg[2].is_valid() {
                return ((xi * p0 + (1.0 - xi) * p1).to_point(), p0 - p1);
            }
            let p2 = self.pt(seg[2]).to_vector();
            let x = 2.0 * (xi - 1.0) * (xi - 0.5) * p1 + 4.0 * xi * (1.0 - xi) * p2 + 2.0 * xi * (xi - 0.5) * p0;
            let d = (4.0 * xi - 1.0) * p0 + (4.0 * xi - 3.0) * p1 + (4.0 - 8.0 * xi) * p2;
            return (x.to_point(), d);
        }
        let edgenr = self.topo.edge(seg[0], seg[1]);
        let eorder = ce.edgeorder[edgenr];
        let ndof = 2 + (eorder - 1).max(0) as usize;
        let mut shapes = vec![0.0; ndof];
        let mut dshapes = vec![0.0; ndof];
        shapes[0] = xi;
        shapes[1] = 1.0 - xi;
        dshapes[0] = 1.0;
        dshapes[1] = -1.0;
        let (mut x2, mut fac) = (xi, 2.0);
        if seg[0] > seg[1] {
            x2 = 1.0 - xi;
            fac *= -1.0;
        }
        calc_edge_shape(eorder, 2.0 * x2 - 1.0, &mut shapes[2..]);
        // CalcEdgeDx
        {
            let (mut p1, mut p2) = (2.0 * x2 - 1.0, -1.0);
            let (mut p1dx, mut p2dx) = (1.0, 0.0);
            let x = 2.0 * x2 - 1.0;
            for j in 2..=eorder {
                let p3 = p2;
                p2 = p1;
                let p3dx = p2dx;
                p2dx = p1dx;
                p1 = ((2 * j - 3) as f64 * x * p2 - (j - 3) as f64 * p3) / j as f64;
                p1dx = ((2 * j - 3) as f64 * (x * p2dx + p2) - (j - 3) as f64 * p3dx) / j as f64;
                dshapes[(j - 2 + 2) as usize] = p1dx;
            }
        }
        for d in dshapes.iter_mut().skip(2) {
            *d *= fac;
        }
        let mut coefs = vec![self.pt(seg[0]).to_vector(), self.pt(seg[1]).to_vector()];
        let first = ce.edgecoeffsindex[edgenr] as usize;
        let next = ce.edgecoeffsindex[edgenr + 1] as usize;
        coefs.extend_from_slice(&ce.edgecoeffs[first..next]);
        let mut x = [0.0; 3];
        let mut d = [0.0; 3];
        for i in 0..ndof {
            for j in 0..3 {
                x[j] += shapes[i] * coefs[i][j];
            }
        }
        for i in 0..ndof {
            for j in 0..3 {
                d[j] += dshapes[i] * coefs[i][j];
            }
        }
        (Point3::new(x[0], x[1], x[2]), Vec3::new(d[0], d[1], d[2]))
    }

    /// The point of surface element `sei` at `xi` and its Jacobian
    /// (`CalcSurfaceTransformation` through `EvaluateMappingAD`).
    ///
    /// # Panics
    ///
    /// For element types other than triangles and quads (and their
    /// second-order variants), and rational curving of other than
    /// triangles.
    pub fn surface_transformation(&self, sei: usize, xi: [f64; 2]) -> (Point3, [[f64; 2]; 3]) {
        if self.ce.rational && self.ce.order >= 2 {
            return self.rational_surface_transformation(sei, xi);
        }
        let m = self.mapping(sei, Ad2::var(xi[0], 0), Ad2::var(xi[1], 1));
        (Point3::new(m[0].v, m[1].v, m[2].v), [m[0].d, m[1].d, m[2].d])
    }

    /// `EvaluateMappingAD<3>`.
    fn mapping<T: Scalar>(&self, sei: usize, x: T, y: T) -> [T; 3] {
        let ce = &self.ce;
        assert!(!(ce.rational && ce.order >= 2), "rational curved elements are not ported");
        let el = &self.mesh.surface_elements()[sei];
        let mut mx = [T::cst(0.0); 3];
        let add_point = |mx: &mut [T; 3], p: Point3, lam: T| {
            for k in 0..3 {
                mx[k] = mx[k].add(lam.smul(p[k]));
            }
        };
        let edgenrs = |s: &Self| s.topo.element_edges(el.typ(), el.pnums());
        match el.typ() {
            ElementType::Trig6 => {
                let lam3 = x.rsub(1.0).sub(y);
                let lami = [
                    x.mul(x.smul(2.0).subs(1.0)),
                    y.mul(y.smul(2.0).subs(1.0)),
                    lam3.mul(lam3.smul(2.0).subs(1.0)),
                    y.smul(4.0).mul(lam3),
                    x.smul(4.0).mul(lam3),
                    x.smul(4.0).mul(y),
                ];
                for j in 0..6 {
                    add_point(&mut mx, self.pt(el[j]), lami[j]);
                }
            }
            ElementType::Trig => {
                let lami = [x, y, x.rsub(1.0).sub(y)];
                for j in 0..3 {
                    add_point(&mut mx, self.pt(el[j]), lami[j]);
                }
                if ce.order == 1 {
                    return mx;
                }
                let enrs = edgenrs(self);
                let edges = ElementType::Trig.edges();
                for i in 0..3 {
                    let eorder = ce.edgeorder[enrs[i]];
                    if eorder >= 2 {
                        let first = ce.edgecoeffsindex[enrs[i]] as usize;
                        let (mut vi1, mut vi2) = (edges[i][0] as usize, edges[i][1] as usize);
                        if el[vi1] > el[vi2] {
                            std::mem::swap(&mut vi1, &mut vi2);
                        }
                        scaled_edge_shape_lambda(
                            eorder,
                            lami[vi1].sub(lami[vi2]),
                            lami[vi1].add(lami[vi2]),
                            |i, shape| {
                                for k in 0..3 {
                                    mx[k] = mx[k].add(shape.smul(ce.edgecoeffs[first + i][k]));
                                }
                            },
                        );
                    }
                }
                let facenr = self.topo.face_of[&Topo::key(el.vertices())];
                let forder = ce.faceorder[facenr];
                if forder >= 3 {
                    let first = ce.facecoeffsindex[facenr] as usize;
                    let mut fnums = [0usize, 1, 2];
                    if el[fnums[0]] > el[fnums[1]] {
                        fnums.swap(0, 1);
                    }
                    if el[fnums[1]] > el[fnums[2]] {
                        fnums.swap(1, 2);
                    }
                    if el[fnums[0]] > el[fnums[1]] {
                        fnums.swap(0, 1);
                    }
                    // CalcScaledTrigShapeLambda (forder, x, y, t = 1)
                    let (sx, sy, t) = (lami[fnums[1]].sub(lami[fnums[0]]), lami[fnums[2]], T::cst(1.0));
                    let bub = t.add(sx).sub(sy).mul(sy).mul(t.sub(sx).sub(sy));
                    let mut ii = 0;
                    jacpols2()[2].evaluate_scaled_lambda(forder - 3, sx, t.sub(sy), |ix, valx| {
                        jacpols2()[2 * ix + 5].evaluate_scaled_lambda(
                            forder - 3 - ix as i32,
                            sy.smul(2.0).subs(1.0),
                            t,
                            |_iy, valy| {
                                let shape = bub.mul(valx).mul(valy);
                                for k in 0..3 {
                                    mx[k] = mx[k].add(shape.smul(ce.facecoeffs[first + ii][k]));
                                }
                                ii += 1;
                            },
                        );
                    });
                }
            }
            ElementType::Quad => {
                let lami = [x.rsub(1.0).mul(y.rsub(1.0)), x.mul(y.rsub(1.0)), x.mul(y), x.rsub(1.0).mul(y)];
                let mui = [x.rsub(1.0).add(y.rsub(1.0)), x.add(y.rsub(1.0)), x.add(y), x.rsub(1.0).add(y)];
                for j in 0..4 {
                    add_point(&mut mx, self.pt(el[j]), lami[j]);
                }
                if ce.order == 1 {
                    return mx;
                }
                let enrs = edgenrs(self);
                let edges = ElementType::Quad.edges();
                for i in 0..4 {
                    let eorder = ce.edgeorder[enrs[i]];
                    if eorder >= 2 {
                        let first = ce.edgecoeffsindex[enrs[i]] as usize;
                        let (mut vi1, mut vi2) = (edges[i][0] as usize, edges[i][1] as usize);
                        if el[vi1] > el[vi2] {
                            std::mem::swap(&mut vi1, &mut vi2);
                        }
                        let lame = lami[vi1].add(lami[vi2]);
                        edge_shape_lambda(eorder, mui[vi1].sub(mui[vi2]), |i, shape| {
                            let s = lame.mul(shape);
                            for k in 0..3 {
                                mx[k] = mx[k].add(s.smul(ce.edgecoeffs[first + i][k]));
                            }
                        });
                    }
                }
                let facenr = self.topo.face_of[&Topo::key(el.vertices())];
                let forder = ce.faceorder[facenr];
                if forder >= 2 {
                    let first = ce.facecoeffsindex[facenr] as usize;
                    let mut fmin = 0;
                    for j in 1..4 {
                        if el[j] < el[fmin] {
                            fmin = j;
                        }
                    }
                    let mut fnums = [fmin, (fmin + 1) % 4, (fmin + 2) % 4, (fmin + 3) % 4];
                    if el[fnums[3]] < el[fnums[1]] {
                        fnums.swap(1, 3);
                    }
                    let (qx, qy) = (mui[fnums[1]].sub(mui[fnums[0]]), mui[fnums[3]].sub(mui[fnums[0]]));
                    let bub = qx.mul(qx).rsub(1.0).mul(qy.mul(qy).rsub(1.0));
                    let mut ii = 0;
                    jacpol22().evaluate_lambda(forder - 2, qx, |_ix, valx| {
                        jacpol22().evaluate_lambda(forder - 2, qy, |_iy, valy| {
                            let shape = bub.mul(valx).mul(valy);
                            for k in 0..3 {
                                mx[k] = mx[k].add(shape.smul(ce.facecoeffs[first + ii][k]));
                            }
                            ii += 1;
                        });
                    });
                }
            }
            ElementType::Quad8 => {
                let (omx, omy) = (x.rsub(1.0), y.rsub(1.0));
                let mut lami = [
                    omx.mul(omy),
                    x.mul(omy),
                    x.mul(y),
                    omx.mul(y),
                    omx.smul(4.0).mul(x).mul(omy),
                    omx.smul(4.0).mul(x).mul(y),
                    omy.smul(4.0).mul(y).mul(omx),
                    omy.smul(4.0).mul(y).mul(x),
                ];
                lami[0] = lami[0].sub(lami[4].add(lami[6]).smul(0.5));
                lami[1] = lami[1].sub(lami[4].add(lami[7]).smul(0.5));
                lami[2] = lami[2].sub(lami[5].add(lami[7]).smul(0.5));
                lami[3] = lami[3].sub(lami[5].add(lami[6]).smul(0.5));
                for j in 0..8 {
                    add_point(&mut mx, self.pt(el[j]), lami[j]);
                }
            }
            t => panic!("curved surface element of type {t:?} not handled"),
        }
        mx
    }
}

impl CurvedEvaluator<'_> {
    /// The point of volume element `ei` at `xi` and its Jacobian
    /// (`CalcElementTransformation` through `EvaluateMappingAD`).
    ///
    /// # Panics
    ///
    /// For element types other than tets, prisms, pyramids and hexes, and
    /// rational curving of other than tets.
    pub fn element_transformation(&self, ei: usize, xi: [f64; 3]) -> (Point3, [[f64; 3]; 3]) {
        if self.ce.rational && self.ce.order >= 2 {
            return self.rational_element_transformation(ei, xi);
        }
        let m = self.volume_mapping(ei, Ad::<3>::var(xi[0], 0), Ad::<3>::var(xi[1], 1), Ad::<3>::var(xi[2], 2));
        (Point3::new(m[0].v, m[1].v, m[2].v), [m[0].d, m[1].d, m[2].d])
    }

    /// `EvaluateMappingAD (ElementInfo, x, y, z)`.
    fn volume_mapping<T: Scalar>(&self, ei: usize, x: T, y: T, z: T) -> [T; 3] {
        let ce = &self.ce;
        assert!(!(ce.rational && ce.order >= 2), "rational curved elements are not ported");
        let el = &self.mesh.volume_elements()[ei];
        let typ = el.typ();
        let mut mx = [T::cst(0.0); 3];
        let add = |mx: &mut [T; 3], c: Vec3, s: T| {
            for k in 0..3 {
                mx[k] = mx[k].add(s.smul(c[k]));
            }
        };
        let pt = |j: usize| self.pt(el[j]).to_vector();
        let order1 = ce.order == 1;
        let (edgenrs, facenrs) = if order1 {
            (Vec::new(), Vec::new())
        } else {
            let edges = self.topo.element_edges(typ, el.pnums());
            let faces = typ
                .faces()
                .iter()
                .map(|f| {
                    let nv = if f[3] < 0 { 3 } else { 4 };
                    let v: Vec<PointIndex> = f[..nv].iter().map(|&k| el[k as usize]).collect();
                    self.topo.face_of[&Topo::key(&v)]
                })
                .collect();
            (edges, faces)
        };
        let ecoef = |e: usize, i: usize| ce.edgecoeffs[ce.edgecoeffsindex[e] as usize + i];
        let fcoef = |f: usize, i: usize| ce.facecoeffs[ce.facecoeffsindex[f] as usize + i];
        let sorted_edge = |i: usize| {
            let e = typ.edges()[i];
            let (mut a, mut b) = (e[0] as usize, e[1] as usize);
            if el[a] > el[b] {
                std::mem::swap(&mut a, &mut b);
            }
            (a, b)
        };
        let scaled_trig = |mx: &mut [T; 3], forder: i32, f: usize, sx: T, sy: T, t: T, lamf: Option<T>| {
            let bub = t.add(sx).sub(sy).mul(sy).mul(t.sub(sx).sub(sy));
            let mut ii = 0;
            jacpols2()[2].evaluate_scaled_lambda(forder - 3, sx, t.sub(sy), |ix, valx| {
                jacpols2()[2 * ix + 5].evaluate_scaled_lambda(
                    forder - 3 - ix as i32,
                    sy.smul(2.0).subs(1.0),
                    t,
                    |_, valy| {
                        let shape = bub.mul(valx).mul(valy);
                        let c = fcoef(f, ii);
                        for k in 0..3 {
                            mx[k] = match lamf {
                                Some(l) => mx[k].add(l.smul(c[k]).mul(shape)),
                                None => mx[k].add(shape.smul(c[k])),
                            };
                        }
                        ii += 1;
                    },
                );
            });
        };
        match typ {
            ElementType::Tet => {
                let lami = [x, y, z, x.rsub(1.0).sub(y).sub(z)];
                for j in 0..4 {
                    add(&mut mx, pt(j), lami[j]);
                }
                if order1 {
                    return mx;
                }
                for i in 0..6 {
                    let eorder = ce.edgeorder[edgenrs[i]];
                    if eorder >= 2 {
                        let (a, b) = sorted_edge(i);
                        scaled_edge_shape_lambda(eorder, lami[a].sub(lami[b]), lami[a].add(lami[b]), |j, shape| {
                            add(&mut mx, ecoef(edgenrs[i], j), shape)
                        });
                    }
                }
                let faces = typ.faces();
                for i in 0..4 {
                    let forder = ce.faceorder[facenrs[i]];
                    if forder >= 3 {
                        let mut fnums = [faces[i][0] as usize, faces[i][1] as usize, faces[i][2] as usize];
                        if el[fnums[0]] > el[fnums[1]] {
                            fnums.swap(0, 1);
                        }
                        if el[fnums[1]] > el[fnums[2]] {
                            fnums.swap(1, 2);
                        }
                        if el[fnums[0]] > el[fnums[1]] {
                            fnums.swap(0, 1);
                        }
                        let t = lami[fnums[0]].add(lami[fnums[1]]).add(lami[fnums[2]]);
                        scaled_trig(
                            &mut mx,
                            forder,
                            facenrs[i],
                            lami[fnums[1]].sub(lami[fnums[0]]),
                            lami[fnums[2]],
                            t,
                            None,
                        );
                    }
                }
            }
            ElementType::Hex => {
                let (ox, oy, oz) = (x.rsub(1.0), y.rsub(1.0), z.rsub(1.0));
                let lami = [
                    ox.mul(oy).mul(oz),
                    x.mul(oy).mul(oz),
                    x.mul(y).mul(oz),
                    ox.mul(y).mul(oz),
                    ox.mul(oy).mul(z),
                    x.mul(oy).mul(z),
                    x.mul(y).mul(z),
                    ox.mul(y).mul(z),
                ];
                for j in 0..8 {
                    add(&mut mx, pt(j), lami[j]);
                }
                if order1 {
                    return mx;
                }
                let mu = [
                    ox.add(oy).add(oz),
                    x.add(oy).add(oz),
                    x.add(y).add(oz),
                    ox.add(y).add(oz),
                    ox.add(oy).add(z),
                    x.add(oy).add(z),
                    x.add(y).add(z),
                    ox.add(y).add(z),
                ];
                for i in 0..12 {
                    let eorder = ce.edgeorder[edgenrs[i]];
                    if eorder >= 2 {
                        let (a, b) = sorted_edge(i);
                        let lame = lami[a].add(lami[b]);
                        edge_shape_lambda(eorder, mu[a].sub(mu[b]), |j, shape| {
                            add(&mut mx, ecoef(edgenrs[i], j), lame.mul(shape))
                        });
                    }
                }
                let faces = typ.faces();
                for i in 0..6 {
                    let forder = ce.faceorder[facenrs[i]];
                    if forder >= 2 {
                        let fv = |j: usize| faces[i][j] as usize;
                        let mut fmin = 0;
                        for j in 1..4 {
                            if el[fv(j)] < el[fv(fmin)] {
                                fmin = j;
                            }
                        }
                        let (mut fx, mut fy) = ((fmin + 1) % 4, (fmin + 3) % 4);
                        if el[fv(fy)] < el[fv(fx)] {
                            std::mem::swap(&mut fx, &mut fy);
                        }
                        let lamf = lami[fv(0)].add(lami[fv(1)]).add(lami[fv(2)]).add(lami[fv(3)]);
                        let (qx, qy) = (mu[fv(fx)].sub(mu[fv(fmin)]), mu[fv(fy)].sub(mu[fv(fmin)]));
                        let bub = qx.mul(qx).rsub(1.0).mul(qy.mul(qy).rsub(1.0));
                        let mut ii = 0;
                        jacpol22().evaluate_lambda(forder - 2, qx, |_, valx| {
                            jacpol22().evaluate_lambda(forder - 2, qy, |_, valy| {
                                let shape = bub.mul(valx).mul(valy);
                                let c = fcoef(facenrs[i], ii);
                                for k in 0..3 {
                                    mx[k] = mx[k].add(lamf.smul(c[k]).mul(shape));
                                }
                                ii += 1;
                            });
                        });
                    }
                }
            }
            ElementType::Prism => {
                let l3 = x.rsub(1.0).sub(y);
                let lami = [x, y, l3, x, y, l3];
                let oz = z.rsub(1.0);
                let lamiz = [oz, oz, oz, z, z, z];
                let sigma: [T; 6] = std::array::from_fn(|i| lami[i].add(lamiz[i]));
                for j in 0..6 {
                    add(&mut mx, pt(j), lami[j].mul(lamiz[j]));
                }
                if order1 {
                    return mx;
                }
                for i in 0..6 {
                    let eorder = ce.edgeorder[edgenrs[i]];
                    if eorder >= 2 {
                        let (a, b) = sorted_edge(i);
                        scaled_edge_shape_lambda(eorder, lami[a].sub(lami[b]), lami[a].add(lami[b]), |j, shape| {
                            add(&mut mx, ecoef(edgenrs[i], j), lamiz[a].mul(shape))
                        });
                    }
                }
                for i in 6..9 {
                    let eorder = ce.edgeorder[edgenrs[i]];
                    if eorder >= 2 {
                        let (a, b) = sorted_edge(i);
                        let bubxy = lami[a];
                        edge_shape_lambda(eorder, lamiz[a].sub(lamiz[b]), |j, shape| {
                            add(&mut mx, ecoef(edgenrs[i], j), bubxy.mul(shape))
                        });
                    }
                }
                let faces = typ.faces();
                for i in 0..2 {
                    let forder = ce.faceorder[facenrs[i]];
                    if forder < 3 {
                        continue;
                    }
                    let mut fav = [faces[i][0] as usize, faces[i][1] as usize, faces[i][2] as usize];
                    if el[fav[0]] > el[fav[1]] {
                        fav.swap(0, 1);
                    }
                    if el[fav[1]] > el[fav[2]] {
                        fav.swap(1, 2);
                    }
                    if el[fav[0]] > el[fav[1]] {
                        fav.swap(0, 1);
                    }
                    let lamf = lamiz[fav[0]];
                    scaled_trig(
                        &mut mx,
                        forder,
                        facenrs[i],
                        lami[fav[2]].sub(lami[fav[1]]),
                        lami[fav[0]],
                        T::cst(1.0),
                        Some(lamf),
                    );
                }
                for i in 2..5 {
                    let forder = ce.faceorder[facenrs[i]];
                    if forder >= 2 {
                        let fv = |j: usize| faces[i][j] as usize;
                        let mut fmin = 0;
                        for j in 1..4 {
                            if el[fv(j)] < el[fv(fmin)] {
                                fmin = j;
                            }
                        }
                        let (mut fx, mut fy) = ((fmin + 1) % 4, (fmin + 3) % 4);
                        if el[fv(fy)] < el[fv(fx)] {
                            std::mem::swap(&mut fx, &mut fy);
                        }
                        let qx = sigma[fv(fx)].sub(sigma[fv(fmin)]);
                        let qy = sigma[fv(fy)].sub(sigma[fv(fmin)]);
                        let (mut sx, mut sy) = (T::cst(1.0), T::cst(1.0));
                        if fv(fmin) / 3 == fv(fx) / 3 {
                            sx = lami[fv(fmin)].add(lami[fv(fx)]);
                        } else {
                            sy = lami[fv(fmin)].add(lami[fv(fy)]);
                        }
                        let bub = qx.mul(qx).rsub(1.0).mul(qy.mul(qy).rsub(1.0));
                        let mut ii = 0;
                        jacpol22().evaluate_scaled_lambda(forder - 2, qx, sx, |_, valx| {
                            jacpol22().evaluate_scaled_lambda(forder - 2, qy, sy, |_, valy| {
                                let shape = bub.mul(valx).mul(valy);
                                add(&mut mx, fcoef(facenrs[i], ii), shape);
                                ii += 1;
                            });
                        });
                    }
                }
            }
            ElementType::Pyramid => {
                let z = z.clamp_apex();
                let den = z.rsub(1.0);
                let xt = x.div(den);
                let yt = y.div(den);
                let (oxt, oyt) = (xt.rsub(1.0), yt.rsub(1.0));
                let sigma = [oxt.add(oyt), xt.add(oyt), xt.add(yt), oxt.add(yt)];
                let lambda = [oxt.mul(oyt), xt.mul(oyt), xt.mul(yt), oxt.mul(yt)];
                let oz = z.rsub(1.0);
                let lambda3d = [lambda[0].mul(oz), lambda[1].mul(oz), lambda[2].mul(oz), lambda[3].mul(oz), z];
                for j in 0..5 {
                    add(&mut mx, pt(j), lambda3d[j]);
                }
                if order1 {
                    return mx;
                }
                for i in 0..4 {
                    let eorder = ce.edgeorder[edgenrs[i]];
                    if eorder >= 2 {
                        let (a, b) = sorted_edge(i);
                        let fac = lambda[a].add(lambda[b]);
                        scaled_edge_shape_lambda(
                            eorder,
                            sigma[a].sub(sigma[b]).mul(z.rsub(1.0)),
                            z.rsub(1.0),
                            |j, shape| add(&mut mx, ecoef(edgenrs[i], j), fac.mul(shape)),
                        );
                    }
                }
                for i in 4..8 {
                    let eorder = ce.edgeorder[edgenrs[i]];
                    if eorder >= 2 {
                        let (a, b) = sorted_edge(i);
                        scaled_edge_shape_lambda(
                            eorder,
                            lambda3d[a].sub(lambda3d[b]),
                            lambda3d[a].add(lambda3d[b]),
                            |j, shape| add(&mut mx, ecoef(edgenrs[i], j), shape),
                        );
                    }
                }
            }
            t => panic!("curved volume element of type {t:?} not handled"),
        }
        mx
    }
}

impl CurvedEvaluator<'_> {
    /// The coefficients of an element (`GetCoefficients`): its vertices,
    /// then its edges' and faces' coefficients.
    fn rational_coefs(&self, vertices: &[PointIndex], edgenrs: &[usize], facenrs: &[usize]) -> Vec<Vec3> {
        let ce = &self.ce;
        let mut coefs: Vec<Vec3> = vertices.iter().map(|&p| self.pt(p).to_vector()).collect();
        for &e in edgenrs {
            for j in ce.edgecoeffsindex[e]..ce.edgecoeffsindex[e + 1] {
                coefs.push(ce.edgecoeffs[j as usize]);
            }
        }
        for &f in facenrs {
            for j in ce.facecoeffsindex[f]..ce.facecoeffsindex[f + 1] {
                coefs.push(ce.facecoeffs[j as usize]);
            }
        }
        coefs
    }

    /// Rational quadratic shapes on barycentric coordinates `lami` with
    /// derivatives `dlami`: squares, then 2 w_e lam_a lam_b per edge, over
    /// the weight function (`CalcElementShapes`, `CalcElementDShapes`).
    fn rational_shapes<const D: usize>(
        &self,
        lami: &[f64],
        dlami: &[[f64; D]],
        edges: &[[i32; 2]],
        edgenrs: &[usize],
    ) -> (Vec<f64>, Vec<[f64; D]>) {
        let ce = &self.ce;
        let nv = lami.len();
        let n = nv + edges.len();
        let mut shapes = vec![0.0f64; n];
        let mut dshapes = vec![[0.0f64; D]; n];
        let mut w = 1.0f64;
        let mut dw = [0.0f64; D];
        for j in 0..nv {
            shapes[j] = lami[j] * lami[j];
            for k in 0..D {
                dshapes[j][k] = 2.0 * lami[j] * dlami[j][k];
            }
        }
        for (j, e) in edges.iter().enumerate() {
            let (a, b) = (e[0] as usize, e[1] as usize);
            let wi = ce.edgeweight[edgenrs[j]];
            shapes[j + nv] = 2.0 * wi * lami[a] * lami[b];
            for k in 0..D {
                dshapes[j + nv][k] = 2.0 * wi * (lami[a] * dlami[b][k] + lami[b] * dlami[a][k]);
            }
            w += (wi - 1.0) * 2.0 * lami[a] * lami[b];
            for k in 0..D {
                dw[k] += 2.0 * (wi - 1.0) * (lami[a] * dlami[b][k] + lami[b] * dlami[a][k]);
            }
        }
        let iw = 1.0 / w;
        let nshapes: Vec<f64> = shapes.iter().map(|s| s * iw).collect();
        for ds in &mut dshapes {
            for v in ds.iter_mut() {
                *v *= iw;
            }
        }
        for i in 0..n {
            for j in 0..D {
                dshapes[i][j] -= shapes[i] * dw[j] / (w * w);
            }
        }
        (nshapes, dshapes)
    }

    /// `CalcSurfaceTransformation` of a rational curved triangle.
    fn rational_surface_transformation(&self, sei: usize, xi: [f64; 2]) -> (Point3, [[f64; 2]; 3]) {
        let el = &self.mesh.surface_elements()[sei];
        let enrs = self.topo.element_edges(el.typ(), el.pnums());
        let facenr = self.topo.face_of[&Topo::key(el.vertices())];
        let coefs = self.rational_coefs(el.vertices(), &enrs, &[facenr]);
        let lami = [xi[0], xi[1], 1.0 - xi[0] - xi[1]];
        let dlami = [[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]];
        let (shapes, dshapes) = self.rational_shapes(&lami, &dlami, ElementType::Trig.edges(), &enrs);
        let mut x = [0.0f64; 3];
        for i in 0..coefs.len() {
            for j in 0..3 {
                x[j] += shapes[i] * coefs[i][j];
            }
        }
        let mut d = [[0.0f64; 2]; 3];
        for i in 0..coefs.len() {
            for j in 0..3 {
                for k in 0..2 {
                    d[j][k] += dshapes[i][k] * coefs[i][j];
                }
            }
        }
        (Point3::new(x[0], x[1], x[2]), d)
    }

    /// `CalcElementTransformation` of a rational curved tet.
    fn rational_element_transformation(&self, ei: usize, xi: [f64; 3]) -> (Point3, [[f64; 3]; 3]) {
        let el = &self.mesh.volume_elements()[ei];
        let typ = el.typ();
        let enrs = self.topo.element_edges(typ, el.pnums());
        let facenrs: Vec<usize> = typ
            .faces()
            .iter()
            .map(|f| {
                let vs: Vec<PointIndex> = f.iter().filter(|&&v| v >= 0).map(|&v| el[v as usize]).collect();
                self.topo.face_of[&Topo::key(&vs)]
            })
            .collect();
        let coefs = self.rational_coefs(el.vertices(), &enrs, &facenrs);
        let lami = [xi[0], xi[1], xi[2], 1.0 - xi[0] - xi[1] - xi[2]];
        let dlami = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, -1.0, -1.0]];
        let (shapes, dshapes) = self.rational_shapes(&lami, &dlami, ElementType::Tet.edges(), &enrs);
        let mut x = [0.0f64; 3];
        for i in 0..shapes.len() {
            for j in 0..3 {
                x[j] += shapes[i] * coefs[i][j];
            }
        }
        let mut d = [[0.0f64; 3]; 3];
        for i in 0..shapes.len() {
            for j in 0..3 {
                for k in 0..3 {
                    d[j][k] += dshapes[i][k] * coefs[i][j];
                }
            }
        }
        (Point3::new(x[0], x[1], x[2]), d)
    }
}

/// `CalcScaledEdgeShapeDxDt<3>`: the derivatives of `L_i(x / t) t^i` by `x`
/// and `t`.
fn calc_scaled_edge_shape_dxdt(n: i32, x: f64, t: f64, dshape: &mut [[f64; 3]]) {
    let (mut p1, mut p2, mut p3) = (x, -1.0, 0.0);
    let (mut p1dx, mut p1dt) = (1.0, 0.0);
    let (mut p2dx, mut p2dt) = (0.0, 0.0);
    let (mut p3dx, mut p3dt);
    for j in 0..=n - 2 {
        p3 = p2;
        p3dx = p2dx;
        p3dt = p2dt;
        p2 = p1;
        p2dx = p1dx;
        p2dt = p1dt;
        let (a, b, c) = ((2 * j + 1) as f64, (j - 1) as f64, (j + 2) as f64);
        p1 = (a * x * p2 - t * t * b * p3) / c;
        p1dx = (a * (x * p2dx + p2) - t * t * b * p3dx) / c;
        p1dt = (a * x * p2dt - b * (t * t * p3dt + 2.0 * t * p3)) / c;
        dshape[j as usize][0] = p1dx;
        dshape[j as usize][1] = p1dt;
    }
    let _ = p3;
}

/// `CalcScaledTrigShapeLambda`: the face bubbles of order `n`.
fn scaled_trig_shape_lambda<T: Scalar>(n: i32, x: T, y: T, t: T, mut func: impl FnMut(usize, T)) {
    if n < 3 {
        return;
    }
    let mut ii = 0;
    let bub = t.add(x).sub(y).mul(y).mul(t.sub(x).sub(y));
    jacpols2()[2].evaluate_scaled_lambda(n - 3, x, t.sub(y), |ix, valx| {
        jacpols2()[2 * ix + 5].evaluate_scaled_lambda(n - 3 - ix as i32, y.smul(2.0).subs(1.0), t, |_, valy| {
            func(ii, bub.mul(valx).mul(valy));
            ii += 1;
        });
    });
}

/// The face vertices of local tet face `i`, sorted by global number.
fn tet_face_sorted(el: &[PointIndex], i: usize) -> [usize; 3] {
    let f = ElementType::Tet.faces()[i];
    let mut fnums = [f[0] as usize, f[1] as usize, f[2] as usize];
    if el[fnums[0]] > el[fnums[1]] {
        fnums.swap(0, 1);
    }
    if el[fnums[1]] > el[fnums[2]] {
        fnums.swap(1, 2);
    }
    if el[fnums[0]] > el[fnums[1]] {
        fnums.swap(0, 1);
    }
    fnums
}

/// The local tet edge `i` with the smaller global vertex first.
fn tet_edge_sorted(el: &[PointIndex], i: usize) -> (usize, usize) {
    let e = ElementType::Tet.edges()[i];
    let (a, b) = (e[0] as usize, e[1] as usize);
    if el[a] > el[b] {
        (b, a)
    } else {
        (a, b)
    }
}

/// The shape functions of a tet with vertices `el`, topology edges
/// `edgenrs` and faces `facenrs` at `xi`, one per coefficient in the
/// order of [`tet_coefficients`] (`CalcElementShapes (ElementInfo)`).
pub(crate) fn tet_shapes(
    ce: &CurvedElements,
    el: &[PointIndex],
    edgenrs: &[usize],
    facenrs: &[usize],
    xi: [f64; 3],
    shapes: &mut [f64],
) {
    if ce.rational && ce.order >= 2 {
        let mut w = 1.0;
        let lami = [xi[0], xi[1], xi[2], 1.0 - xi[0] - xi[1] - xi[2]];
        for j in 0..4 {
            shapes[j] = lami[j] * lami[j];
        }
        let edges = ElementType::Tet.edges();
        for j in 0..6 {
            let wi = ce.edgeweight[edgenrs[j]];
            let (a, b) = (edges[j][0] as usize, edges[j][1] as usize);
            shapes[j + 4] = 2.0 * wi * lami[a] * lami[b];
            w += (wi - 1.0) * 2.0 * lami[a] * lami[b];
        }
        let iw = 1.0 / w;
        for s in shapes.iter_mut().take(10) {
            *s *= iw;
        }
        return;
    }
    shapes[0] = xi[0];
    shapes[1] = xi[1];
    shapes[2] = xi[2];
    shapes[3] = 1.0 - xi[0] - xi[1] - xi[2];
    if ce.order == 1 {
        return;
    }
    let mut ii = 4;
    for i in 0..6 {
        let eorder = ce.edgeorder[edgenrs[i]];
        if eorder >= 2 {
            let (v1, v2) = tet_edge_sorted(el, i);
            let (x, t) = (shapes[v1] - shapes[v2], shapes[v1] + shapes[v2]);
            calc_scaled_edge_shape(eorder, x, t, &mut shapes[ii..]);
            ii += (eorder - 1) as usize;
        }
    }
    for i in 0..4 {
        let forder = ce.faceorder[facenrs[i]];
        if forder >= 3 {
            let f = tet_face_sorted(el, i);
            let (x, y, t) = (shapes[f[1]] - shapes[f[0]], shapes[f[2]], shapes[f[0]] + shapes[f[1]] + shapes[f[2]]);
            scaled_trig_shape_lambda(forder, x, y, t, |j, v| shapes[ii + j] = v);
            ii += ((forder - 1) * (forder - 2) / 2) as usize;
        }
    }
}

/// The derivatives of [`tet_shapes`] (`CalcElementDShapes (ElementInfo)`).
pub(crate) fn tet_dshapes(
    ce: &CurvedElements,
    el: &[PointIndex],
    edgenrs: &[usize],
    facenrs: &[usize],
    xi: [f64; 3],
    dshapes: &mut [[f64; 3]],
) {
    let lami = [xi[0], xi[1], xi[2], 1.0 - xi[0] - xi[1] - xi[2]];
    if ce.rational && ce.order >= 2 {
        let mut w = 1.0;
        let mut dw = [0.0; 3];
        let dlami = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, -1.0, -1.0]];
        let mut shapes = [0.0; 10];
        for j in 0..4 {
            shapes[j] = lami[j] * lami[j];
            for k in 0..3 {
                dshapes[j][k] = 2.0 * lami[j] * dlami[j][k];
            }
        }
        let edges = ElementType::Tet.edges();
        for j in 0..6 {
            let wi = ce.edgeweight[edgenrs[j]];
            let (a, b) = (edges[j][0] as usize, edges[j][1] as usize);
            shapes[j + 4] = 2.0 * wi * lami[a] * lami[b];
            for k in 0..3 {
                dshapes[j + 4][k] = 2.0 * wi * (lami[a] * dlami[b][k] + lami[b] * dlami[a][k]);
            }
            w += (wi - 1.0) * 2.0 * lami[a] * lami[b];
            for k in 0..3 {
                dw[k] += 2.0 * (wi - 1.0) * (lami[a] * dlami[b][k] + lami[b] * dlami[a][k]);
            }
        }
        let iw = 1.0 / w;
        for d in dshapes.iter_mut().take(10) {
            for v in d.iter_mut() {
                *v *= iw;
            }
        }
        for i in 0..10 {
            for j in 0..3 {
                dshapes[i][j] -= shapes[i] * dw[j] / (w * w);
            }
        }
        return;
    }
    for d in dshapes.iter_mut() {
        *d = [0.0; 3];
    }
    dshapes[0][0] = 1.0;
    dshapes[1][1] = 1.0;
    dshapes[2][2] = 1.0;
    dshapes[3] = [-1.0, -1.0, -1.0];
    if ce.order == 1 {
        return;
    }
    let mut ii = 4;
    for i in 0..6 {
        let eorder = ce.edgeorder[edgenrs[i]];
        if eorder >= 2 {
            let (v1, v2) = tet_edge_sorted(el, i);
            calc_scaled_edge_shape_dxdt(eorder, lami[v1] - lami[v2], lami[v1] + lami[v2], &mut dshapes[ii..]);
            let mut trans = [[0.0; 3]; 2];
            for j in 0..3 {
                trans[0][j] = dshapes[v1][j] - dshapes[v2][j];
                trans[1][j] = dshapes[v1][j] + dshapes[v2][j];
            }
            for j in 0..(eorder - 1) as usize {
                let (ddx, ddt) = (dshapes[ii + j][0], dshapes[ii + j][1]);
                for k in 0..3 {
                    dshapes[ii + j][k] = ddx * trans[0][k] + ddt * trans[1][k];
                }
            }
            ii += (eorder - 1) as usize;
        }
    }
    for i in 0..4 {
        let forder = ce.faceorder[facenrs[i]];
        if forder >= 3 {
            let f = tet_face_sorted(el, i);
            let x = Ad::<3>::var(lami[f[1]] - lami[f[0]], 0);
            let y = Ad::<3>::var(lami[f[2]], 1);
            let t = Ad::<3>::var(lami[f[0]] + lami[f[1]] + lami[f[2]], 2);
            scaled_trig_shape_lambda(forder, x, y, t, |j, v| dshapes[ii + j] = v.d);
            let mut trans = [[0.0; 3]; 3];
            for j in 0..3 {
                trans[0][j] = dshapes[f[1]][j] - dshapes[f[0]][j];
                trans[1][j] = dshapes[f[2]][j];
                trans[2][j] = dshapes[f[0]][j] + dshapes[f[1]][j] + dshapes[f[2]][j];
            }
            let nfd = ((forder - 1) * (forder - 2) / 2) as usize;
            for j in 0..nfd {
                let [ddx, ddy, ddt] = dshapes[ii + j];
                for k in 0..3 {
                    dshapes[ii + j][k] = ddx * trans[0][k] + ddy * trans[1][k] + ddt * trans[2][k];
                }
            }
            ii += nfd;
        }
    }
}

/// The number of coefficients of a volume element with topology edges
/// `edgenrs` and faces `facenrs` (`SetupElementInfo`'s `ndof`).
pub(crate) fn element_ndof(ce: &CurvedElements, nv: usize, edgenrs: &[usize], facenrs: &[usize]) -> usize {
    let mut ndof = nv;
    if ce.order > 1 {
        for &e in edgenrs {
            ndof += (ce.edgecoeffsindex[e + 1] - ce.edgecoeffsindex[e]) as usize;
        }
        for &f in facenrs {
            ndof += (ce.facecoeffsindex[f + 1] - ce.facecoeffsindex[f]) as usize;
        }
    }
    ndof
}

/// The coefficients of a volume element: its vertices, then the edge and
/// face coefficients (`GetCoefficients (ElementInfo)`).
pub(crate) fn tet_coefficients(
    mesh: &Mesh,
    ce: &CurvedElements,
    el: &[PointIndex],
    edgenrs: &[usize],
    facenrs: &[usize],
    coefs: &mut Vec<Vec3>,
) {
    coefs.clear();
    for &p in el {
        coefs.push(mesh.points()[pidx(p)].point().to_vector());
    }
    if ce.order == 1 {
        return;
    }
    for &e in edgenrs {
        coefs.extend_from_slice(&ce.edgecoeffs[ce.edgecoeffsindex[e] as usize..ce.edgecoeffsindex[e + 1] as usize]);
    }
    for &f in facenrs {
        coefs.extend_from_slice(&ce.facecoeffs[ce.facecoeffsindex[f] as usize..ce.facecoeffsindex[f + 1] as usize]);
    }
}

/// Raises the order of the edges `edges` and faces `faces` to the order of
/// the curving, with zero new coefficients (`RaiseOrder`).
pub(crate) fn raise_order(ce: &mut CurvedElements, topo: &Topo, edges: &[usize], faces: &[usize]) {
    if ce.order <= 1 {
        return;
    }
    let order = ce.order;
    {
        let mut neworder = ce.edgeorder.clone();
        for &e in edges {
            neworder[e] = neworder[e].max(order);
        }
        let mut newindex = vec![0; ce.edgeorder.len() + 1];
        let mut nd = 0;
        for e in 0..ce.edgeorder.len() {
            newindex[e] = nd;
            nd += (neworder[e] - 1).max(0);
        }
        *newindex.last_mut().expect("index") = nd;
        let mut newcoeffs = vec![Vec3::new(0.0, 0.0, 0.0); nd as usize];
        for e in 0..ce.edgeorder.len() {
            for j in 0..ce.edgecoeffsindex[e + 1] - ce.edgecoeffsindex[e] {
                newcoeffs[(newindex[e] + j) as usize] = ce.edgecoeffs[(ce.edgecoeffsindex[e] + j) as usize];
            }
        }
        ce.edgeorder = neworder;
        ce.edgecoeffsindex = newindex;
        ce.edgecoeffs = newcoeffs;
    }
    {
        let mut neworder = ce.faceorder.clone();
        for &f in faces {
            neworder[f] = neworder[f].max(order);
        }
        let mut newindex = vec![0; ce.faceorder.len() + 1];
        let mut nd = 0;
        for f in 0..ce.faceorder.len() {
            newindex[f] = nd;
            nd += if topo.face_is_trig(f) {
                ((neworder[f] - 1) * (neworder[f] - 2) / 2).max(0)
            } else {
                ((neworder[f] - 1) * (neworder[f] - 1)).max(0)
            };
        }
        *newindex.last_mut().expect("index") = nd;
        let mut newcoeffs = vec![Vec3::new(0.0, 0.0, 0.0); nd as usize];
        for f in 0..ce.faceorder.len() {
            for j in 0..ce.facecoeffsindex[f + 1] - ce.facecoeffsindex[f] {
                newcoeffs[(newindex[f] + j) as usize] = ce.facecoeffs[(ce.facecoeffsindex[f] + j) as usize];
            }
        }
        ce.faceorder = neworder;
        ce.facecoeffsindex = newindex;
        ce.facecoeffs = newcoeffs;
    }
    ce.ishighorder = true;
}

macro_rules! autodiffdiff {
    ($name:ident, $n:expr, $nn:expr, $doc:expr) => {
        #[doc = $doc]
        #[derive(Clone, Copy, Debug, PartialEq)]
        pub struct $name {
            /// The value.
            pub v: f64,
            /// The first derivatives.
            pub d: [f64; $n],
            /// The second derivatives, row by row.
            pub dd: [f64; $nn],
        }

        impl $name {
            /// The variable `diffindex` with value `v`.
            pub fn var(v: f64, diffindex: usize) -> Self {
                let mut r = Self::cst(v);
                r.d[diffindex] = 1.0;
                r
            }
        }

        impl Scalar for $name {
            fn cst(v: f64) -> Self {
                Self { v, d: [0.0; $n], dd: [0.0; $nn] }
            }
            fn add(self, o: Self) -> Self {
                Self {
                    v: self.v + o.v,
                    d: std::array::from_fn(|i| self.d[i] + o.d[i]),
                    dd: std::array::from_fn(|i| self.dd[i] + o.dd[i]),
                }
            }
            fn sub(self, o: Self) -> Self {
                Self {
                    v: self.v - o.v,
                    d: std::array::from_fn(|i| self.d[i] - o.d[i]),
                    dd: std::array::from_fn(|i| self.dd[i] - o.dd[i]),
                }
            }
            fn mul(self, o: Self) -> Self {
                let (hx, hy) = (self.v, o.v);
                let mut r = Self::cst(hx * hy);
                for i in 0..$n {
                    r.d[i] = hx * o.d[i] + hy * self.d[i];
                }
                for i in 0..$n {
                    for j in 0..$n {
                        r.dd[i * $n + j] =
                            hx * o.dd[i * $n + j] + hy * self.dd[i * $n + j] + self.d[i] * o.d[j] + self.d[j] * o.d[i];
                    }
                }
                r
            }
            fn smul(self, s: f64) -> Self {
                Self { v: s * self.v, d: self.d.map(|x| s * x), dd: self.dd.map(|x| s * x) }
            }
            fn sdiv(self, s: f64) -> Self {
                self.smul(1.0 / s)
            }
            fn rsub(self, s: f64) -> Self {
                Self { v: s - self.v, d: self.d.map(|x| -x), dd: self.dd.map(|x| -x) }
            }
            fn subs(self, s: f64) -> Self {
                Self { v: self.v - s, ..self }
            }
            /// `x * Inv (y)`
            fn div(self, o: Self) -> Self {
                let x = o.v;
                let mut inv = Self::cst(1.0 / x);
                for i in 0..$n {
                    inv.d[i] = -o.d[i] / (x * x);
                }
                let fac1 = 2.0 / (x * x * x);
                let fac2 = 1.0 / (x * x);
                for i in 0..$n {
                    for j in 0..$n {
                        inv.dd[i * $n + j] = fac1 * o.d[i] * o.d[j] - fac2 * o.dd[i * $n + j];
                    }
                }
                self.mul(inv)
            }
            fn clamp_apex(mut self) -> Self {
                self.v = self.v.clamp_apex();
                self
            }
        }
    };
}

autodiffdiff!(AdDiff2, 2, 4, "ngcore's `AutoDiffDiff<2>`: value, 2 first and 4 second derivatives.");
autodiffdiff!(AdDiff3, 3, 9, "ngcore's `AutoDiffDiff<3>`: value, 3 first and 9 second derivatives.");

impl CurvedEvaluator<'_> {
    /// The second derivatives of the map of volume element `ei` at `xi`,
    /// `[component][3 * j + k]` (`CalcMultiPointElementHesse`); `None` where
    /// upstream's `EvaluateMappingAD` fails (rational curving, element types
    /// it does not know).
    pub fn element_hesse(&self, ei: usize, xi: [f64; 3]) -> Option<[[f64; 9]; 3]> {
        if self.ce.rational && self.ce.order >= 2 {
            return None;
        }
        let typ = self.mesh.volume_elements()[ei].typ();
        if !matches!(typ, ElementType::Tet | ElementType::Hex | ElementType::Prism | ElementType::Pyramid) {
            return None;
        }
        let m = self.volume_mapping(ei, AdDiff3::var(xi[0], 0), AdDiff3::var(xi[1], 1), AdDiff3::var(xi[2], 2));
        Some([m[0].dd, m[1].dd, m[2].dd])
    }

    /// The second derivatives of the map of surface element `sei` at `xi`,
    /// `[component][2 * j + k]` (`CalcMultiPointSurfaceHesse`); `None` where
    /// upstream's `EvaluateMappingAD` fails.
    pub fn surface_hesse(&self, sei: usize, xi: [f64; 2]) -> Option<[[f64; 4]; 3]> {
        if self.ce.rational && self.ce.order >= 2 {
            return None;
        }
        let typ = self.mesh.surface_elements()[sei].typ();
        if !matches!(typ, ElementType::Trig | ElementType::Trig6 | ElementType::Quad | ElementType::Quad8) {
            return None;
        }
        let m = self.mapping(sei, AdDiff2::var(xi[0], 0), AdDiff2::var(xi[1], 1));
        Some([m[0].dd, m[1].dd, m[2].dd])
    }
}

/// `CalcEdgeShapeDx`: integrated Legendre polynomials from order 2 to `n`
/// and their derivatives.
fn calc_edge_shape_dx(n: i32, x: f64, shape: &mut [f64], dshape: &mut [f64]) {
    let (mut p1, mut p2) = (x, -1.0);
    let (mut p1dx, mut p2dx) = (1.0, 0.0);
    for j in 2..=n {
        let p3 = p2;
        p2 = p1;
        let p3dx = p2dx;
        p2dx = p1dx;
        let (a, b, c) = (f64::from(2 * j - 3), f64::from(j - 3), f64::from(j));
        p1 = (a * x * p2 - b * p3) / c;
        p1dx = (a * (x * p2dx + p2) - b * p3dx) / c;
        shape[(j - 2) as usize] = p1;
        dshape[(j - 2) as usize] = p1dx;
    }
}

/// `CalcTrigShape` for any scalar: the face bubbles of a triangle.
fn trig_shape_generic<T: Scalar>(n: i32, x: T, y: T, mut func: impl FnMut(usize, T)) {
    if n < 3 {
        return;
    }
    let m = (n - 3) as usize;
    let mut hx = vec![T::cst(0.0); m + 1];
    jacpols2()[2].evaluate_scaled_lambda(n - 3, x, y.rsub(1.0), |i, v| hx[i] = v);
    let mut hy = vec![vec![T::cst(0.0); m + 1]; m + 1];
    for ix in 0..=m {
        jacpols2()[2 * ix + 5].evaluate_lambda(n - 3, y.smul(2.0).subs(1.0), |i, v| hy[ix][i] = v);
    }
    let bub = x.add(T::cst(1.0)).sub(y).mul(y).mul(x.rsub(1.0).sub(y));
    for h in hx.iter_mut() {
        *h = h.mul(bub);
    }
    let mut ii = 0;
    for ix in 0..=m {
        for iy in 0..=m - ix {
            func(ii, hx[ix].mul(hy[ix][iy]));
            ii += 1;
        }
    }
}

/// The derivatives of the shape functions of a volume element (tets,
/// prisms, pyramids, hexes) with vertices `el`, topology edges `edgenrs`
/// and faces `facenrs` at `xi`, one per coefficient
/// (`CalcElementDShapes (ElementInfo)`).
///
/// # Panics
///
/// For other element types.
pub(crate) fn element_dshapes(
    ce: &CurvedElements,
    typ: ElementType,
    el: &[PointIndex],
    edgenrs: &[usize],
    facenrs: &[usize],
    xi: [f64; 3],
    dshapes: &mut [[f64; 3]],
) {
    match typ {
        ElementType::Tet => tet_dshapes(ce, el, edgenrs, facenrs, xi, dshapes),
        ElementType::Prism => prism_dshapes(ce, el, edgenrs, facenrs, xi, dshapes),
        ElementType::Pyramid => pyramid_dshapes(ce, el, edgenrs, xi, dshapes),
        ElementType::Hex => hex_dshapes(ce, el, edgenrs, facenrs, xi, dshapes),
        t => panic!("CurvedElements::CalcDShape 3d, element type {t:?} not handled"),
    }
}

fn prism_dshapes(
    ce: &CurvedElements,
    el: &[PointIndex],
    edgenrs: &[usize],
    facenrs: &[usize],
    xi: [f64; 3],
    dshapes: &mut [[f64; 3]],
) {
    for d in dshapes.iter_mut() {
        *d = [0.0; 3];
    }
    let lami = [xi[0], xi[1], 1.0 - xi[0] - xi[1], xi[0], xi[1], 1.0 - xi[0] - xi[1]];
    let lamiz = [1.0 - xi[2], 1.0 - xi[2], 1.0 - xi[2], xi[2], xi[2], xi[2]];
    let dlamiz = [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
    let dlami = [[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]];
    for i in 0..6 {
        let f = if i < 3 { 1.0 - xi[2] } else { xi[2] };
        dshapes[i][0] = dlami[i % 3][0] * f;
        dshapes[i][1] = dlami[i % 3][1] * f;
        dshapes[i][2] = lami[i % 3] * if i < 3 { -1.0 } else { 1.0 };
    }
    let mut ii = 6;
    if ce.order == 1 {
        return;
    }
    let edges = ElementType::Prism.edges();
    // horizontal edges
    for i in 0..6 {
        let eorder = ce.edgeorder[edgenrs[i]];
        if eorder < 2 {
            continue;
        }
        let (mut vi1, mut vi2) = (edges[i][0] as usize, edges[i][1] as usize);
        if el[vi1] > el[vi2] {
            std::mem::swap(&mut vi1, &mut vi2);
        }
        vi1 %= 3;
        vi2 %= 3;
        let ne = (eorder - 1) as usize;
        let mut shapei = vec![0.0; ne + 2];
        calc_scaled_edge_shape_dxdt(eorder, lami[vi1] - lami[vi2], lami[vi1] + lami[vi2], &mut dshapes[ii..]);
        calc_scaled_edge_shape(eorder, lami[vi1] - lami[vi2], lami[vi1] + lami[vi2], &mut shapei);
        let mut trans = [[0.0; 2]; 2];
        for j in 0..2 {
            trans[0][j] = dlami[vi1][j] - dlami[vi2][j];
            trans[1][j] = dlami[vi1][j] + dlami[vi2][j];
        }
        for j in 0..ne {
            let (ddx, ddt) = (dshapes[ii + j][0], dshapes[ii + j][1]);
            dshapes[ii + j][0] = ddx * trans[0][0] + ddt * trans[1][0];
            dshapes[ii + j][1] = ddx * trans[0][1] + ddt * trans[1][1];
        }
        let facz = if i < 3 { 1.0 - xi[2] } else { xi[2] };
        let dfacz = if i < 3 { -1.0 } else { 1.0 };
        for j in 0..ne {
            dshapes[ii + j][0] *= facz;
            dshapes[ii + j][1] *= facz;
            dshapes[ii + j][2] = shapei[j] * dfacz;
        }
        ii += ne;
    }
    // vertical edges
    let mut hshapes = vec![0.0; ce.order as usize + 1];
    let mut hdshapes = vec![0.0; ce.order as usize + 1];
    for i in 6..9 {
        let eorder = ce.edgeorder[edgenrs[i]];
        if eorder < 2 {
            continue;
        }
        let (mut vi1, mut vi2) = (edges[i][0] as usize, edges[i][1] as usize);
        if el[vi1] > el[vi2] {
            std::mem::swap(&mut vi1, &mut vi2);
        }
        let bubxy = lami[vi1 % 3];
        let (dbx, dby) = (dlami[vi1 % 3][0], dlami[vi1 % 3][1]);
        if hshapes.len() < eorder as usize {
            hshapes.resize(eorder as usize, 0.0);
            hdshapes.resize(eorder as usize, 0.0);
        }
        calc_edge_shape_dx(eorder, lamiz[vi1] - lamiz[vi2], &mut hshapes, &mut hdshapes);
        for j in 0..(eorder - 1) as usize {
            dshapes[ii + j][0] = dbx * hshapes[j];
            dshapes[ii + j][1] = dby * hshapes[j];
            dshapes[ii + j][2] = bubxy * hdshapes[j];
        }
        ii += (eorder - 1) as usize;
    }
    let faces = ElementType::Prism.faces();
    // triangular faces
    for i in 0..2 {
        let forder = ce.faceorder[facenrs[i]];
        if forder < 3 {
            continue;
        }
        let ndf = ((forder + 1) * (forder + 2) / 2 - 3 - 3 * (forder - 1)) as usize;
        let mut fav = [faces[i][0] as usize, faces[i][1] as usize, faces[i][2] as usize];
        if el[fav[0]] > el[fav[1]] {
            fav.swap(0, 1);
        }
        if el[fav[1]] > el[fav[2]] {
            fav.swap(1, 2);
        }
        if el[fav[0]] > el[fav[1]] {
            fav.swap(0, 1);
        }
        let x = lami[fav[2]] - lami[fav[1]];
        let y = lami[fav[0]];
        let mut dshapei = vec![[0.0; 2]; ndf];
        trig_shape_generic(forder, Ad::<2>::var(x, 0), Ad::<2>::var(y, 1), |j, v| dshapei[j] = v.d);
        let mut shapei = vec![0.0; ndf];
        trig_shape_generic(forder, x, y, |j, v| shapei[j] = v);
        let mut trans = [[0.0; 2]; 2];
        for j in 0..2 {
            trans[0][j] = dlami[fav[2]][j] - dlami[fav[1]][j];
            trans[1][j] = dlami[fav[0]][j];
        }
        for j in 0..ndf {
            let (ddx, ddt) = (dshapei[j][0], dshapei[j][1]);
            dshapes[ii + j][0] = ddx * trans[0][0] + ddt * trans[1][0];
            dshapes[ii + j][1] = ddx * trans[0][1] + ddt * trans[1][1];
        }
        for j in 0..ndf {
            dshapes[ii + j][0] *= lamiz[fav[1]];
            dshapes[ii + j][1] *= lamiz[fav[1]];
            dshapes[ii + j][2] = shapei[j] * dlamiz[fav[1]];
        }
        ii += ndf;
    }
    // quadrilateral faces
    let (ax, ay, az) = (Ad::<3>::var(xi[0], 0), Ad::<3>::var(xi[1], 1), Ad::<3>::var(xi[2], 2));
    let l3 = ax.rsub(1.0).sub(ay);
    let alami = [ax, ay, l3, ax, ay, l3];
    let oz = az.rsub(1.0);
    let alamiz = [oz, oz, oz, az, az, az];
    let sigma = |v: usize| alami[v].add(alamiz[v]);
    for i in 2..5 {
        let forder = ce.faceorder[facenrs[i]];
        if forder < 2 {
            continue;
        }
        let fv = |j: usize| faces[i][j] as usize;
        let mut fmin = 0;
        for j in 1..4 {
            if el[fv(j)] < el[fv(fmin)] {
                fmin = j;
            }
        }
        let (mut fx, mut fy) = ((fmin + 1) % 4, (fmin + 3) % 4);
        if el[fv(fy)] < el[fv(fx)] {
            std::mem::swap(&mut fx, &mut fy);
        }
        let (mut sx, mut sy) = (Ad::<3>::cst(1.0), Ad::<3>::cst(1.0));
        if fv(fmin) / 3 == fv(fx) / 3 {
            sx = alami[fv(fmin)].add(alami[fv(fx)]);
        } else {
            sy = alami[fv(fmin)].add(alami[fv(fy)]);
        }
        let (qx, qy) = (sigma(fv(fx)).sub(sigma(fv(fmin))), sigma(fv(fy)).sub(sigma(fv(fmin))));
        let bub = qx.mul(qx).rsub(1.0).mul(qy.mul(qy).rsub(1.0));
        let mut j = 0;
        jacpol22().evaluate_scaled_lambda(forder - 2, qx, sx, |_, valx| {
            jacpol22().evaluate_scaled_lambda(forder - 2, qy, sy, |_, valy| {
                dshapes[ii + j] = bub.mul(valx).mul(valy).d;
                j += 1;
            });
        });
        ii += (ce.facecoeffsindex[facenrs[i] + 1] - ce.facecoeffsindex[facenrs[i]]) as usize;
    }
}

fn pyramid_dshapes(ce: &CurvedElements, el: &[PointIndex], edgenrs: &[usize], xi: [f64; 3], dshapes: &mut [[f64; 3]]) {
    for d in dshapes.iter_mut() {
        *d = [0.0; 3];
    }
    let (x, y) = (xi[0], xi[1]);
    let z = xi[2].clamp_apex();
    let den = 1.0 - z;
    let z1 = 1.0 - z;
    dshapes[0] = [-(z1 - y) / den, -(z1 - x) / den, ((x + y + 2.0 * z - 2.0) * z1 + (z1 - y) * (z1 - x)) / (den * den)];
    dshapes[1] = [(z1 - y) / den, -x / den, (-x * z1 + x * (z1 - y)) / (den * den)];
    dshapes[2] = [y / den, x / den, x * y / (den * den)];
    dshapes[3] = [-y / den, (z1 - x) / den, (-y * z1 + y * (z1 - x)) / (den * den)];
    dshapes[4] = [0.0, 0.0, 1.0];
    if ce.order == 1 {
        return;
    }
    let mut ii = 5;
    let edges = ElementType::Pyramid.edges();
    let shapes =
        [(1.0 - z - x) * (1.0 - z - y) / den, x * (1.0 - z - y) / den, x * y / den, (1.0 - z - x) * y / den, z];
    let sigma = [(1.0 - z - x) + (1.0 - z - y), x + (1.0 - z - y), x + y, (1.0 - z - x) + y];
    let dsigma = [[-1.0, -1.0, -2.0], [1.0, -1.0, -1.0], [1.0, 1.0, 0.0], [-1.0, 1.0, -1.0]];
    let dz = [0.0, 0.0, 1.0];
    for i in 0..4 {
        let eorder = ce.edgeorder[edgenrs[i]];
        if eorder < 2 {
            continue;
        }
        let (mut vi1, mut vi2) = (edges[i][0] as usize, edges[i][1] as usize);
        if el[vi1] > el[vi2] {
            std::mem::swap(&mut vi1, &mut vi2);
        }
        let ne = (eorder - 1) as usize;
        let mut shapei = vec![0.0; ne + 2];
        calc_scaled_edge_shape_dxdt(eorder, sigma[vi1] - sigma[vi2], 1.0 - z, &mut dshapes[ii..]);
        calc_scaled_edge_shape(eorder, sigma[vi1] - sigma[vi2], 1.0 - z, &mut shapei);
        let fac = (shapes[vi1] + shapes[vi2]) / den;
        let mut dfac = [0.0; 3];
        for k in 0..3 {
            dfac[k] = ((dshapes[vi1][k] + dshapes[vi2][k]) * (1.0 - z)
                - (shapes[vi1] + shapes[vi2]) * (-dshapes[4][k]))
                / ((1.0 - z) * (1.0 - z));
        }
        for j in 0..ne {
            let (ddx, ddt) = (dshapes[ii + j][0], dshapes[ii + j][1]);
            for k in 0..3 {
                dshapes[ii + j][k] =
                    fac * (ddx * (dsigma[vi1][k] - dsigma[vi2][k]) - ddt * dz[k]) + dfac[k] * shapei[j];
            }
        }
        ii += ne;
    }
}

fn hex_dshapes(
    ce: &CurvedElements,
    el: &[PointIndex],
    edgenrs: &[usize],
    facenrs: &[usize],
    xi: [f64; 3],
    dshapes: &mut [[f64; 3]],
) {
    for d in dshapes.iter_mut() {
        *d = [0.0; 3];
    }
    let (x, y, z) = (xi[0], xi[1], xi[2]);
    // x * (-1) is -x exactly
    dshapes[0] = [-(1.0 - y) * (1.0 - z), -(1.0 - x) * (1.0 - z), -((1.0 - x) * (1.0 - y))];
    dshapes[1] = [(1.0 - y) * (1.0 - z), -x * (1.0 - z), -x * (1.0 - y)];
    dshapes[2] = [y * (1.0 - z), x * (1.0 - z), -x * y];
    dshapes[3] = [-y * (1.0 - z), (1.0 - x) * (1.0 - z), -(1.0 - x) * y];
    dshapes[4] = [-(1.0 - y) * z, -(1.0 - x) * z, (1.0 - x) * (1.0 - y)];
    dshapes[5] = [(1.0 - y) * z, -x * z, x * (1.0 - y)];
    dshapes[6] = [y * z, x * z, x * y];
    dshapes[7] = [-y * z, (1.0 - x) * z, (1.0 - x) * y];
    if ce.order == 1 {
        return;
    }
    let shapes = [
        (1.0 - x) * (1.0 - y) * (1.0 - z),
        x * (1.0 - y) * (1.0 - z),
        x * y * (1.0 - z),
        (1.0 - x) * y * (1.0 - z),
        (1.0 - x) * (1.0 - y) * z,
        x * (1.0 - y) * z,
        x * y * z,
        (1.0 - x) * y * z,
    ];
    let mu = [
        (1.0 - x) + (1.0 - y) + (1.0 - z),
        x + (1.0 - y) + (1.0 - z),
        x + y + (1.0 - z),
        (1.0 - x) + y + (1.0 - z),
        (1.0 - x) + (1.0 - y) + z,
        x + (1.0 - y) + z,
        x + y + z,
        (1.0 - x) + y + z,
    ];
    let dmu = [
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];
    let mut hshapes = vec![0.0; ce.order as usize + 1];
    let mut hdshapes = vec![0.0; ce.order as usize + 1];
    let mut ii = 8;
    let edges = ElementType::Hex.edges();
    for i in 0..12 {
        let eorder = ce.edgeorder[edgenrs[i]];
        if eorder < 2 {
            continue;
        }
        let (mut vi1, mut vi2) = (edges[i][0] as usize, edges[i][1] as usize);
        if el[vi1] > el[vi2] {
            std::mem::swap(&mut vi1, &mut vi2);
        }
        if hshapes.len() < eorder as usize {
            hshapes.resize(eorder as usize, 0.0);
            hdshapes.resize(eorder as usize, 0.0);
        }
        calc_edge_shape_dx(eorder, mu[vi1] - mu[vi2], &mut hshapes, &mut hdshapes);
        let lame = shapes[vi1] + shapes[vi2];
        let dlame: [f64; 3] = std::array::from_fn(|k| dshapes[vi1][k] + dshapes[vi2][k]);
        for j in 0..(eorder - 1) as usize {
            for k in 0..3 {
                dshapes[ii + j][k] = lame * hdshapes[j] * (dmu[vi1][k] - dmu[vi2][k]) + dlame[k] * hshapes[j];
            }
        }
        ii += (eorder - 1) as usize;
    }
    let (ax, ay, az) = (Ad::<3>::var(x, 0), Ad::<3>::var(y, 1), Ad::<3>::var(z, 2));
    let (ox, oy, oz) = (ax.rsub(1.0), ay.rsub(1.0), az.rsub(1.0));
    let alami = [
        ox.mul(oy).mul(oz),
        ax.mul(oy).mul(oz),
        ax.mul(ay).mul(oz),
        ox.mul(ay).mul(oz),
        ox.mul(oy).mul(az),
        ax.mul(oy).mul(az),
        ax.mul(ay).mul(az),
        ox.mul(ay).mul(az),
    ];
    let amu = [
        ox.add(oy).add(oz),
        ax.add(oy).add(oz),
        ax.add(ay).add(oz),
        ox.add(ay).add(oz),
        ox.add(oy).add(az),
        ax.add(oy).add(az),
        ax.add(ay).add(az),
        ox.add(ay).add(az),
    ];
    let faces = ElementType::Hex.faces();
    for i in 0..6 {
        let forder = ce.faceorder[facenrs[i]];
        if forder < 2 {
            continue;
        }
        let fv = |j: usize| faces[i][j] as usize;
        let mut fmin = 0;
        for j in 1..4 {
            if el[fv(j)] < el[fv(fmin)] {
                fmin = j;
            }
        }
        let (mut fx, mut fy) = ((fmin + 1) % 4, (fmin + 3) % 4);
        if el[fv(fy)] < el[fv(fx)] {
            std::mem::swap(&mut fx, &mut fy);
        }
        let lamf = alami[fv(0)].add(alami[fv(1)]).add(alami[fv(2)]).add(alami[fv(3)]);
        let (qx, qy) = (amu[fv(fx)].sub(amu[fv(fmin)]), amu[fv(fy)].sub(amu[fv(fmin)]));
        let bub = qx.mul(qx).rsub(1.0).mul(qy.mul(qy).rsub(1.0));
        let mut j = 0;
        jacpol22().evaluate_lambda(forder - 2, qx, |_, valx| {
            jacpol22().evaluate_lambda(forder - 2, qy, |_, valy| {
                dshapes[ii + j] = lamf.mul(bub.mul(valx).mul(valy)).d;
                j += 1;
            });
        });
        ii += (ce.facecoeffsindex[facenrs[i] + 1] - ce.facecoeffsindex[facenrs[i]]) as usize;
    }
}
