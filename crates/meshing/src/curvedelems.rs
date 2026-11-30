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
use crate::geometry::SurfaceGeometry;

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
struct Topo {
    edges: Vec<[PointIndex; 2]>,
    faces: Vec<[PointIndex; 4]>,
    edge_of: HashMap<[PointIndex; 2], usize>,
    face_of: HashMap<Vec<PointIndex>, usize>,
    vert2element: Vec<Vec<usize>>,
    vert2surfel: Vec<Vec<usize>>,
}

impl Topo {
    fn new(mesh: &Mesh) -> Self {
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

    fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
        if b < a {
            [b, a]
        } else {
            [a, b]
        }
    }

    fn key(v: &[PointIndex]) -> Vec<PointIndex> {
        let mut k = v.to_vec();
        k.sort();
        k
    }

    fn edge(&self, a: PointIndex, b: PointIndex) -> usize {
        self.edge_of[&Self::sorted2(a, b)]
    }

    fn face_vertices(&self, f: usize) -> Vec<PointIndex> {
        let fv = self.faces[f];
        fv[..if fv[3].is_valid() { 4 } else { 3 }].to_vec()
    }

    fn face_is_trig(&self, f: usize) -> bool {
        !self.faces[f][3].is_valid()
    }

    /// `GetEdges` of a surface or volume element: the topology edges in the
    /// element type's local edge order.
    fn element_edges(&self, typ: ElementType, pnums: &[PointIndex]) -> Vec<usize> {
        typ.edges().iter().map(|e| self.edge(pnums[e[0] as usize], pnums[e[1] as usize])).collect()
    }

    fn surface_face(&self, mesh: &Mesh, sei: usize) -> usize {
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
    /// Curves the mesh's elements to order `aorder` on this geometry
    /// (`BuildCurvedElements(&refinement, aorder, arational)`); the result
    /// is `mesh.curved`.
    pub fn build_curved_elements(&self, mesh: &mut Mesh, aorder: i32, arational: bool) {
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
        let bl_valid =
            |pi: PointIndex| offset_map.as_ref().is_some_and(|m| pidx(pi) < m.len() && m[pidx(pi)].is_valid());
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
                    // rational second-order edges are not ported
                    continue;
                }
                let between = |x: f64| {
                    if swap {
                        (p1 + x * (p2 - p1), self.point_between(&p1, &p2, x, surfnr[e], &gi0[e], &gi1[e]).0)
                    } else {
                        (p2 + x * (p1 - p2), self.point_between(&p2, &p1, x, surfnr[e], &gi1[e], &gi0[e]).0)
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
        let mut swap_edge = vec![false; nedges];
        for seg in mesh.segments() {
            let e = top.edge(seg[0], seg[1]);
            use_edge[e] = true;
            edge_gi0[e] = *seg.epgeominfo(0);
            edge_gi1[e] = *seg.epgeominfo(1);
            edge_geoedgenr[e] = mesh.edge_descriptor(seg.index()).expect("edge descriptor").edgenr();
            swap_edge[e] = seg[0] > seg[1];
        }
        for e in 0..nedges {
            if !use_edge[e] || rational {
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
            let pbe = |a: &Point3, b: &Point3, x: f64, g1: &EdgePointGeomInfo, g2: &EdgePointGeomInfo| {
                if edgenr > 0 && ((edgenr - 1) as usize) < self.edges.len() {
                    self.edges[(edgenr - 1) as usize].point_between_edge(a, b, x, g1, g2).0
                } else {
                    *a + x * (*b - *a)
                }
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
                let ndof = if is_trig {
                    ((order1 - 1) * (order1 - 2) / 2).max(0)
                } else {
                    ((order1 - 1) * (order1 - 1)).max(0)
                } as usize;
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
                let gface = if surfnr[f] > 0 && (surfnr[f] as usize) <= self.faces.len() {
                    Some(self.faces[surfnr[f] as usize - 1].as_ref())
                } else {
                    None
                };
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
                                if let Some(gf) = gface {
                                    for k in 1..nv {
                                        let (a, b) = gc.split_at_mut(k);
                                        gf.align_geom_info(&mut a[k - 1], &mut b[0]);
                                    }
                                }
                                if is_trig {
                                    gi.u =
                                        lami[fnums[0]] * gc[0].u + lami[fnums[1]] * gc[1].u + lami[fnums[2]] * gc[2].u;
                                    gi.v =
                                        lami[fnums[0]] * gc[0].v + lami[fnums[1]] * gc[1].v + lami[fnums[2]] * gc[2].v;
                                } else {
                                    gi.u = 0.0;
                                    gi.v = 0.0;
                                    for k in 0..4 {
                                        gi.u += lami[k] * gc[k].u;
                                        gi.v += lami[k] * gc[k].v;
                                    }
                                }
                                if !self.project_point_gi(surfnr[f], &mut pp, &mut gi) {
                                    self.project_point(surfnr[f], &mut pp);
                                }
                            }
                            None => {
                                self.project_point(surfnr[f], &mut pp);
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
    }
}

/// Drops the coefficients of straight edges and flat faces
/// (`CompressCoefficients`); the arrays keep their length.
fn compress_coefficients(ce: &mut CurvedElements) {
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
