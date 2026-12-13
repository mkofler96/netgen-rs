//! Repairs invalid curved elements by bending the interior and, where that
//! is not enough, by reducing the boundary curving (`extend_curving.cpp`,
//! `ExtendCurving` and `CurvedElementQuality`).
//!
//! The validity of a tet is certified by the Bernstein coefficients of
//! `det J_c / det J_s`. The interior edge and face coefficients near bad
//! elements are freed (their order raised) and optimized block by block
//! with damped Newton steps on a regularized distortion energy, in colour
//! order like upstream's parallel sweeps; blocks of one colour share no
//! element, so the serial order gives the same result.
//!
//! Tets get certified Bernstein bounds; prisms, pyramids and hexes are
//! sampled at Gauss points, like upstream.

mod bernstein;
mod driver;

use netgen_gprim::{Inverse, Mat3, Point3, Vec3};
use netgen_mesh::curved::CurvedElements;
use netgen_mesh::identifications::IdType;
use netgen_mesh::{ElementType, Mesh, PointIndex, PointType};

use crate::curvedelems::{element_dshapes, element_ndof, tet_coefficients, tet_shapes, CurvedEvaluator, Topo};
use bernstein::{
    bernstein_cofactors, bernstein_gradient, bernstein_min_bounds, int_rule, smax, smin, vandermonde_inverse,
    BernsteinProduct, Distortion, RuleType, TetBernstein,
};
use netgen_gprim::math::libm;

pub use driver::{curved_element_quality, extend_curving, mesh_extend_curving};

/// The parameters of [`extend_curving`] (`ExtendCurvingParameters`).
#[derive(Clone, Debug)]
pub struct ExtendCurvingParameters {
    /// Target min `det J_c / det J_s`, for bending and straightening.
    pub quality: f64,
    /// Hard bound, below this the boundary curving is reduced.
    pub eps: f64,
    /// Element layers the bending may go into the interior.
    pub max_depth: i32,
    /// Gauss-Seidel sweeps per depth or continuation step.
    pub max_sweeps: i32,
    /// Allow reducing the boundary curving.
    pub reduce: bool,
    /// Passes of boundary release.
    pub max_release_passes: i32,
    /// Boundary entities with `|c| < tol h` are straightened.
    pub straighten_tol: f64,
    /// Subdivision depth of the validity check.
    pub bezier_depth: i32,
    /// Stiffness growth per layer.
    pub beta: f64,
    /// Move inner vertices before bending.
    pub move_vertices: bool,
    /// Vertex layers around the bad elements that move.
    pub vertex_layers: i32,
    /// Sweeps of the vertex relaxation.
    pub vertex_sweeps: i32,
}

impl Default for ExtendCurvingParameters {
    fn default() -> Self {
        Self {
            quality: 0.2,
            eps: 0.05,
            max_depth: 4,
            max_sweeps: 20,
            reduce: true,
            max_release_passes: 4,
            straighten_tol: 0.0,
            bezier_depth: 3,
            beta: 5.0,
            move_vertices: false,
            vertex_layers: 1,
            vertex_sweeps: 10,
        }
    }
}

/// What [`extend_curving`] did (`ExtendCurvingInfo`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ExtendCurvingInfo {
    /// Elements below the quality after curving.
    pub nbad: usize,
    /// Curved elements before.
    pub ncurved_before: usize,
    /// Curved elements after.
    pub ncurved_after: usize,
    /// Boundary entities with reduced curving.
    pub nreleased: usize,
    /// Elements still below `eps`.
    pub nremaining: usize,
    /// Elements the Bezier check could not decide.
    pub nundecided: usize,
    /// Max distance of the released boundary from the geometry.
    pub geometry_error: f64,
    /// Bad elements handled at each depth.
    pub depth_histogram: Vec<usize>,
    /// Inner vertices moved.
    pub nmoved: usize,
    /// Largest vertex move relative to the local element size.
    pub max_vertex_move: f64,
    /// Elements still invalid after bending by cause: folded boundary
    /// face, all vertices on the boundary, inner vertex behind a curved
    /// face, corner with fixed edges, other.
    pub causes: Vec<usize>,
}

/// An edge or face whose coefficients are optimized together (`Block`).
#[derive(Clone, Copy, Debug)]
struct Block {
    face: bool,
    nr: usize,
}

/// Per quadrature point data of a block (`IPData`).
#[derive(Clone, Copy)]
struct IpData {
    /// `(J_c without block part) J_s^{-1}`
    ffix: Mat3,
    /// weight incl. `det J_s` and the depth factor
    w: f64,
    /// physical gradients of the block shapes
    g: [Vec3; 8],
}

#[derive(Default)]
struct BlockWork {
    ips: Vec<IpData>,
    bz_j: Vec<f64>,
    bz_dj: Vec<f64>,
    bzw: Vec<f64>,
    bzinv: Vec<f64>,
}

/// An element prepared for evaluation (`ElemEval`).
#[derive(Default)]
struct ElemEval {
    typ: Option<ElementType>,
    pnums: Vec<PointIndex>,
    nv: usize,
    ndof: usize,
    edgenrs: Vec<usize>,
    facenrs: Vec<usize>,
    coefs: Vec<Vec3>,
    dshapes: Vec<[f64; 3]>,
}

impl ElemEval {
    fn is_tet(&self) -> bool {
        self.typ == Some(ElementType::Tet)
    }

    /// The curved and the straight Jacobian at `xi` (`Jacobians`).
    fn jacobians(&mut self, ce: &CurvedElements, xi: [f64; 3]) -> (Mat3, Mat3) {
        let typ = self.typ.expect("element type");
        element_dshapes(ce, typ, &self.pnums, &self.edgenrs, &self.facenrs, xi, &mut self.dshapes);
        let mut jc = Mat3::splat(0.0);
        let mut js = Mat3::splat(0.0);
        for j in 0..self.ndof {
            for c in 0..3 {
                for k in 0..3 {
                    jc[(c, k)] += self.coefs[j][c] * self.dshapes[j][k];
                }
            }
        }
        for j in 0..self.nv {
            for c in 0..3 {
                for k in 0..3 {
                    js[(c, k)] += self.coefs[j][c] * self.dshapes[j][k];
                }
            }
        }
        (jc, js)
    }

    fn dshape(&self, j: usize) -> Vec3 {
        Vec3::new(self.dshapes[j][0], self.dshapes[j][1], self.dshapes[j][2])
    }
}

/// The optimizer (`CurvingOptimizer`).
struct Optimizer<'a> {
    mesh: &'a mut Mesh,
    ce: CurvedElements,
    topo: Topo,
    params: ExtendCurvingParameters,
    order: i32,
    quad_n: usize,
    bezier_weight: f64,

    eledges: Vec<Vec<usize>>,
    elfaces: Vec<Vec<usize>>,
    edge2el: Vec<Vec<usize>>,
    face2el: Vec<Vec<usize>>,
    edge2sel: Vec<Vec<usize>>,
    face2sel: Vec<Option<usize>>,
    vert2el: Vec<Vec<usize>>,
    vfixed: Vec<bool>,

    efixed: Vec<bool>,
    efree: Vec<bool>,
    ereleased: Vec<bool>,
    ffixed: Vec<bool>,
    ffree: Vec<bool>,
    freleased: Vec<bool>,
    edepth: Vec<i32>,
    fdepth: Vec<i32>,
    eldepth: Vec<i32>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    elvol: Vec<f64>,

    edgecoeffs0: Vec<Vec3>,
    facecoeffs0: Vec<Vec3>,
    elambda: Vec<f64>,
    flambda: Vec<f64>,

    blocks: Vec<Block>,
    colors: Vec<Vec<usize>>,
    eblock: Vec<i32>,
    fblock: Vec<i32>,
    dirty: Vec<bool>,

    surf_samples: std::collections::BTreeMap<usize, Vec<Point3>>,
    touched: Vec<bool>,
    info: ExtendCurvingInfo,
}

fn pidx(p: PointIndex) -> usize {
    p.idx().expect("invalid point")
}

impl<'a> Optimizer<'a> {
    /// Takes the curved elements out of `mesh` (call
    /// [`Mesh::update_topology`] first); [`Optimizer::finish`] puts them
    /// back.
    fn new(mesh: &'a mut Mesh, params: &ExtendCurvingParameters) -> Self {
        let ce = std::mem::take(&mut mesh.curved);
        let topo = Topo::new(mesh);
        let order = ce.order;
        let ne = mesh.volume_elements().len();
        let nedges = topo.edges.len();
        let nfaces = topo.faces.len();
        let mut eledges = Vec::with_capacity(ne);
        let mut elfaces = Vec::with_capacity(ne);
        let mut edge2el = vec![Vec::new(); nedges];
        let mut face2el = vec![Vec::new(); nfaces];
        let mut vert2el = vec![Vec::new(); mesh.points().len()];
        for (ei, el) in mesh.volume_elements().iter().enumerate() {
            let e = topo.element_edges(el.typ(), el.pnums());
            let f = topo.element_faces(el.typ(), el.pnums());
            for &x in &e {
                edge2el[x].push(ei);
            }
            for &x in &f {
                face2el[x].push(ei);
            }
            for &p in el.pnums() {
                vert2el[pidx(p)].push(ei);
            }
            eledges.push(e);
            elfaces.push(f);
        }
        let mut edge2sel = vec![Vec::new(); nedges];
        let mut face2sel = vec![None; nfaces];
        for (sei, el) in mesh.surface_elements().iter().enumerate() {
            for e in topo.element_edges(el.typ(), el.pnums()) {
                edge2sel[e].push(sei);
            }
            face2sel[topo.surface_face(mesh, sei)] = Some(sei);
        }
        for t in edge2el.iter_mut().chain(face2el.iter_mut()).chain(edge2sel.iter_mut()) {
            t.sort_unstable();
        }
        Self {
            mesh,
            ce,
            topo,
            params: params.clone(),
            order,
            quad_n: order.max(3) as usize,
            bezier_weight: 1e3,
            eledges,
            elfaces,
            edge2el,
            face2el,
            edge2sel,
            face2sel,
            vert2el,
            vfixed: Vec::new(),
            efixed: Vec::new(),
            efree: Vec::new(),
            ereleased: Vec::new(),
            ffixed: Vec::new(),
            ffree: Vec::new(),
            freleased: Vec::new(),
            edepth: Vec::new(),
            fdepth: Vec::new(),
            eldepth: Vec::new(),
            lower: Vec::new(),
            upper: Vec::new(),
            elvol: Vec::new(),
            edgecoeffs0: Vec::new(),
            facecoeffs0: Vec::new(),
            elambda: Vec::new(),
            flambda: Vec::new(),
            blocks: Vec::new(),
            colors: Vec::new(),
            eblock: Vec::new(),
            fblock: Vec::new(),
            dirty: Vec::new(),
            surf_samples: std::collections::BTreeMap::new(),
            touched: Vec::new(),
            info: ExtendCurvingInfo::default(),
        }
    }

    fn finish(self) -> ExtendCurvingInfo {
        self.mesh.curved = self.ce;
        self.info
    }

    fn ne(&self) -> usize {
        self.mesh.volume_elements().len()
    }

    fn point(&self, p: PointIndex) -> Point3 {
        *self.mesh.points()[pidx(p)].point()
    }

    // ------------------------------------------------------------
    //   setup
    // ------------------------------------------------------------

    fn setup(&mut self) {
        let ne = self.ne();
        let (nedges, nfaces) = (self.topo.edges.len(), self.topo.faces.len());
        self.efixed = vec![false; nedges];
        self.ffixed = vec![false; nfaces];
        for sei in 0..self.mesh.surface_elements().len() {
            let el = &self.mesh.surface_elements()[sei];
            for e in self.topo.element_edges(el.typ(), el.pnums()) {
                self.efixed[e] = true;
            }
            self.ffixed[self.topo.surface_face(self.mesh, sei)] = true;
        }
        for seg in self.mesh.segments() {
            self.efixed[self.topo.edge(seg[0], seg[1])] = true;
        }

        // identified entities stay as they are
        let np = self.mesh.points().len();
        let mut ident = vec![false; np];
        let mut have_ident = false;
        let ids = self.mesh.identifications();
        for nr in 1..=ids.max_nr() {
            if ids.typ(nr) == IdType::PERIODIC {
                let map = ids.map(nr, np, true);
                for (pi, m) in map.iter().enumerate() {
                    if m.is_valid() && pidx(*m) != pi {
                        ident[pi] = true;
                        have_ident = true;
                    }
                }
            }
        }
        if have_ident {
            for e in 0..nedges {
                let [p1, p2] = self.topo.edges[e];
                if ident[pidx(p1)] && ident[pidx(p2)] {
                    self.efixed[e] = true;
                }
            }
            for f in 0..nfaces {
                if self.topo.face_vertices(f).iter().all(|&v| ident[pidx(v)]) {
                    self.ffixed[f] = true;
                }
            }
        }
        for (pi, p) in self.mesh.points().iter().enumerate() {
            if p.typ() != PointType::Inner {
                ident[pi] = true;
            }
        }
        self.vfixed = ident;

        self.efree = vec![false; nedges];
        self.ffree = vec![false; nfaces];
        self.ereleased = vec![false; nedges];
        self.freleased = vec![false; nfaces];
        self.edepth = vec![-1; nedges];
        self.fdepth = vec![-1; nfaces];
        self.eldepth = vec![-1; ne];
        self.lower = vec![0.0; ne];
        self.upper = vec![0.0; ne];
        self.elvol = vec![0.0; ne];
        for ei in 0..ne {
            let (lo, up) = self.element_bounds(ei, self.params.quality, -1);
            self.lower[ei] = lo;
            self.upper[ei] = up;
            self.elvol[ei] = self.mesh.volume_elements()[ei].volume(self.mesh.points());
        }
    }

    // ------------------------------------------------------------
    //   element evaluation
    // ------------------------------------------------------------

    fn setup_eval(&self, ei: usize, ev: &mut ElemEval) {
        let el = &self.mesh.volume_elements()[ei];
        assert!(
            matches!(el.typ(), ElementType::Tet | ElementType::Prism | ElementType::Pyramid | ElementType::Hex),
            "ExtendCurving: unsupported element type"
        );
        ev.typ = Some(el.typ());
        ev.pnums.clear();
        ev.pnums.extend_from_slice(el.pnums());
        ev.nv = el.typ().np();
        ev.edgenrs.clone_from(&self.eledges[ei]);
        ev.facenrs.clone_from(&self.elfaces[ei]);
        ev.ndof = element_ndof(&self.ce, ev.nv, &ev.edgenrs, &ev.facenrs);
        tet_coefficients(self.mesh, &self.ce, &ev.pnums, &ev.edgenrs, &ev.facenrs, &mut ev.coefs);
        ev.dshapes.clear();
        ev.dshapes.resize(ev.ndof, [0.0; 3]);
    }

    /// The position of the entity's coefficients in the element's
    /// coefficients (`CoefficientOffset`).
    fn coefficient_offset(&self, ev: &ElemEval, face: bool, nr: usize) -> Option<usize> {
        let mut pos = ev.nv;
        for &e in &ev.edgenrs {
            if !face && e == nr {
                return Some(pos);
            }
            pos += (self.ce.edgecoeffsindex[e + 1] - self.ce.edgecoeffsindex[e]) as usize;
        }
        for &f in &ev.facenrs {
            if face && f == nr {
                return Some(pos);
            }
            pos += (self.ce.facecoeffsindex[f + 1] - self.ce.facecoeffsindex[f]) as usize;
        }
        None
    }

    /// Certified bounds of `min det J_c / det J_s` over the element, from
    /// the Bezier coefficients (`ElementBounds`); a negative depth is the
    /// parameters' Bezier depth.
    fn element_bounds(&self, ei: usize, t: f64, depth: i32) -> (f64, f64) {
        let depth = if depth < 0 { self.params.bezier_depth } else { depth };
        let mut ev = ElemEval::default();
        self.setup_eval(ei, &mut ev);
        if ev.is_tet() && self.ce.order >= 2 {
            let p = self.ce.order as usize;
            let tp = TetBernstein::get(p);
            let tp1 = TetBernstein::get(p - 1);
            let tdet = TetBernstein::get(3 * (p - 1));
            let vinv = vandermonde_inverse(p);

            // the map at the lattice -> Bernstein coefficients of the map
            let mut shapes = vec![0.0; ev.ndof];
            let mut xlat = vec![Vec3::new(0.0, 0.0, 0.0); tp.n];
            for (i, x) in xlat.iter_mut().enumerate() {
                tet_shapes(&self.ce, &ev.pnums, &ev.edgenrs, &ev.facenrs, tp.lattice(i), &mut shapes);
                let mut s = Vec3::new(0.0, 0.0, 0.0);
                for j in 0..ev.ndof {
                    s += shapes[j] * ev.coefs[j];
                }
                *x = s;
            }
            let mut b = vec![Vec3::new(0.0, 0.0, 0.0); tp.n];
            for (i, bi) in b.iter_mut().enumerate() {
                let mut s = Vec3::new(0.0, 0.0, 0.0);
                for j in 0..tp.n {
                    s += vinv.at(i, j) * xlat[j];
                }
                *bi = s;
            }

            // Jacobian entries, degree p-1
            let n1 = tp1.n;
            let mut jac = vec![0.0; 9 * n1];
            let mut bc = vec![0.0; tp.n];
            for c in 0..3 {
                for i in 0..tp.n {
                    bc[i] = b[i][c];
                }
                bernstein_gradient(p, &bc, &mut jac[3 * c * n1..3 * (c + 1) * n1]);
            }

            // cofactors of the first row, degree 2(p-1), and the determinant
            let p12 = BernsteinProduct::get(p - 1, 2 * (p - 1));
            let n2 = TetBernstein::get(2 * (p - 1)).n;
            let mut cof = vec![0.0; 3 * n2];
            let mut det = vec![0.0; tdet.n];
            bernstein_cofactors(p, &jac, 1, &mut cof);
            for k in 0..3 {
                p12.mult_add(&jac[k * n1..(k + 1) * n1], &cof[k * n2..(k + 1) * n2], 1.0, &mut det);
            }

            let (_, js) = ev.jacobians(&self.ce, [0.25, 0.25, 0.25]);
            let dets = js.det();
            if dets.abs() < 1e-300 {
                return (-1e300, -1e300);
            }
            for d in det.iter_mut() {
                *d /= dets;
            }
            return bernstein_min_bounds(3 * (p - 1), &det, depth, t);
        }

        // sampled
        let ir = int_rule(rule_type(ev.typ.expect("type")), (2 * self.order + 2) as usize);
        let mut q: f64 = 1e300;
        for x in &ir.pts {
            let (jc, js) = ev.jacobians(&self.ce, *x);
            q = smin(q, jc.det() / js.det());
        }
        (q, q)
    }

    /// Is the element curved (`IsElementCurved`)?
    fn is_element_curved(&self, ei: usize) -> bool {
        let el = &self.mesh.volume_elements()[ei];
        if el.typ() != ElementType::Tet {
            return true;
        }
        element_ndof(&self.ce, 4, &self.eledges[ei], &self.elfaces[ei]) > 4
    }

    fn evaluator(&self) -> CurvedEvaluator<'_> {
        CurvedEvaluator::with_parts(self.mesh, &self.ce, &self.topo)
    }

    // ------------------------------------------------------------
    //   blocks
    // ------------------------------------------------------------

    fn ncoefs(&self, bl: Block) -> usize {
        let idx = if bl.face { &self.ce.facecoeffsindex } else { &self.ce.edgecoeffsindex };
        (idx[bl.nr + 1] - idx[bl.nr]) as usize
    }

    fn coefs_start(&self, bl: Block) -> usize {
        let idx = if bl.face { &self.ce.facecoeffsindex } else { &self.ce.edgecoeffsindex };
        idx[bl.nr] as usize
    }

    fn coefs(&self, bl: Block) -> &[Vec3] {
        let (s, n) = (self.coefs_start(bl), self.ncoefs(bl));
        if bl.face {
            &self.ce.facecoeffs[s..s + n]
        } else {
            &self.ce.edgecoeffs[s..s + n]
        }
    }

    fn coefs_mut(&mut self, bl: Block) -> &mut [Vec3] {
        let (s, n) = (self.coefs_start(bl), self.ncoefs(bl));
        if bl.face {
            &mut self.ce.facecoeffs[s..s + n]
        } else {
            &mut self.ce.edgecoeffs[s..s + n]
        }
    }

    fn coefs0(&self, bl: Block) -> &[Vec3] {
        let (s, n) = (self.coefs_start(bl), self.ncoefs(bl));
        if bl.face {
            &self.facecoeffs0[s..s + n]
        } else {
            &self.edgecoeffs0[s..s + n]
        }
    }

    fn elements(&self, bl: Block) -> &[usize] {
        if bl.face {
            &self.face2el[bl.nr]
        } else {
            &self.edge2el[bl.nr]
        }
    }

    fn entity_size(&self, bl: Block) -> f64 {
        if bl.face {
            let v = self.topo.face_vertices(bl.nr);
            let e1 = self.point(v[1]) - self.point(v[0]);
            let e2 = self.point(v[2]) - self.point(v[0]);
            return e1.cross(&e2).length().sqrt();
        }
        let [p1, p2] = self.topo.edges[bl.nr];
        netgen_gprim::dist(&self.point(p1), &self.point(p2))
    }

    fn depth_weight(&self, ei: usize) -> f64 {
        libm::pow(self.params.beta, f64::from(self.eldepth[ei].max(0)))
    }

    fn add_bezier_data(&self, ev: &ElemEval, pos: usize, nc: usize, w: f64, dets: f64, work: &mut BlockWork) {
        let p = self.order as usize;
        let tp = TetBernstein::get(p);
        let n1 = TetBernstein::get(p - 1).n;
        let vinv = vandermonde_inverse(p);
        let ndof = ev.ndof;
        let n = tp.n;
        let mut shapes = vec![0.0; ndof];
        let mut vals = vec![0.0; (3 + nc) * n];
        let mut bern = vec![0.0; n];
        for l in 0..n {
            tet_shapes(&self.ce, &ev.pnums, &ev.edgenrs, &ev.facenrs, tp.lattice(l), &mut shapes);
            let mut x = Vec3::new(0.0, 0.0, 0.0);
            for j in 0..ndof {
                if j < pos || j >= pos + nc {
                    x += shapes[j] * ev.coefs[j];
                }
            }
            for r in 0..3 {
                vals[r * n + l] = x[r];
            }
            for j in 0..nc {
                vals[(3 + j) * n + l] = shapes[pos + j];
            }
        }
        let (oj, odj) = (work.bz_j.len(), work.bz_dj.len());
        work.bz_j.resize(oj + 9 * n1, 0.0);
        work.bz_dj.resize(odj + 3 * nc * n1, 0.0);
        for m in 0..3 + nc {
            for (i, bi) in bern.iter_mut().enumerate() {
                let mut v = 0.0;
                for l in 0..n {
                    v += vinv.at(i, l) * vals[m * n + l];
                }
                *bi = v;
            }
            if m < 3 {
                bernstein_gradient(p, &bern, &mut work.bz_j[oj + 3 * m * n1..oj + 3 * (m + 1) * n1]);
            } else {
                bernstein_gradient(p, &bern, &mut work.bz_dj[odj + 3 * (m - 3) * n1..odj + 3 * (m - 2) * n1]);
            }
        }
        work.bzw.push(w / TetBernstein::get(3 * (p - 1)).n as f64);
        work.bzinv.push(1.0 / dets);
    }

    /// The penalty `sum w (eps - b)^2` over the Bernstein coefficients
    /// `b < eps` of `det J_c / det J_s`, with gradient and Gauss-Newton
    /// Hessian added to `g`, `h` if given (`BezierPenalty`).
    fn bezier_penalty(&self, work: &BlockWork, nc: usize, c: &[Vec3], gh: Option<(&mut [f64], &mut [f64])>) -> f64 {
        if work.bzw.is_empty() {
            return 0.0;
        }
        let p = self.order as usize;
        let n = 3 * nc;
        let n1 = TetBernstein::get(p - 1).n;
        let n2 = TetBernstein::get(2 * (p - 1)).n;
        let nd = TetBernstein::get(3 * (p - 1)).n;
        let p12 = BernsteinProduct::get(p - 1, 2 * (p - 1));
        let deriv = gh.is_some();
        let (mut g, mut h) = match gh {
            Some((g, h)) => (Some(g), Some(h)),
            None => (None, None),
        };
        let mut jac = vec![0.0; 9 * n1];
        let mut cof = vec![0.0; 9 * n2];
        let mut det = vec![0.0; nd];
        let mut dd = vec![0.0; n * nd];
        let mut gb = vec![0.0; n];
        let mut pen = 0.0;
        for e in 0..work.bzw.len() {
            let dj = &work.bz_dj[3 * nc * n1 * e..3 * nc * n1 * (e + 1)];
            jac.copy_from_slice(&work.bz_j[9 * n1 * e..9 * n1 * (e + 1)]);
            for j in 0..nc {
                for r in 0..3 {
                    for k in 0..3 {
                        for i in 0..n1 {
                            jac[(3 * r + k) * n1 + i] += c[j][r] * dj[(3 * j + k) * n1 + i];
                        }
                    }
                }
            }
            bernstein_cofactors(p, &jac, if deriv { 3 } else { 1 }, &mut cof);
            det.fill(0.0);
            for k in 0..3 {
                p12.mult_add(&jac[k * n1..(k + 1) * n1], &cof[k * n2..(k + 1) * n2], 1.0, &mut det);
            }
            let (w, s) = (work.bzw[e], work.bzinv[e]);
            let mut active = false;
            for &da in &det {
                let v = self.params.eps - s * da;
                if v > 0.0 {
                    pen += w * v * v;
                    active = true;
                }
            }
            if !deriv || !active {
                continue;
            }
            // d det / d c_j(r) = sum_k dJ_jk C(r,k)
            dd.fill(0.0);
            for j in 0..nc {
                for r in 0..3 {
                    for k in 0..3 {
                        p12.mult_add(
                            &dj[(3 * j + k) * n1..(3 * j + k + 1) * n1],
                            &cof[(3 * r + k) * n2..(3 * r + k + 1) * n2],
                            1.0,
                            &mut dd[(3 * j + r) * nd..(3 * j + r + 1) * nd],
                        );
                    }
                }
            }
            let (g, h) = (g.as_deref_mut().expect("g"), h.as_deref_mut().expect("h"));
            for a in 0..nd {
                let v = self.params.eps - s * det[a];
                if v <= 0.0 {
                    continue;
                }
                for i in 0..n {
                    gb[i] = s * dd[i * nd + a];
                }
                for i in 0..n {
                    g[i] -= 2.0 * w * v * gb[i];
                    for l in 0..n {
                        h[i * n + l] += 2.0 * w * gb[i] * gb[l];
                    }
                }
            }
        }
        pen
    }

    /// The energy of the block's elements for coefficients `c`
    /// (`BlockEnergy`).
    fn block_energy(&self, work: &BlockWork, nc: usize, c: &[Vec3], dist: &Distortion) -> f64 {
        let mut e = self.bezier_penalty(work, nc, c, None);
        for ip in &work.ips {
            let mut f = ip.ffix;
            for j in 0..nc {
                for a in 0..3 {
                    for b in 0..3 {
                        f[(a, b)] += c[j][a] * ip.g[j][b];
                    }
                }
            }
            let v = dist.eval(&f, None, None);
            if v >= 1e300 {
                return 1e300;
            }
            e += ip.w * v;
        }
        e
    }

    /// The fidelity term of a released entity and its scale (`Fidelity`).
    fn fidelity(&self, bl: Block, c: &[Vec3]) -> (f64, f64) {
        let released = if bl.face { self.freleased[bl.nr] } else { self.ereleased[bl.nr] };
        if !released {
            return (0.0, 0.0);
        }
        let h = self.entity_size(bl);
        let mut vol = 0.0;
        for &ei in self.elements(bl) {
            vol += self.elvol[ei];
        }
        let lam = if bl.face { self.flambda[bl.nr] } else { self.elambda[bl.nr] };
        let scale = lam * vol / (h * h);
        let c0 = self.coefs0(bl);
        let mut s = 0.0;
        for (cj, c0j) in c.iter().zip(c0) {
            s += (*cj - *c0j).length2();
        }
        (scale * s, scale)
    }

    /// One damped Newton step with line search on the block's
    /// coefficients, returns the largest relative change (`BlockStep`).
    fn block_step(&mut self, bl: Block, work: &mut BlockWork) -> f64 {
        let nc = self.ncoefs(bl);
        if nc == 0 || nc > 8 {
            return 0.0;
        }
        let c: Vec<Vec3> = self.coefs(bl).to_vec();
        let h = self.entity_size(bl);

        // collect quadrature data
        work.ips.clear();
        work.bz_j.clear();
        work.bz_dj.clear();
        work.bzw.clear();
        work.bzinv.clear();
        let mut smin_det: f64 = 1e300;
        let mut ev = ElemEval::default();
        for &ei in self.elements(bl) {
            self.setup_eval(ei, &mut ev);
            let pos = self.coefficient_offset(&ev, bl.face, bl.nr).expect("entity of the element");
            let ir = int_rule(rule_type(ev.typ.expect("type")), self.quad_n);
            let wdepth = self.depth_weight(ei);
            let mut js = Mat3::splat(0.0);
            for (i, x) in ir.pts.iter().enumerate() {
                let (jc, jsi) = ev.jacobians(&self.ce, *x);
                js = jsi;
                let jsinv = js.inverse();
                let mut ip = IpData { ffix: Mat3::splat(0.0), w: 0.0, g: [Vec3::new(0.0, 0.0, 0.0); 8] };
                let mut f = jc * jsinv;
                for j in 0..nc {
                    ip.g[j] = jsinv.transpose() * ev.dshape(pos + j);
                }
                smin_det = smin(smin_det, f.det());
                for j in 0..nc {
                    for a in 0..3 {
                        for b in 0..3 {
                            f[(a, b)] -= c[j][a] * ip.g[j][b];
                        }
                    }
                }
                ip.ffix = f;
                ip.w = ir.w[i] * js.det() * wdepth;
                work.ips.push(ip);
            }
            if ev.is_tet() && self.order >= 2 {
                self.add_bezier_data(&ev, pos, nc, self.bezier_weight * wdepth * self.elvol[ei].abs(), js.det(), work);
            }
        }

        // regularisation (Escobar et al.): h(smin) = epsreg, vanishes for valid blocks
        let epsreg = 1e-2;
        let dist = Distortion { delta2: if smin_det < epsreg { epsreg * (epsreg - smin_det) } else { 0.0 } };

        // gradient and Hessian
        let n = 3 * nc;
        let mut g = vec![0.0; n];
        let mut hm = vec![0.0; n * n];
        let mut d = vec![0.0; n];
        let mut d2 = [0.0; 81];
        let mut gm = Mat3::splat(0.0);
        for ip in &work.ips {
            let mut f = ip.ffix;
            for j in 0..nc {
                for a in 0..3 {
                    for b in 0..3 {
                        f[(a, b)] += c[j][a] * ip.g[j][b];
                    }
                }
            }
            dist.eval(&f, Some(&mut gm), Some(&mut d2));
            for j in 0..nc {
                let gj = gm * ip.g[j];
                for k in 0..3 {
                    g[3 * j + k] += ip.w * gj[k];
                }
            }
            for j in 0..nc {
                for l in 0..nc {
                    for k in 0..3 {
                        for m2 in 0..3 {
                            let mut v = 0.0;
                            for m in 0..3 {
                                for nn in 0..3 {
                                    v += ip.g[j][m] * d2[(3 * k + m) * 9 + 3 * m2 + nn] * ip.g[l][nn];
                                }
                            }
                            hm[(3 * j + k) * n + 3 * l + m2] += ip.w * v;
                        }
                    }
                }
            }
        }
        self.bezier_penalty(work, nc, &c, Some((&mut g, &mut hm)));
        let c0 = c.clone();
        let (fid0, fidscale) = self.fidelity(bl, &c0);
        let e0 = self.block_energy(work, nc, &c0, &dist) + fid0;
        if fidscale > 0.0 {
            let cg = self.coefs0(bl);
            for j in 0..nc {
                for k in 0..3 {
                    g[3 * j + k] += 2.0 * fidscale * (c0[j][k] - cg[j][k]);
                    hm[(3 * j + k) * n + 3 * j + k] += 2.0 * fidscale;
                }
            }
        }

        // damped Newton direction
        let mut trace = 0.0;
        for i in 0..n {
            trace += hm[i * n + i];
        }
        let mut mu = 0.0;
        let mg: Vec<f64> = g.iter().map(|v| -v).collect();
        let mut ok = false;
        let mut hd = vec![0.0; n * n];
        for _ in 0..10 {
            if ok {
                break;
            }
            hd.copy_from_slice(&hm);
            for i in 0..n {
                hd[i * n + i] += mu;
            }
            ok = bernstein::cholesky_solve(n, &hd, &mg, &mut d);
            if !ok {
                mu = if mu == 0.0 { 1e-6 * trace / n as f64 + 1e-300 } else { 10.0 * mu };
            }
        }
        if !ok {
            return 0.0;
        }
        let mut gd = 0.0;
        for i in 0..n {
            gd += g[i] * d[i];
        }
        if gd >= 0.0 {
            return 0.0;
        }

        // line search
        let mut alpha = 1.0;
        let mut change = 0.0;
        let mut ctrial = c0.clone();
        for _ in 0..15 {
            for j in 0..nc {
                for k in 0..3 {
                    ctrial[j][k] = c0[j][k] + alpha * d[3 * j + k];
                }
            }
            let e = self.block_energy(work, nc, &ctrial, &dist) + self.fidelity(bl, &ctrial).0;
            if e <= e0 + 1e-4 * alpha * gd {
                for j in 0..nc {
                    change = smax(change, (ctrial[j] - c0[j]).length() / h);
                }
                self.coefs_mut(bl).copy_from_slice(&ctrial);
                if change > 1e-12 {
                    let els = self.elements(bl).to_vec();
                    for ei in els {
                        self.touched[ei] = true;
                    }
                }
                break;
            }
            alpha *= 0.5;
        }
        change
    }
}

/// The quadrature rule kind of a volume element type.
fn rule_type(typ: ElementType) -> RuleType {
    match typ {
        ElementType::Tet => RuleType::Tet,
        ElementType::Prism => RuleType::Prism,
        ElementType::Pyramid => RuleType::Pyramid,
        _ => RuleType::Hex,
    }
}

/// The local edges of a tet as vertex pairs.
fn tet_edges() -> &'static [[i32; 2]] {
    ElementType::Tet.edges()
}
