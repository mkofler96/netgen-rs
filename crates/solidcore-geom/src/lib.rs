//! solidcore B-rep geometry for the netgen-rs mesher: implements netgen's
//! geometry interface ([`GeometryVertex`], [`GeometryEdge`],
//! [`GeometryFace`]) over solidcore's neutral B-rep record
//! (`solidcore_record::brep::Brep`), which solidcore's STEP reader and its
//! primitives produce, evaluated with `solidcore::eval`.
//!
//! This takes the place of netgen's OpenCascade geometry (`libsrc/occ`),
//! which is not ported. Differences from it:
//!
//! - Faces are meshed like `OCCMeshFace`: in their parameters, in tangent
//!   planes if that fails, with bent edges split.
//! - The mesh size comes from the generic `NetgenGeometry::Analyse`: edge
//!   curvature through [`GeometryEdge::calc_step`], face curvature through
//!   [`restrict_h_trig`] on a parameter grid of each face.
//!
//! Every face's normal is its surface's natural normal; which solid lies on
//! which side comes from the shells' face orientations.

use std::fmt;

mod assembly;
pub mod brep_format;
pub mod iges;
mod import;
pub mod step;

pub use brep_format::{load_brep, read_brep_geometry};
pub use iges::{load_iges, read_iges_geometry};
pub use step::{load_step, read_step_geometry, read_step_traced, SolidGeometry, StepRead};

use netgen_gprim::{BBox, Point3, Vec3};
use netgen_mesh::{EdgePointGeomInfo, Mesh, PointGeomInfo, Segment};
use netgen_meshing::basegeom::{
    restrict_h_trig, FaceMeshing, GeometryEdge, GeometryFace, GeometryVertex, NetgenGeometry, ShapeProperties,
    UvTriangulation,
};
use netgen_meshing::params::MeshingParameters;
use netgen_meshing::surfacechart::ParametricSurface;
use solidcore::eval::{Curve2Eval, CurveEval, SurfaceEval};
use solidcore_record::brep::{Brep, Loop, Shell};

/// Why a record could not be turned into a geometry.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GeometryError(pub String);

impl fmt::Display for GeometryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for GeometryError {}

pub(crate) fn err(msg: impl Into<String>) -> GeometryError {
    GeometryError(msg.into())
}

fn to_ng(v: solidcore::Vec3) -> Point3 {
    Point3::new(v.x, v.y, v.z)
}

fn to_ngv(v: solidcore::Vec3) -> Vec3 {
    Vec3::new(v.x, v.y, v.z)
}

fn to_sc(p: &Point3) -> solidcore::Vec3 {
    solidcore::Vec3::new(p[0], p[1], p[2])
}

struct ScVertex {
    p: Point3,
    props: ShapeProperties,
}

impl GeometryVertex for ScVertex {
    fn point(&self) -> Point3 {
        self.p
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
}

/// An edge: the record edge's curve over its interval, reparametrized to
/// `[0, 1]` like netgen's OCC edges.
struct ScEdge {
    v: [usize; 2],
    curve: CurveEval,
    t0: f64,
    t1: f64,
    length: f64,
    props: ShapeProperties,
    /// 2D geometries: the faces on the edge's left and right.
    domin: i32,
    domout: i32,
}

impl ScEdge {
    fn param(&self, s: f64) -> f64 {
        self.t0 + s * (self.t1 - self.t0)
    }

    fn deriv(&self, s: f64) -> Vec3 {
        match self.curve.derivs(self.param(s)) {
            Some((_, d)) => (self.t1 - self.t0) * to_ngv(d),
            None => Vec3::splat(0.0),
        }
    }

    /// Arc length by Gauss-Legendre quadrature (5 points on 32 pieces).
    fn compute_length(&self) -> f64 {
        const X: [f64; 5] =
            [0.0, -0.538_469_310_105_683_1, 0.538_469_310_105_683_1, -0.906_179_845_938_664, 0.906_179_845_938_664];
        const W: [f64; 5] = [
            0.568_888_888_888_888_9,
            0.478_628_670_499_366_5,
            0.478_628_670_499_366_5,
            0.236_926_885_056_189_1,
            0.236_926_885_056_189_1,
        ];
        const N: usize = 32;
        let mut len = 0.0;
        for i in 0..N {
            let a = i as f64 / N as f64;
            let h = 1.0 / N as f64;
            for k in 0..5 {
                let s = a + 0.5 * h * (1.0 + X[k]);
                len += 0.5 * h * W[k] * self.deriv(s).length();
            }
        }
        len
    }
}

impl GeometryEdge for ScEdge {
    fn start_vertex(&self) -> usize {
        self.v[0]
    }
    fn end_vertex(&self) -> usize {
        self.v[1]
    }
    fn length(&self) -> f64 {
        self.length
    }
    fn center(&self) -> Point3 {
        self.point(0.5)
    }
    fn point(&self, s: f64) -> Point3 {
        self.curve.point(self.param(s)).map_or(Point3::default(), to_ng)
    }
    /// The parameter step whose arc keeps a chord-height ratio of `sag`:
    /// arc length `sag / kappa`, so that the generic analysis restricts the
    /// size to `1 / (kappa * curvaturesafety)` along curved edges.
    fn calc_step(&self, s: f64, sag: f64) -> f64 {
        let Some(jet) = self.curve.jet(self.param(s)) else { return 1.0 };
        let kappa = to_ngv(jet.curvature).length();
        let speed = self.deriv(s).length();
        if kappa < 1e-10 || speed == 0.0 {
            return 1.0;
        }
        (sag / kappa / speed).min(1.0)
    }
    /// Closest point: the best of 100 samples, refined by Newton steps (as
    /// netgen's OCC edges do when OpenCascade's projection fails).
    fn project_point(&self, p: &mut Point3, gi: Option<&mut EdgePointGeomInfo>) {
        let target = *p;
        let mut best = 0.0;
        let mut bestd = f64::INFINITY;
        const N: usize = 100;
        for i in 0..=N {
            let s = i as f64 / N as f64;
            let d = (self.point(s) - target).length2();
            if d < bestd {
                bestd = d;
                best = s;
            }
        }
        for _ in 0..20 {
            let c = self.point(best);
            let d1 = self.deriv(best);
            let h = 1e-6;
            let d2 = (1.0 / (2.0 * h)) * (self.deriv((best + h).min(1.0)) - self.deriv((best - h).max(0.0)));
            let r: Vec3 = c - target;
            let f = r * d1;
            let fp = d1 * d1 + r * d2;
            if fp.abs() < 1e-30 {
                break;
            }
            let snew = (best - f / fp).clamp(0.0, 1.0);
            if (snew - best).abs() < 1e-12 {
                best = snew;
                break;
            }
            best = snew;
        }
        if let Some(gi) = gi {
            gi.dist = best;
        }
        *p = self.point(best);
    }
    fn tangent(&self, s: f64) -> Vec3 {
        self.deriv(s)
    }
    /// The length of the curve's curvature vector.
    fn curvature(&self, s: f64) -> f64 {
        self.curve.jet(self.param(s)).map_or(0.0, |jet| to_ngv(jet.curvature).length())
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
    fn domin(&self) -> i32 {
        self.domin
    }
    fn domout(&self) -> i32 {
        self.domout
    }
}

/// One use of an edge in a face loop: the edge, whether the loop runs from
/// its start to its end, and its curve in the face's parameters.
struct EdgeUse {
    edge: usize,
    forward: bool,
    pcurve: Option<Curve2Eval>,
    /// the edge's parameter interval
    params: (f64, f64),
}

/// A face: the record face's surface (its NURBS form for analytic
/// surfaces) and its loops.
struct ScFace {
    nr: i32,
    surface: SurfaceEval,
    domain: [[f64; 2]; 2],
    /// the surface's own parameter box (`None`: unbounded or periodic)
    clamp: [Option<(f64, f64)>; 2],
    period: [Option<f64>; 2],
    uses: Vec<EdgeUse>,
    edges: Vec<usize>,
    bbox: BBox<3>,
    props: ShapeProperties,
    domin: i32,
    domout: i32,
    /// solidcore's display tessellation of the face, in its parameters
    triangulation: Option<UvTriangulation>,
    /// the face's area from that tessellation
    area: Option<f64>,
    /// Turned over (2D geometries whose face normal pointed down):
    /// normal and boundary the other way.
    reversed: bool,
}

impl ScFace {
    /// Shifts `uv` by whole periods into the face's parameter box.
    fn unwrap_uv(&self, mut uv: [f64; 2]) -> [f64; 2] {
        for k in 0..2 {
            if let Some(per) = self.period[k] {
                let [lo, hi] = self.domain[k];
                let mid = 0.5 * (lo + hi);
                while uv[k] < mid - 0.5 * per {
                    uv[k] += per;
                }
                while uv[k] > mid + 0.5 * per {
                    uv[k] -= per;
                }
            }
        }
        uv
    }

    fn eval_point(&self, u: f64, v: f64) -> Point3 {
        self.surface.point([u, v]).map_or(Point3::default(), to_ng)
    }

    /// The unit natural normal at (u, v); at a degenerate point the normal
    /// a little way into the face's parameter box.
    fn normal_uv(&self, u: f64, v: f64) -> Vec3 {
        let n = |u: f64, v: f64| natural_normal(self.surface.derivs(u, v));
        let mut nv = n(u, v);
        if nv.length() == 0.0 {
            let cu = 0.5 * (self.domain[0][0] + self.domain[0][1]);
            let cv = 0.5 * (self.domain[1][0] + self.domain[1][1]);
            nv = n(u + 1e-6 * (cu - u), v + 1e-6 * (cv - v));
        }
        nv.normalized()
    }
}

impl ScFace {
    /// The larger absolute principal curvature at (u, v), from the
    /// fundamental forms; `None` where the normal is undefined.
    fn principal_curvature(&self, u: f64, v: f64) -> Option<f64> {
        let (Some((_, su, sv)), Some((suu, suv, svv))) = (self.surface.derivs(u, v), self.surface.second(u, v)) else {
            return None;
        };
        let (su, sv, suu, suv, svv) = (to_ngv(su), to_ngv(sv), to_ngv(suu), to_ngv(suv), to_ngv(svv));
        let n = su.cross(&sv);
        let nl = n.length();
        if nl < 1e-12 {
            return None;
        }
        let n = (1.0 / nl) * n;
        let (e, f, g) = (su * su, su * sv, sv * sv);
        let (l, m, nn) = (suu * n, suv * n, svv * n);
        let denom = e * g - f * f;
        if denom <= 0.0 {
            return None;
        }
        let k = (l * nn - m * m) / denom;
        let h = (e * nn - 2.0 * f * m + g * l) / (2.0 * denom);
        let disc = (h * h - k).max(0.0).sqrt();
        Some((h + disc).abs().max((h - disc).abs()))
    }

    /// The face's triangulation in its own parameters from solidcore's
    /// tessellation plan: the nodes projected back onto the surface, each
    /// triangle's parameters on one side of a seam.
    /// The tessellation in the face's parameters, and its area.
    fn triangulation_from(
        &self,
        plan: &solidcore_tess::TessPlan,
        fp: &solidcore_tess::FacePlan,
    ) -> (UvTriangulation, Option<f64>) {
        let surface = fp.surface.and_then(|i| plan.surfaces.get(i as usize));
        let points: Vec<Option<solidcore::Vec3>> = fp
            .uv
            .iter()
            .enumerate()
            .map(|(k, puv)| match (fp.fixed.get(k), surface) {
                (Some(q), _) => Some(solidcore::Vec3::new(q.x, q.y, q.z)),
                (None, Some(s)) => Some(s.eval(puv[0], puv[1]).0),
                (None, None) => None,
            })
            .collect();
        let mut area = 0.0;
        let mut area_known = !fp.triangles.is_empty();
        for t in &fp.triangles {
            match t.iter().map(|&i| points.get(i as usize).copied().flatten()).collect::<Option<Vec<_>>>() {
                Some(q) => area += 0.5 * (q[1] - q[0]).cross(q[2] - q[0]).length(),
                None => area_known = false,
            }
        }
        let area = (area_known && area.is_finite() && area > 0.0).then_some(area);
        let uv: Vec<[f64; 2]> = points
            .iter()
            .map(|p| match p {
                Some(p) => {
                    let uv = self.surface.project(*p, None, f64::INFINITY).unwrap_or([f64::NAN; 2]);
                    self.unwrap_uv(uv)
                }
                None => [f64::NAN; 2],
            })
            .collect();
        let mut out = UvTriangulation::default();
        for t in &fp.triangles {
            let Some(mut par) = t.iter().map(|&i| uv.get(i as usize).copied()).collect::<Option<Vec<_>>>() else {
                continue;
            };
            if par.iter().any(|p| !p[0].is_finite() || !p[1].is_finite()) {
                continue;
            }
            for k in 0..2 {
                if let Some(per) = self.period[k] {
                    for j in 1..3 {
                        while par[j][k] - par[0][k] > 0.5 * per {
                            par[j][k] -= per;
                        }
                        while par[0][k] - par[j][k] > 0.5 * per {
                            par[j][k] += per;
                        }
                    }
                }
            }
            let base = out.uv.len();
            out.uv.extend_from_slice(&par[..3]);
            out.trigs.push([base, base + 1, base + 2]);
        }
        (out, area)
    }
}

impl ParametricSurface for ScFace {
    fn value(&self, u: f64, v: f64) -> Point3 {
        self.eval_point(u, v)
    }
    fn d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        match self.surface.derivs(u, v) {
            Some((p, su, sv)) => (to_ng(p), to_ngv(su), to_ngv(sv)),
            None => (self.eval_point(u, v), Vec3::splat(0.0), Vec3::splat(0.0)),
        }
    }
    /// The unit natural normal; at a degenerate point the normal on the
    /// way to the face's parameter centre (as `OCCSurface::GetNormalVector`
    /// estimates it).
    fn normal(&self, gi: &PointGeomInfo) -> Vec3 {
        let n = |u: f64, v: f64| natural_normal(self.surface.derivs(u, v));
        let mut nv = n(gi.u, gi.v);
        if nv.length() == 0.0 {
            let uc = 0.5 * (self.domain[0][0] + self.domain[0][1]);
            let vc = 0.5 * (self.domain[1][0] + self.domain[1][1]);
            let mut f = 1e-3;
            while f <= 0.1 && nv.length() == 0.0 {
                nv = n(gi.u + f * (uc - gi.u), gi.v + f * (vc - gi.v));
                f *= 4.0;
            }
        }
        let nv = nv.normalized();
        if self.reversed {
            -1.0 * nv
        } else {
            nv
        }
    }
    /// Newton from the given parameters, the global projection if that
    /// fails (`OCCSurface::Project`, which leaves trignum 1).
    fn project(&self, p: &mut Point3, gi: &mut PointGeomInfo) {
        let mut q = *p;
        let mut g = *gi;
        if !GeometryFace::project_point_gi(self, &mut q, &mut g) {
            q = *p;
            g = GeometryFace::project(self, &mut q);
        }
        *p = q;
        gi.u = g.u;
        gi.v = g.v;
        gi.trignum = 1;
    }
    fn uv_bounds(&self) -> [f64; 4] {
        [self.domain[0][0], self.domain[0][1], self.domain[1][0], self.domain[1][1]]
    }
}

/// `PROJECTION_TOLERANCE` of netgen's OCC geometry.
const PROJECTION_TOLERANCE: f64 = 1e-10;

impl GeometryFace for ScFace {
    fn edges(&self) -> &[usize] {
        &self.edges
    }
    fn center(&self) -> Point3 {
        let u = 0.5 * (self.domain[0][0] + self.domain[0][1]);
        let v = 0.5 * (self.domain[1][0] + self.domain[1][1]);
        self.eval_point(u, v)
    }
    fn n_boundaries(&self) -> usize {
        0
    }
    /// The mesh segments of the face's edge uses in loop order, with the
    /// parameters of their end points from the use's pcurve.
    fn boundary(&self, mesh: &Mesh) -> Vec<Segment> {
        // the segments on each of the face's edges, in mesh order, in one pass
        let mut on_edge: std::collections::HashMap<i32, Vec<Segment>> =
            self.edges.iter().map(|&e| (e as i32 + 1, Vec::new())).collect();
        for s in mesh.segments() {
            if let Some(ed) = mesh.edge_descriptor(s.index()) {
                if let Some(list) = on_edge.get_mut(&ed.edgenr()) {
                    list.push(*s);
                }
            }
        }
        self.boundary_with(mesh, &|e| on_edge.get(&e).cloned().unwrap_or_default())
    }
    fn boundary_with(&self, mesh: &Mesh, segments_of_edge: &dyn Fn(i32) -> Vec<Segment>) -> Vec<Segment> {
        let mut segs = Vec::new();
        for u in &self.uses {
            // only the face's own edges have segments here
            let mut es: Vec<Segment> =
                if self.edges.contains(&u.edge) { segments_of_edge(u.edge as i32 + 1) } else { Vec::new() };
            let (t0, t1) = u.params;
            for s in &mut es {
                for j in 0..2 {
                    let t = t0 + s.epgeominfo(j).dist * (t1 - t0);
                    let uv = match &u.pcurve {
                        Some(pc) => pc.eval(t),
                        None => None,
                    };
                    let uv = match uv {
                        Some(uv) => uv,
                        None => {
                            let mut p = *mesh.points()[s[j].idx().expect("point")].point();
                            let gi = GeometryFace::project(self, &mut p);
                            [gi.u, gi.v]
                        }
                    };
                    let gi = s.geominfo_mut(j);
                    gi.trignum = self.nr + 1;
                    gi.u = uv[0];
                    gi.v = uv[1];
                }
            }
            if !u.forward {
                es.reverse();
                for s in &mut es {
                    let (a, b) = (s[0], s[1]);
                    s[0] = b;
                    s[1] = a;
                    let (g0, g1) = (*s.epgeominfo(0), *s.epgeominfo(1));
                    *s.epgeominfo_mut(0) = g1;
                    *s.epgeominfo_mut(1) = g0;
                }
            }
            segs.extend(es);
        }
        if self.reversed {
            segs.reverse();
            for s in &mut segs {
                let (a, b) = (s[0], s[1]);
                s[0] = b;
                s[1] = a;
                let (g0, g1) = (*s.epgeominfo(0), *s.epgeominfo(1));
                *s.epgeominfo_mut(0) = g1;
                *s.epgeominfo_mut(1) = g0;
                let (h0, h1) = (*s.geominfo(0), *s.geominfo(1));
                *s.geominfo_mut(0) = h1;
                *s.geominfo_mut(1) = h0;
            }
        }
        segs
    }
    fn project(&self, p: &mut Point3) -> PointGeomInfo {
        let uv = self
            .surface
            .project(to_sc(p), None, f64::INFINITY)
            .unwrap_or([0.5 * (self.domain[0][0] + self.domain[0][1]), 0.5 * (self.domain[1][0] + self.domain[1][1])]);
        let uv = self.unwrap_uv(uv);
        *p = self.eval_point(uv[0], uv[1]);
        PointGeomInfo { trignum: self.nr + 1, u: uv[0], v: uv[1] }
    }
    /// Newton iteration on the surface's first derivatives from the given
    /// parameters (`OCCFace::ProjectPointGI`).
    fn project_point_gi(&self, p_: &mut Point3, gi: &mut PointGeomInfo) -> bool {
        let (mut u, mut v) = (gi.u, gi.v);
        let p = *p_;
        let Some((mut x, mut du, mut dv)) = self.surface.derivs(u, v).map(|(a, b, c)| (to_ng(a), to_ngv(b), to_ngv(c)))
        else {
            return false;
        };
        if (p - x).length2() <= PROJECTION_TOLERANCE * PROJECTION_TOLERANCE {
            return true;
        }
        let mut count = 0;
        let mut out = false;
        loop {
            count += 1;
            let n = du.cross(&dv);
            let det = netgen_gprim::point::determinant(&n, &du, &dv);
            if det < 1e-15 {
                return false;
            }
            let r: Vec3 = p - x;
            let lambda = netgen_gprim::point::determinant(&n, &r, &dv) / det;
            let mu = netgen_gprim::point::determinant(&n, &du, &r) / det;
            u += lambda;
            v += mu;
            let uc = self.clamp[0].map_or(u, |(lo, hi)| u.clamp(lo, hi));
            let vc = self.clamp[1].map_or(v, |(lo, hi)| v.clamp(lo, hi));
            if !u.is_finite() || !v.is_finite() {
                return false;
            }
            if uc != u || vc != v {
                if out {
                    return false;
                }
                out = true;
                u = uc;
                v = vc;
            } else {
                out = false;
            }
            let xold = x;
            match self.surface.derivs(u, v) {
                Some((a, b, c)) => {
                    x = to_ng(a);
                    du = to_ngv(b);
                    dv = to_ngv(c);
                }
                None => return false,
            }
            if (xold - x).length2() <= PROJECTION_TOLERANCE * PROJECTION_TOLERANCE || count >= 50 {
                break;
            }
        }
        if count == 50 {
            return false;
        }
        *p_ = x;
        gi.u = u;
        gi.v = v;
        gi.trignum = self.nr + 1;
        true
    }
    fn point(&self, gi: &PointGeomInfo) -> Point3 {
        self.eval_point(gi.u, gi.v)
    }
    fn bounding_box(&self) -> BBox<3> {
        self.bbox
    }
    /// The larger absolute principal curvature, from the fundamental forms
    /// (0 where the normal is undefined).
    fn curvature(&self, gi: &PointGeomInfo) -> f64 {
        self.principal_curvature(gi.u, gi.v).unwrap_or(0.0)
    }
    fn curvature_uv(&self, u: f64, v: f64) -> Option<f64> {
        self.principal_curvature(u, v)
    }
    fn uv_triangulation(&self) -> Option<&UvTriangulation> {
        self.triangulation.as_ref()
    }
    /// Curvature restriction on a 16 x 16 grid of the face's parameter box.
    fn restrict_h(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
        const N: usize = 16;
        let [[u0, u1], [v0, v1]] = self.domain;
        let gi = |i: usize, j: usize| PointGeomInfo {
            trignum: self.nr + 1,
            u: u0 + (u1 - u0) * i as f64 / N as f64,
            v: v0 + (v1 - v0) * j as f64 / N as f64,
        };
        for i in 0..N {
            for j in 0..N {
                let (a, b, c, d) = (gi(i, j), gi(i + 1, j), gi(i + 1, j + 1), gi(i, j + 1));
                restrict_h_trig(self, mesh, &a, &b, &c, mp, 0, 0.0);
                restrict_h_trig(self, mesh, &a, &c, &d, mp, 0, 0.0);
            }
        }
    }
    fn normal(&self, p: &Point3, gi: Option<&PointGeomInfo>) -> Vec3 {
        let n = match gi {
            Some(gi) => self.normal_uv(gi.u, gi.v),
            None => {
                let mut q = *p;
                let g = GeometryFace::project(self, &mut q);
                self.normal_uv(g.u, g.v)
            }
        };
        if self.reversed {
            -1.0 * n
        } else {
            n
        }
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
    fn parametric(&self) -> Option<&dyn ParametricSurface> {
        Some(self)
    }
    fn area(&self) -> Option<f64> {
        self.area
    }
    /// `OCCFace::AlignGeomInfo`: at a pole take the other point's
    /// parameter, across a seam shift by the period.
    fn align_geom_info(&self, gi1: &mut PointGeomInfo, gi2: &mut PointGeomInfo) {
        let singular = |gi: &PointGeomInfo| -> (bool, bool) {
            match self.surface.derivs(gi.u, gi.v) {
                Some((_, du, dv)) => {
                    let (dum, dvm) = (du.length(), dv.length());
                    (dum < 1e-8 * dvm, dvm < 1e-8 * dum)
                }
                None => (false, false),
            }
        };
        let (su1, sv1) = singular(gi1);
        let (su2, sv2) = singular(gi2);
        if su1 && !su2 {
            gi1.u = gi2.u;
        }
        if su2 && !su1 {
            gi2.u = gi1.u;
        }
        if sv1 && !sv2 {
            gi1.v = gi2.v;
        }
        if sv2 && !sv1 {
            gi2.v = gi1.v;
        }
        let periodic = |a: &mut f64, b: &mut f64, period: f64, pmax: f64| {
            if period == 0.0 || (*a - *b).abs() <= 0.5 * period {
                return;
            }
            let (lo, hi) = if *a < *b { (a, b) } else { (b, a) };
            if *lo + period <= pmax + 1e-8 * period {
                *lo += period;
            } else {
                *hi -= period;
            }
        };
        periodic(&mut gi1.u, &mut gi2.u, self.period[0].unwrap_or(0.0), self.domain[0][1]);
        periodic(&mut gi1.v, &mut gi2.v, self.period[1].unwrap_or(0.0), self.domain[1][1]);
    }
    fn domin(&self) -> i32 {
        self.domin
    }
    fn domout(&self) -> i32 {
        self.domout
    }
}

/// The shapes of the records read so far, numbered across the records.
#[derive(Default)]
struct Parts {
    vertices: Vec<ScVertex>,
    edges: Vec<ScEdge>,
    edge_params: Vec<(f64, f64)>,
    faces: Vec<ScFace>,
    solids: Vec<ShapeProperties>,
    /// Gluing: the distance below which shapes of different records are
    /// the same.
    glue: Option<f64>,
}

fn add_record(parts: &mut Parts, rec: &Brep) -> Result<(), GeometryError> {
    let (vo0, eo) = (parts.vertices.len(), parts.edges.len());
    // record vertex -> geometry vertex (an earlier record's when glued)
    let mut vmap = Vec::with_capacity(rec.vertices.len());
    for v in &rec.vertices {
        let p = Point3::new(v.point[0], v.point[1], v.point[2]);
        let same = parts.glue.and_then(|tol| (0..vo0).find(|&k| (parts.vertices[k].p - p).length() < tol));
        vmap.push(same.unwrap_or_else(|| {
            parts.vertices.push(ScVertex { p, props: ShapeProperties::default() });
            parts.vertices.len() - 1
        }));
    }

    // record edge -> (geometry edge, whether it runs the same way)
    let mut emap: Vec<(usize, bool)> = Vec::with_capacity(rec.edges.len());
    for (i, e) in rec.edges.iter().enumerate() {
        let c = solidcore_convert::curve(e.parameters()).map_err(|x| err(format!("edge {i}: {x:?}")))?;
        let curve = CurveEval::new(&c).map_err(|x| err(format!("edge {i}: {x}")))?;
        let mut edge = ScEdge {
            v: [vmap[e.vertices[0] as usize], vmap[e.vertices[1] as usize]],
            curve,
            t0: e.interval[0],
            t1: e.interval[1],
            length: 0.0,
            props: ShapeProperties::default(),
            domin: -1,
            domout: -1,
        };
        if let Some(tol) = parts.glue {
            if let Some(m) = (0..eo).find_map(|k| same_edge(&parts.edges[k], &edge, tol).map(|f| (k, f))) {
                emap.push(m);
                continue;
            }
        }
        edge.length = edge.compute_length();
        parts.edge_params.push((e.interval[0], e.interval[1]));
        parts.edges.push(edge);
        emap.push((parts.edges.len() - 1, true));
    }

    // solids: the bounded material regions; a face's domin is the solid
    // behind its natural normal, domout the one in front
    let mut domin = vec![-1i32; rec.faces.len()];
    let mut domout = vec![-1i32; rec.faces.len()];
    let solids = &mut parts.solids;
    for (ri, region) in rec.regions.iter().enumerate() {
        if ri == 0 || region.void {
            continue;
        }
        let s = solids.len() as i32;
        solids.push(ShapeProperties::default());
        for &sh in &region.shells {
            if let Some(Shell::Faces { faces, .. }) = rec.shells.get(sh as usize) {
                for of in faces {
                    let f = of.face as usize;
                    if of.forward {
                        domin[f] = s;
                    } else {
                        domout[f] = s;
                    }
                }
            }
        }
    }

    // solidcore's tessellation stands in for OpenCascade's
    // BRepMesh_IncrementalMesh (relative deflection 0.01, angle 0.5) on
    // which the mesh-size analysis samples the faces' curvature
    let size = {
        let mut b = BBox::<3>::empty();
        for &v in &vmap {
            b.add(&parts.vertices[v].p);
        }
        for &(e, _) in &emap {
            let e = &parts.edges[e];
            for k in 0..=8 {
                b.add(&e.point(k as f64 / 8.0));
            }
        }
        b.diam()
    };
    let tess = solidcore_tess::plan(rec, &solidcore_tess::MeshTolerance { chord: 0.01 * size, angle: Some(0.5) }, size)
        .ok()
        .map(|(plan, _)| plan);

    for (fi, f) in rec.faces.iter().enumerate() {
        let s = solidcore_convert::surface(f.parameters()).map_err(|x| err(format!("face {fi}: {x:?}")))?;
        let surface = SurfaceEval::new(&s).map_err(|x| err(format!("face {fi}: {x}")))?;
        let dom = surface.domain();
        let clamp = [
            if dom.period[0].is_some() { None } else { dom.range[0] },
            if dom.period[1].is_some() { None } else { dom.range[1] },
        ];
        let mut uses = Vec::new();
        let mut fedges = Vec::new();
        let mut bbox = BBox::<3>::empty();
        for l in &f.loops {
            if let Loop::Edges { edges: oes } = l {
                for oe in oes {
                    let (e, same_dir) = emap[oe.edge as usize];
                    // an edge of an earlier record: its parameter is not
                    // this face's pcurve's, so the face projects instead
                    let pcurve = if e >= eo { solidcore_convert::curve2(&oe.pcurve).evaluator() } else { None };
                    uses.push(EdgeUse {
                        edge: e,
                        forward: oe.forward == same_dir,
                        pcurve,
                        params: parts.edge_params[e],
                    });
                    if !fedges.contains(&e) {
                        fedges.push(e);
                    }
                    for k in 0..=8 {
                        bbox.add(&parts.edges[e].point(k as f64 / 8.0));
                    }
                }
            }
        }
        let face = ScFace {
            nr: parts.faces.len() as i32,
            surface,
            domain: f.domain,
            clamp,
            period: dom.period,
            uses,
            edges: fedges,
            bbox,
            props: ShapeProperties::default(),
            domin: domin[fi],
            domout: domout[fi],
            triangulation: None,
            area: None,
            reversed: false,
        };
        // the surface inside the parameter box, sampled
        let mut bbox = face.bbox;
        let [[u0, u1], [v0, v1]] = face.domain;
        for i in 0..=8 {
            for j in 0..=8 {
                bbox.add(&face.eval_point(u0 + (u1 - u0) * i as f64 / 8.0, v0 + (v1 - v0) * j as f64 / 8.0));
            }
        }
        let (triangulation, area) = tess
            .as_ref()
            .and_then(|plan| {
                let fp = plan.faces.iter().find(|fp| fp.face as usize == fi)?;
                let (t, a) = face.triangulation_from(plan, fp);
                Some((Some(t), a))
            })
            .unwrap_or((None, None));
        let face = ScFace { bbox, triangulation, area, ..face };
        if parts.glue.is_some() {
            if let Some(k) =
                (0..parts.faces.len()).find(|&k| same_face(&parts.faces[k], &face, parts.glue.unwrap_or(0.0)))
            {
                merge_domains(&mut parts.faces[k], &face);
                continue;
            }
        }
        parts.faces.push(face);
    }
    Ok(())
}

/// Is `new` (of a later record) the edge `old`? Then whether it runs the
/// same way.
fn same_edge(old: &ScEdge, new: &ScEdge, tol: f64) -> Option<bool> {
    let same_ends = old.v == new.v || old.v == [new.v[1], new.v[0]];
    if !same_ends {
        return None;
    }
    for s in [0.25, 0.5, 0.75] {
        let mut p = new.point(s);
        let q = p;
        old.project_point(&mut p, None);
        if (p - q).length() > tol {
            return None;
        }
    }
    let forward = if old.v[0] != old.v[1] {
        old.v == new.v
    } else {
        // a closed edge: compare the directions at the start
        old.tangent(0.0) * new.tangent(0.0) > 0.0
    };
    Some(forward)
}

/// Is `new` (of a later record) the face `old`: the same edges, and its
/// centre on `old`?
fn same_face(old: &ScFace, new: &ScFace, tol: f64) -> bool {
    let mut a = old.edges.clone();
    let mut b = new.edges.clone();
    a.sort_unstable();
    b.sort_unstable();
    if a != b {
        return false;
    }
    let mut p = new.center();
    let q = p;
    GeometryFace::project(old, &mut p);
    (p - q).length() < tol
}

/// Puts `new`'s solids on the sides of `old` they lie on.
fn merge_domains(old: &mut ScFace, new: &ScFace) {
    let c = old.center();
    let agree = GeometryFace::normal(old, &c, None) * GeometryFace::normal(new, &c, None) > 0.0;
    let (nin, nout) = if agree { (new.domin, new.domout) } else { (new.domout, new.domin) };
    if old.domin < 0 {
        old.domin = nin;
    }
    if old.domout < 0 {
        old.domout = nout;
    }
}

/// Builds the mesher's geometry from a solidcore B-rep record. Every
/// bounded, non-void region becomes a solid (domain), in region order.
pub fn geometry_from_record(rec: &Brep) -> Result<NetgenGeometry, GeometryError> {
    geometry_from_records(std::slice::from_ref(rec))
}

/// One geometry of several records (a compound, as upstream's OCC geometry
/// of a STEP file with several solids): their vertices, edges, faces and
/// solids numbered one record after the other. Records are not glued:
/// faces two solids share must be one face of one record.
///
/// # Errors
///
/// If a curve or surface of a record cannot be evaluated.
pub fn geometry_from_records(recs: &[Brep]) -> Result<NetgenGeometry, GeometryError> {
    build(recs, None, 3)
}

/// A 2D geometry of planar sheets in the xy plane (upstream's OCC geometry
/// of dimension 2): the faces are the domains, each edge has the faces on
/// its left and right, and faces whose normal points down are turned over
/// (`FixFaceOrientation`, judged at the face's first vertex).
///
/// # Errors
///
/// As [`geometry_from_records`].
pub fn geometry_from_records_2d(recs: &[Brep]) -> Result<NetgenGeometry, GeometryError> {
    build(recs, None, 2)
}

/// [`geometry_from_records`] with the records glued: vertices, edges and
/// faces of later records that coincide (within `1e-6` of the records'
/// size) with earlier ones are the same shapes, so solids touching along
/// a face share it, with a solid on each side (the gluing upstream's
/// `GlueGeometry` gets from OpenCascade's general fuse). Where faces only
/// partly touch, imprint the records first ([`step::glue_records`]).
///
/// # Errors
///
/// As [`geometry_from_records`].
pub fn geometry_from_records_glued(recs: &[Brep]) -> Result<NetgenGeometry, GeometryError> {
    let mut b = BBox::<3>::empty();
    for r in recs {
        for v in &r.vertices {
            b.add(&Point3::new(v.point[0], v.point[1], v.point[2]));
        }
    }
    build(recs, Some(1e-6 * b.diam().max(1e-300)), 3)
}

fn build(recs: &[Brep], glue: Option<f64>, dimension: i32) -> Result<NetgenGeometry, GeometryError> {
    let mut parts = Parts { glue, ..Parts::default() };
    for rec in recs {
        add_record(&mut parts, rec)?;
    }
    if dimension == 2 {
        for (k, f) in parts.faces.iter_mut().enumerate() {
            if let Some(u) = f.uses.first() {
                let e = &parts.edges[u.edge];
                let v = if u.forward { e.v[0] } else { e.v[1] };
                let p = parts.vertices[v].p;
                if GeometryFace::normal(f, &p, None)[2] < 0.0 {
                    f.reversed = true;
                }
            }
            for u in &f.uses {
                let e = &mut parts.edges[u.edge];
                if u.forward != f.reversed {
                    e.domin = k as i32;
                } else {
                    e.domout = k as i32;
                }
            }
        }
    }
    let mut bounding_box = BBox::<3>::empty();
    for f in &parts.faces {
        let b = GeometryFace::bounding_box(f);
        bounding_box.add(b.pmin());
        bounding_box.add(b.pmax());
    }
    Ok(NetgenGeometry {
        vertices: parts.vertices.into_iter().map(|v| Box::new(v) as Box<dyn GeometryVertex>).collect(),
        edges: parts.edges.into_iter().map(|e| Box::new(e) as Box<dyn GeometryEdge>).collect(),
        faces: parts.faces.into_iter().map(|f| Box::new(f) as Box<dyn GeometryFace>).collect(),
        solids: parts.solids,
        bounding_box,
        face_meshing: FaceMeshing::Occ,
        identifications: Default::default(),
        dimension,
        geomtype: netgen_mesh::GeomType::OCC,
    })
}

/// Reads the solids of a STEP file (`.step` / `.stp`) as geometries, one
/// per solid, with solidcore's STEP reader; solids it cannot read are
/// returned as errors.
pub fn read_step(text: &str) -> Result<Vec<Result<NetgenGeometry, GeometryError>>, GeometryError> {
    let ex = solidcore_record::step::p21::parse(text).map_err(|e| err(format!("STEP: {e:?}")))?;
    let read = solidcore_step::topology::read_solids_with(&ex, &crate::import::FitTrims);
    let mut out: Vec<Result<NetgenGeometry, GeometryError>> =
        read.solids.iter().map(|s| geometry_from_record(&s.brep)).collect();
    for f in &read.failures {
        out.push(Err(err(format!("STEP solid #{}: {}", f.item, f.message))));
    }
    Ok(out)
}

/// `su × sv` from surface derivatives, zero where they are (nearly)
/// parallel or one vanishes: at a pole or apex (of a spline, where `su` is
/// tiny but not zero) the cross product is rounding noise.
fn natural_normal(d: Option<(solidcore::Vec3, solidcore::Vec3, solidcore::Vec3)>) -> Vec3 {
    match d {
        Some((_, su, sv)) => {
            let c = su.cross(sv);
            let scale = su.length_squared() + sv.length_squared();
            if c.length() <= 1e-9 * scale || !c.length().is_finite() {
                Vec3::splat(0.0)
            } else {
                to_ngv(c)
            }
        }
        None => Vec3::splat(0.0),
    }
}
