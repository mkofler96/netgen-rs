//! What the BREP and IGES readers share: rigid (or similarity) placements
//! of record curves and surfaces, faces added to solidcore's assembly stage
//! with their sides, the kernel's pcurve fitting for uses without a closed
//! form, and sewing loose faces into solids.

// NaN-safe comparisons are written negated on purpose
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use solidcore_ops::pcurve::{EdgeUse, TrimFace, Trims};
use solidcore_record::brep::{Brep, Curve, Curve2, Frame, Surface};
use solidcore_step::assembly::{Assembly, Bound, SweptSurface};

/// Results with a reason.
pub(crate) type R<T> = Result<T, String>;

/// Makes the pcurves that have no closed form with solidcore's fitting
/// (`solidcore_ops::pcurve::pcurves_within`), keeping the given ones.
pub(crate) struct FitTrims;

impl Trims for FitTrims {
    fn trims(&self, face: &TrimFace<'_>) -> Result<Vec<Vec<Curve2>>, String> {
        let surface = face.nurbs.unwrap_or(face.surface);
        let mut loops = Vec::with_capacity(face.loops.len());
        for l in &face.loops {
            let mut uses = Vec::with_capacity(l.len());
            for u in l {
                let e = face.edges.get(u.edge as usize).ok_or("edge reference")?;
                uses.push(EdgeUse {
                    edge: u.edge,
                    curve: e.nurbs.unwrap_or(e.curve),
                    interval: e.interval,
                    forward: u.forward,
                    tolerance: e.tolerance,
                    given: u.pcurve.as_ref(),
                });
            }
            loops.push(uses);
        }
        match solidcore_ops::pcurve::pcurves_within(surface, &loops, face.tolerance, Some(face.domain)) {
            Ok(pc) => Ok(pc),
            // no exact pcurve (an edge's spline on a spline surface): fit one, as
            // OpenCascade approximates the pcurves it cannot make exactly
            Err(exact) => fit_face(face, surface).map_err(|e| format!("{exact}; fitting: {e}")),
        }
    }
}

/// The pcurves of a face's uses, the given ones kept and the others fitted
/// (`fit_use`), each loop continuous across the surface's periods.
fn fit_face(face: &TrimFace<'_>, surface: &Surface) -> R<Vec<Vec<Curve2>>> {
    let ks = solidcore_convert::surface(surface).map_err(|e| format!("surface: {e:?}"))?;
    let se = solidcore::eval::SurfaceEval::new(&ks).map_err(|e| format!("surface: {e}"))?;
    let period = se.domain().period;
    let mut out = Vec::with_capacity(face.loops.len());
    for l in &face.loops {
        let mut prev_end: Option<[f64; 2]> = None;
        let mut pcs = Vec::with_capacity(l.len());
        for u in l {
            let e = face.edges.get(u.edge as usize).ok_or("edge reference")?;
            // the file's edge tolerances can be far below any mesh size; a fit within
            // 1e-5 mm keeps the pcurves small (the record caps a body's size)
            let tol = face.tolerance.max(e.tolerance).max(1e-3);
            let mut pts = match &u.pcurve {
                Some(pc) => {
                    pcs.push(pc.clone());
                    prev_end = pcurve_end(pc, u.forward);
                    continue;
                }
                None => fit_use(e.nurbs.unwrap_or(e.curve), e.interval, &se, tol)?,
            };
            // continuous with the loop so far, else inside the face's box
            let start = if u.forward { 0 } else { pts.len() - 1 };
            let reference = prev_end.unwrap_or([
                0.5 * (face.domain[0][0] + face.domain[0][1]),
                0.5 * (face.domain[1][0] + face.domain[1][1]),
            ]);
            let shift = [0, 1].map(|k| match period[k] {
                Some(p) if p > 0.0 => ((reference[k] - pts[start].1[k]) / p).round() * p,
                _ => 0.0,
            });
            for (_, uv, _) in &mut pts {
                uv[0] += shift[0];
                uv[1] += shift[1];
            }
            prev_end = Some(pts[if u.forward { pts.len() - 1 } else { 0 }].1);
            // the Hermite pieces as cubic Bezier segments of one spline
            let n = pts.len() - 1;
            let mut knots = Vec::with_capacity(3 * n + 5);
            let mut points = Vec::with_capacity(3 * n + 1);
            knots.extend([pts[0].0; 4]);
            points.push(pts[0].1);
            for i in 0..n {
                let (a, b) = (&pts[i], &pts[i + 1]);
                let h = (b.0 - a.0) / 3.0;
                points.push([a.1[0] + h * a.2[0], a.1[1] + h * a.2[1]]);
                points.push([b.1[0] - h * b.2[0], b.1[1] - h * b.2[1]]);
                points.push(b.1);
                knots.extend(if i + 1 < n { [b.0; 3].to_vec() } else { [b.0; 4].to_vec() });
            }
            if let Some(bad) = points.iter().find(|q| q.iter().any(|x| !x.is_finite() || x.abs() > 1e12)) {
                return Err(format!(
                    "fitted pcurve of edge {} has the point {bad:?} (samples {:?} .. {:?})",
                    u.edge,
                    pts.first().map(|q| (q.0, q.1, q.2)),
                    pts.last().map(|q| (q.0, q.1, q.2))
                ));
            }
            pcs.push(Curve2::Spline { knots, points });
        }
        out.push(pcs);
    }
    Ok(out)
}

/// The end of a given pcurve where the loop leaves it.
fn pcurve_end(pc: &Curve2, forward: bool) -> Option<[f64; 2]> {
    let [a, b] = pc.interval()?;
    solidcore_convert::curve2(pc).evaluator()?.eval(if forward { b } else { a })
}

/// A sample of a fitted pcurve: curve parameter, surface parameters and
/// their derivative by the curve parameter.
type Sample = (f64, [f64; 2], [f64; 2]);

/// The cubic Hermite piece between two samples at `s` in `[0, 1]`.
fn hermite(a: &Sample, b: &Sample, s: f64) -> [f64; 2] {
    let h = b.0 - a.0;
    let (h00, h10, h01, h11) =
        (2. * s * s * s - 3. * s * s + 1., s * s * s - 2. * s * s + s, -2. * s * s * s + 3. * s * s, s * s * s - s * s);
    [0, 1].map(|k| h00 * a.1[k] + h10 * h * a.2[k] + h01 * b.1[k] + h11 * h * b.2[k])
}

/// Samples of the edge's curve on `interval`, their surface parameters
/// (unwrapped along the edge) and the parameters' derivatives, refined
/// until the cubic Hermite pieces between them lift within `tol` of the
/// curve.
fn fit_use(curve: &Curve, interval: [f64; 2], se: &solidcore::eval::SurfaceEval, tol: f64) -> R<Vec<Sample>> {
    let kc = solidcore_convert::curve(curve).map_err(|e| format!("curve: {e:?}"))?;
    let ce = solidcore::eval::CurveEval::new(&kc).map_err(|e| format!("curve: {e}"))?;
    let dom = se.domain();
    let period = dom.period;
    let [t0, t1] = interval;
    let sample = |t: f64, near: Option<[f64; 2]>| -> R<Sample> {
        let (p, dp) = ce.derivs(t).ok_or("curve point")?;
        let dist = |uv: [f64; 2]| se.point(uv).map_or(f64::INFINITY, |q| (q - p).length());
        let mut uv = se.project(p, near, f64::INFINITY).ok_or("projection onto the surface")?;
        // a start from the neighbour can end on the wrong sheet: take the
        // global search's answer where it is nearer
        if near.is_some() && dist(uv) > tol {
            if let Some(g) = se.project(p, None, f64::INFINITY) {
                if dist(g) < dist(uv) {
                    uv = g;
                }
            }
        }
        if let Some(n) = near {
            for k in 0..2 {
                if let Some(per) = period[k].filter(|&p| p > 0.0) {
                    uv[k] += ((n[k] - uv[k]) / per).round() * per;
                }
            }
        }
        // d(uv)/dt from the surface's tangents: the least squares solution
        // of su du + sv dv = dp
        let duv = match se.derivs(uv[0], uv[1]) {
            Some((_, su, sv)) => {
                let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let (r, q) = (su.dot(dp), sv.dot(dp));
                let det = a * c - b * b;
                // at a pole or a degenerate point the tangents are parallel:
                // no derivative, the error check refines there instead
                let d = [(c * r - b * q) / det, (a * q - b * r) / det];
                if det > 1e-10 * a * c && d.iter().all(|x| x.is_finite()) {
                    d
                } else {
                    [0.0, 0.0]
                }
            }
            None => [0.0, 0.0],
        };
        // near a pole the exact derivative runs off to infinity: there, a
        // difference quotient over a short step serves the Hermite piece
        let limit = [0, 1].map(|k| {
            let span = match (dom.range[k], dom.period[k]) {
                (Some((a, b)), _) => b - a,
                (None, Some(p)) => p,
                _ => 1.0,
            };
            100.0 * span / (t1 - t0).abs().max(1e-300)
        });
        let duv = if (0..2).all(|k| duv[k].abs() <= limit[k]) {
            duv
        } else {
            let h = 1e-4 * (t1 - t0);
            let (ta, tb) = if t + h <= t1.max(t0) && t + h >= t1.min(t0) { (t, t + h) } else { (t - h, t) };
            let pa = ce.point(ta).and_then(|q| se.project(q, Some(uv), f64::INFINITY));
            let pb = ce.point(tb).and_then(|q| se.project(q, Some(uv), f64::INFINITY));
            match (pa, pb) {
                (Some(a), Some(b)) => [0, 1].map(|k| {
                    let mut d = b[k] - a[k];
                    if let Some(per) = period[k].filter(|&p| p > 0.0) {
                        d -= (d / per).round() * per;
                    }
                    (d / (tb - ta)).clamp(-limit[k], limit[k])
                }),
                _ => [0.0, 0.0],
            }
        };
        Ok((t, uv, duv))
    };
    let off = |t: f64, uv: [f64; 2]| -> f64 {
        match (ce.point(t), se.point(uv)) {
            (Some(a), Some(b)) => (a - b).length(),
            _ => f64::INFINITY,
        }
    };
    let n0 = 4;
    let mut pts: Vec<Sample> = Vec::with_capacity(64);
    let mut near = None;
    for i in 0..=n0 {
        let t = t0 + (t1 - t0) * i as f64 / n0 as f64;
        let smp = sample(t, near)?;
        near = Some(smp.1);
        pts.push(smp);
    }
    // bisect the pieces whose middle or quarter points lift too far from the curve;
    // a spline holds 4096 control points, 3 per piece
    for _ in 0..16 {
        let mut refined = Vec::with_capacity(2 * pts.len());
        let mut changed = false;
        for w in pts.windows(2) {
            refined.push(w[0]);
            let bad = [0.25, 0.5, 0.75]
                .iter()
                .any(|&f| off(w[0].0 + f * (w[1].0 - w[0].0), hermite(&w[0], &w[1], f)) > 0.5 * tol);
            if bad && refined.len() + pts.len() < 1300 {
                refined.push(sample(0.5 * (w[0].0 + w[1].0), Some(w[0].1))?);
                changed = true;
            }
        }
        refined.push(*pts.last().ok_or("no samples")?);
        pts = refined;
        if !changed {
            break;
        }
    }
    Ok(pts)
}

/// An affine map `p -> m p + t`, `m[row][col]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Affine {
    pub m: [[f64; 3]; 3],
    pub t: [f64; 3],
}

impl Default for Affine {
    fn default() -> Self {
        Self::IDENTITY
    }
}

pub(crate) fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub(crate) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// `a` of unit length; an error for a zero vector.
pub(crate) fn unit(a: [f64; 3]) -> R<[f64; 3]> {
    let l = norm(a);
    if l > 1e-300 && l.is_finite() {
        Ok(scale(a, 1.0 / l))
    } else {
        Err("a direction of no length".into())
    }
}

/// A right-handed orthonormal frame from an x direction and a direction in
/// the xy plane (`y` made orthogonal to `x`).
pub(crate) fn frame(origin: [f64; 3], x: [f64; 3], y: [f64; 3]) -> R<Frame> {
    let x = unit(x)?;
    let y = unit(sub(y, scale(x, dot(x, y))))?;
    Ok(Frame { origin, x_axis: x, y_axis: y })
}

/// Some unit vector orthogonal to `n`.
pub(crate) fn orthogonal(n: [f64; 3]) -> [f64; 3] {
    let a = if n[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let v = sub(a, scale(n, dot(a, n)));
    unit(v).unwrap_or([0.0, 0.0, 1.0])
}

impl Affine {
    pub const IDENTITY: Affine = Affine { m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [0.0; 3] };

    pub fn is_identity(&self) -> bool {
        *self == Self::IDENTITY
    }

    /// `self ∘ o`: `o` first.
    pub fn then_after(&self, o: &Affine) -> Affine {
        let mut m = [[0.0; 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = (0..3).map(|k| self.m[i][k] * o.m[k][j]).sum();
            }
        }
        Affine { m, t: self.point(o.t) }
    }

    pub fn point(&self, p: [f64; 3]) -> [f64; 3] {
        add(self.vector(p), self.t)
    }

    pub fn vector(&self, v: [f64; 3]) -> [f64; 3] {
        [dot(self.m[0], v), dot(self.m[1], v), dot(self.m[2], v)]
    }

    pub fn det(&self) -> f64 {
        dot(self.m[0], cross(self.m[1], self.m[2]))
    }

    /// The inverse map; an error for a singular one.
    pub fn inverse(&self) -> R<Affine> {
        let d = self.det();
        if !(d.abs() > 1e-300) || !d.is_finite() {
            return Err("a singular transformation".into());
        }
        let a = &self.m;
        let mut m = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let (i1, i2) = ((j + 1) % 3, (j + 2) % 3);
                let (j1, j2) = ((i + 1) % 3, (i + 2) % 3);
                m[i][j] = (a[i1][j1] * a[i2][j2] - a[i1][j2] * a[i2][j1]) / d;
            }
        }
        let inv = Affine { m, t: [0.0; 3] };
        let t = inv.vector(self.t);
        Ok(Affine { m, t: scale(t, -1.0) })
    }

    /// `self` applied `n` times (the inverse's for negative `n`).
    pub fn powered(&self, n: i64) -> R<Affine> {
        let base = if n < 0 { self.inverse()? } else { *self };
        let mut out = Self::IDENTITY;
        for _ in 0..n.unsigned_abs().min(1024) {
            out = base.then_after(&out);
        }
        Ok(out)
    }

    /// The map's scale, when it is a rotation (or reflection) times a
    /// positive scale; else an error.
    pub fn similarity(&self) -> R<f64> {
        let cols: Vec<[f64; 3]> = (0..3).map(|j| [self.m[0][j], self.m[1][j], self.m[2][j]]).collect();
        let s = norm(cols[0]);
        let ok = s > 1e-300
            && cols.iter().all(|c| (norm(*c) - s).abs() <= 1e-9 * s)
            && dot(cols[0], cols[1]).abs() <= 1e-9 * s * s
            && dot(cols[0], cols[2]).abs() <= 1e-9 * s * s
            && dot(cols[1], cols[2]).abs() <= 1e-9 * s * s;
        if ok {
            Ok(s)
        } else {
            Err("not supported: a transformation that is not a rotation, translation and uniform scaling".into())
        }
    }

    fn frame(&self, f: &Frame) -> R<Frame> {
        frame(self.point(f.origin), self.vector(f.x_axis), self.vector(f.y_axis))
    }

    /// A record curve placed by the map.
    pub fn curve(&self, c: &Curve) -> R<Curve> {
        if self.is_identity() {
            return Ok(c.clone());
        }
        let s = self.similarity()?;
        Ok(match c {
            Curve::Line { start, end } => Curve::Line { start: self.point(*start), end: self.point(*end) },
            Curve::Circle { frame, radius } => Curve::Circle { frame: self.frame(frame)?, radius: radius * s },
            Curve::Ellipse { frame, radii } => {
                Curve::Ellipse { frame: self.frame(frame)?, radii: [radii[0] * s, radii[1] * s] }
            }
            Curve::Polyline { points } => Curve::Polyline { points: points.iter().map(|p| self.point(*p)).collect() },
            Curve::Spline { knots, points } => {
                Curve::Spline { knots: knots.clone(), points: points.iter().map(|p| self.point(*p)).collect() }
            }
            Curve::RationalSpline { knots, homogeneous } => Curve::RationalSpline {
                knots: knots.clone(),
                homogeneous: homogeneous.iter().map(|h| self.homogeneous(h)).collect(),
            },
            Curve::SurfaceIntersection { .. } => return Err("not supported: a placed intersection curve".into()),
        })
    }

    fn homogeneous(&self, h: &[f64; 4]) -> [f64; 4] {
        let v = self.vector([h[0], h[1], h[2]]);
        [v[0] + self.t[0] * h[3], v[1] + self.t[1] * h[3], v[2] + self.t[2] * h[3], h[3]]
    }

    /// A face's surface placed by the map, with how the face's bounds and
    /// side change relative to the new surface's natural normal
    /// ([`Placed`]).
    pub fn surface(&self, s: &FaceSurface) -> R<(FaceSurface, Placed)> {
        if self.is_identity() {
            return Ok((s.clone(), Placed::default()));
        }
        let sc = self.similarity()?;
        let mirror = self.det() < 0.0;
        // natural normals that are the cross product of the parameter
        // derivatives of mapped points turn over in a mirror; those of the
        // frame-based surfaces stay outward
        let (out, normal_turned) = match s {
            FaceSurface::Record(r) => {
                let (r, turned) = match r {
                    Surface::Plane { origin, u_axis, v_axis } => (
                        Surface::Plane {
                            origin: self.point(*origin),
                            u_axis: self.vector(*u_axis),
                            v_axis: self.vector(*v_axis),
                        },
                        mirror,
                    ),
                    Surface::PlaneThrough { origin, u_point, v_point } => (
                        Surface::PlaneThrough {
                            origin: self.point(*origin),
                            u_point: self.point(*u_point),
                            v_point: self.point(*v_point),
                        },
                        mirror,
                    ),
                    Surface::Cylinder { frame, radius } => {
                        (Surface::Cylinder { frame: self.frame(frame)?, radius: radius * sc }, false)
                    }
                    Surface::Sphere { frame, radius } => {
                        (Surface::Sphere { frame: self.frame(frame)?, radius: radius * sc }, false)
                    }
                    Surface::Cone { frame, radius_at_origin, half_angle } => (
                        Surface::Cone {
                            frame: self.frame(frame)?,
                            radius_at_origin: radius_at_origin * sc,
                            half_angle: if mirror { -half_angle } else { *half_angle },
                        },
                        false,
                    ),
                    Surface::Torus { frame, major_radius, minor_radius, tube_start } => (
                        Surface::Torus {
                            frame: self.frame(frame)?,
                            major_radius: major_radius * sc,
                            minor_radius: minor_radius * sc,
                            tube_start: if mirror { -tube_start } else { *tube_start },
                        },
                        false,
                    ),
                    Surface::Spline { u_knots, v_knots, points } => (
                        Surface::Spline {
                            u_knots: u_knots.clone(),
                            v_knots: v_knots.clone(),
                            points: points.iter().map(|r| r.iter().map(|p| self.point(*p)).collect()).collect(),
                        },
                        mirror,
                    ),
                    Surface::RationalSpline { u_knots, v_knots, homogeneous } => (
                        Surface::RationalSpline {
                            u_knots: u_knots.clone(),
                            v_knots: v_knots.clone(),
                            homogeneous: homogeneous
                                .iter()
                                .map(|r| r.iter().map(|h| self.homogeneous(h)).collect())
                                .collect(),
                        },
                        mirror,
                    ),
                    _ => return Err("not supported: a placed procedural surface".into()),
                };
                (FaceSurface::Record(r), turned)
            }
            FaceSurface::Swept(d) => {
                let (d, turned) = match d {
                    SweptSurface::LinearSweep { profile, direction } => (
                        SweptSurface::LinearSweep { profile: self.curve(profile)?, direction: self.vector(*direction) },
                        mirror,
                    ),
                    SweptSurface::Revolution { profile, origin, axis } => (
                        SweptSurface::Revolution {
                            profile: self.curve(profile)?,
                            origin: self.point(*origin),
                            axis: self.vector(*axis),
                        },
                        false,
                    ),
                    SweptSurface::Cone { frame, radius, half_angle } => (
                        SweptSurface::Cone {
                            frame: self.frame(frame)?,
                            radius: radius * sc,
                            half_angle: if mirror { -half_angle } else { *half_angle },
                        },
                        false,
                    ),
                };
                (FaceSurface::Swept(d), turned)
            }
        };
        // a mirror turns every loop about the mapped normal
        Ok((out, Placed { side_turned: normal_turned, bounds_reversed: normal_turned != mirror }))
    }
}

/// How a placement changes a face relative to its surface's natural
/// normal: whether the face's side turns over and whether its bounds run
/// the other way round.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Placed {
    pub side_turned: bool,
    pub bounds_reversed: bool,
}

/// A face's surface: a record surface, or one whose record form the
/// assembly makes for the face ([`Assembly::swept_surface`]).
#[derive(Clone, Debug)]
pub(crate) enum FaceSurface {
    Record(Surface),
    Swept(SweptSurface),
}

/// A face read from a file, ready for the assembly.
pub(crate) struct FaceIn {
    pub origin: u64,
    pub surface: FaceSurface,
    /// The record surface's natural normal is opposite the file's.
    pub flipped: bool,
    /// Bounds relative to the file surface's natural normal.
    pub bounds: Vec<Bound>,
    pub outer: Option<usize>,
    /// The face's side is the file surface's natural normal.
    pub side: bool,
    /// The file's pcurves of each edge bound's uses, on the record
    /// surface's own parameters (only taken for spline and plane faces).
    pub pcurves: Option<Vec<Vec<Option<Curve2>>>>,
}

fn reverse_bound(b: &mut Bound) {
    if let Bound::Edges(uses) = b {
        uses.reverse();
        for u in uses.iter_mut() {
            u.1 = !u.1;
        }
    }
}

/// Adds `face` placed by `place` to the assembly; its index and side.
pub(crate) fn add_face(asm: &mut Assembly<'_>, face: FaceIn, place: &Affine) -> R<(u32, bool)> {
    let FaceIn { origin, surface, flipped, mut bounds, outer, side, mut pcurves } = face;
    let (surface, placed) = place.surface(&surface)?;
    let (surface, turned) = match surface {
        FaceSurface::Record(s) => (s, false),
        FaceSurface::Swept(d) => {
            pcurves = None;
            asm.swept_surface(&d, &bounds).map_err(|m| format!("face #{origin}: {m}"))?
        }
    };
    if !matches!(surface, Surface::Plane { .. } | Surface::Spline { .. } | Surface::RationalSpline { .. }) {
        pcurves = None;
    }
    let reverse = flipped ^ turned ^ placed.bounds_reversed;
    let side = side ^ flipped ^ turned ^ placed.side_turned;
    if reverse {
        for b in &mut bounds {
            reverse_bound(b);
        }
        if let Some(p) = &mut pcurves {
            for l in p.iter_mut() {
                l.reverse();
            }
        }
    }
    let f = match pcurves {
        Some(p) if p.iter().flatten().any(Option::is_some) => {
            asm.add_face_with_pcurves(origin, surface, bounds, outer, side, p)?
        }
        _ => asm.add_face(origin, surface, bounds, outer, side)?,
    };
    Ok((f, side))
}

/// The record's faces of shells that bound no region are sewn with each
/// other into one body where they meet within `tolerance`; the sewn record
/// if that closed, else the records as they are.
pub(crate) fn sew_open(records: Vec<Brep>, tolerance: f64) -> (Vec<Brep>, Option<String>) {
    use solidcore_ops::body::Body;
    if records.is_empty() {
        return (records, None);
    }
    let bodies: Result<Vec<Body>, String> =
        records.iter().map(|r| Body::from_record(r, false).map(|b| b.0).map_err(|e| format!("{e:?}"))).collect();
    let bodies = match bodies {
        Ok(b) => b,
        Err(e) => return (records, Some(format!("sewing: {e}"))),
    };
    let refs: Vec<&Body> = bodies.iter().collect();
    match solidcore_ops::stitch::sew(&refs, tolerance) {
        Ok(sewn) if sewn.closed => match sewn.body.to_record() {
            Ok((rec, _)) => (vec![rec], None),
            Err(e) => (records, Some(format!("sewing: {e:?}"))),
        },
        Ok(sewn) => (records, Some(format!("sewing left {} edges open", sewn.open_edges.len()))),
        Err(e) => (records, Some(format!("sewing: {e:?}"))),
    }
}

/// Whether a record has material: a bounded region that is not a void.
pub(crate) fn has_solid(rec: &Brep) -> bool {
    rec.regions.iter().skip(1).any(|r| !r.void)
}

/// The surface's tolerance clamped to what the assembly takes.
pub(crate) fn clamp_tolerance(t: f64) -> f64 {
    use solidcore_step::topology::{MAX_FIT_TOLERANCE, MIN_TOLERANCE};
    if t.is_finite() {
        t.clamp(MIN_TOLERANCE, MAX_FIT_TOLERANCE)
    } else {
        MIN_TOLERANCE
    }
}

/// Flat knots of a B-spline from distinct knots and multiplicities; for a
/// periodic one (OpenCascade's convention), with the poles wrapped, the
/// equivalent unclamped spline, which `spline_curve` clamps.
pub(crate) fn flat_knots<T: Clone>(
    degree: usize,
    knots: &[f64],
    mults: &[usize],
    periodic: bool,
    poles: Vec<T>,
) -> R<(Vec<f64>, Vec<T>)> {
    if knots.len() != mults.len() || knots.len() < 2 {
        return Err("B-spline knots and multiplicities differ in number".into());
    }
    if mults.iter().any(|&m| m == 0 || m > degree + 1) || degree == 0 || degree > 25 {
        return Err("a B-spline knot multiplicity or degree out of range".into());
    }
    if !periodic {
        let flat: Vec<f64> = knots.iter().zip(mults).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect();
        if flat.len() != poles.len() + degree + 1 {
            return Err(format!("a B-spline of {} poles with {} knots", poles.len(), flat.len()));
        }
        return Ok((flat, poles));
    }
    let n = poles.len();
    let last = knots.len() - 1;
    let inner: usize = mults[..last].iter().sum();
    if inner != n || n == 0 {
        return Err(format!("a periodic B-spline of {n} poles with {inner} knots in a period"));
    }
    let period = knots[last] - knots[0];
    let extra = degree + 1 - mults[0];
    // one period of flat knots without the last knot's copies
    let base: Vec<f64> =
        knots[..last].iter().zip(&mults[..last]).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect();
    let at = |j: i64| -> f64 {
        let nn = n as i64;
        let q = j.div_euclid(nn);
        base[j.rem_euclid(nn) as usize] + q as f64 * period
    };
    // the flat sequence: `extra` knots before the first knot's copies, the
    // knots with their multiplicities, and `extra` after
    let start = -(extra as i64);
    let total = n + 2 * degree + 1;
    let flat: Vec<f64> = (0..total as i64).map(|i| at(start + i)).collect();
    let mut wrapped = poles.clone();
    for i in 0..degree {
        wrapped.push(poles[i % n].clone());
    }
    Ok((flat, wrapped))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A periodic rational circle as OpenCascade writes one (eight poles,
    /// knots 0..4 of multiplicity 2) is the unit circle from (1, 0).
    #[test]
    fn periodic_spline_is_unwrapped() {
        let w = 0.5f64.sqrt();
        let poles = vec![
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
        ];
        let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w];
        let knots = [0.0, 1.0, 2.0, 3.0, 4.0];
        let mults = [2, 2, 2, 2, 2];
        let (flat, p) = flat_knots(2, &knots, &mults, true, poles).expect("knots");
        let (_, wt) = flat_knots(2, &knots, &mults, true, weights).expect("weights");
        let c = solidcore_step::assembly::spline_curve(2, flat, &p, Some(&wt)).expect("curve");
        let k = solidcore_convert::curve(&c).expect("kernel curve");
        let e = solidcore::eval::CurveEval::new(&k).expect("eval");
        for (t, want) in
            [(0.0, [1.0, 0.0]), (1.0, [0.0, 1.0]), (2.0, [-1.0, 0.0]), (3.0, [0.0, -1.0]), (4.0, [1.0, 0.0])]
        {
            let q = e.point(t).expect("point");
            assert!((q.x - want[0]).abs() < 1e-12 && (q.y - want[1]).abs() < 1e-12, "t = {t}: {q:?}");
        }
        let q = e.point(0.5).expect("point");
        assert!(((q.x * q.x + q.y * q.y).sqrt() - 1.0).abs() < 1e-12, "{q:?}");
    }

    #[test]
    fn affine_inverse_and_powers() {
        let a = Affine { m: [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], t: [1.0, 2.0, 3.0] };
        let i = a.inverse().expect("inverse");
        let p = i.point(a.point([0.3, -0.7, 2.0]));
        assert!(norm(sub(p, [0.3, -0.7, 2.0])) < 1e-12);
        let a4 = a.powered(4).expect("power");
        assert!(norm(sub(a4.vector([1.0, 0.0, 0.0]), [1.0, 0.0, 0.0])) < 1e-12);
        assert!(norm(sub(a.powered(-1).expect("power").point([5.0, 5.0, 5.0]), i.point([5.0, 5.0, 5.0]))) < 1e-12);
        assert_eq!(a.similarity().expect("rigid"), 1.0);
    }
}
