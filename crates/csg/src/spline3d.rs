//! Closed 3D curves of rational quadratic segments and the tube of
//! constant radius around one (`spline3d.cpp`: `splinesegment3d`,
//! `spline3d`, `splinetube`). Upstream uses the tube only in its Tcl
//! package; it is a plain [`Surface`] here, not a primitive.

use std::any::Any;
use std::cell::Cell;

use netgen_gprim::math::atan2;
use netgen_gprim::{dist, BoxSphere, Point2, Point3, Vec2, Vec3};

use crate::surface::{InSolid, Surface, SurfaceData, TangentPlane};

/// A rational quadratic segment with control points `p1, p2, p3`, the
/// middle one weighted by `1/sqrt(2)` (`splinesegment3d`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SplineSegment3d {
    /// The control points.
    pub p: [Point3; 3],
}

impl SplineSegment3d {
    /// The point at `t` in [0, 1] (`Evaluate`).
    pub fn evaluate(&self, t: f64) -> Point3 {
        let b1 = (1.0 - t) * (1.0 - t);
        let mut b2 = 2.0 * t * (1.0 - t);
        let b3 = t * t;
        b2 /= 2f64.sqrt();
        let [p1, p2, p3] = self.p;
        let x = p1[0] * b1 + p2[0] * b2 + p3[0] * b3;
        let y = p1[1] * b1 + p2[1] * b2 + p3[1] * b3;
        let z = p1[2] * b1 + p2[2] * b2 + p3[2] * b3;
        let w = b1 + b2 + b3;
        Point3::new(x / w, y / w, z / w)
    }

    /// The derivative at `t` (`EvaluateTangent`).
    pub fn evaluate_tangent(&self, t: f64) -> Vec3 {
        let b1 = (1.0 - t) * (1.0 - t);
        let mut b2 = 2.0 * t * (1.0 - t);
        let b3 = t * t;
        b2 /= 2f64.sqrt();
        let b1prime = 2.0 * t - 2.0;
        let mut b2prime = -4.0 * t + 2.0;
        let b3prime = 2.0 * t;
        b2prime /= 2f64.sqrt();
        let [p1, p2, p3] = self.p;
        let x = p1[0] * b1 + p2[0] * b2 + p3[0] * b3;
        let y = p1[1] * b1 + p2[1] * b2 + p3[1] * b3;
        let z = p1[2] * b1 + p2[2] * b2 + p3[2] * b3;
        let w = b1 + b2 + b3;
        let xprime = p1[0] * b1prime + p2[0] * b2prime + p3[0] * b3prime;
        let yprime = p1[1] * b1prime + p2[1] * b2prime + p3[1] * b3prime;
        let zprime = p1[2] * b1prime + p2[2] * b2prime + p3[2] * b3prime;
        let wprime = b1prime + b2prime + b3prime;
        Vec3::new(
            (w * xprime - x * wprime) / (w * w),
            (w * yprime - y * wprime) / (w * w),
            (w * zprime - z * wprime) / (w * w),
        )
    }
}

/// A closed curve of [`SplineSegment3d`]s, parametrized by `t` in
/// `[0, n)` (`spline3d`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Spline3d {
    segments: Vec<SplineSegment3d>,
}

impl Spline3d {
    /// No segments.
    pub fn new() -> Self {
        Self::default()
    }

    /// Appends a segment (`AddSegment`).
    pub fn add_segment(&mut self, p1: Point3, p2: Point3, p3: Point3) {
        self.segments.push(SplineSegment3d { p: [p1, p2, p3] });
    }

    /// The number of segments (`GetNumSegments`).
    pub fn num_segments(&self) -> usize {
        self.segments.len()
    }

    /// The segments.
    pub fn segments(&self) -> &[SplineSegment3d] {
        &self.segments
    }

    fn locate(&self, mut t: f64) -> (usize, f64) {
        let n = self.segments.len() as f64;
        while t < 0.0 {
            t += n;
        }
        while t >= n {
            t -= n;
        }
        let nr = 1 + t as i32;
        (nr as usize - 1, t - f64::from(nr) + 1.0)
    }

    /// The point at `t`, periodically continued (`Evaluate`).
    pub fn evaluate(&self, t: f64) -> Point3 {
        let (i, loct) = self.locate(t);
        self.segments[i].evaluate(loct)
    }

    /// The derivative at `t` (`EvaluateTangent`).
    pub fn evaluate_tangent(&self, t: f64) -> Vec3 {
        let (i, loct) = self.locate(t);
        self.segments[i].evaluate_tangent(loct)
    }

    /// Projects `p` onto the curve: the closest of the samples at steps of
    /// 0.01, bisection on the tangent, then Newton (`ProjectToSpline`).
    /// Returns the parameter.
    pub fn project_to_spline(&self, p: &mut Point3) -> f64 {
        let dt = 0.01;
        let mut mindist = 0.0;
        let mut optt = 0.0;
        let mut t: f64 = 0.0;
        while t <= self.segments.len() as f64 + dt / 2.0 {
            let hp = self.evaluate(t);
            let d = dist(&hp, p);
            if t == 0.0 || d < mindist {
                optt = t;
                mindist = d;
            }
            t += dt;
        }
        let mut tu = optt + dt;
        let mut tl = optt - dt;
        while tu - tl > 1e-2 {
            optt = 0.5 * (tu + tl);
            let hp = self.evaluate(optt);
            let tanx = self.evaluate_tangent(optt);
            if tanx * (hp - *p) > 0.0 {
                tu = optt;
            } else {
                tl = optt;
            }
        }
        optt = 0.5 * (tu + tl);
        self.project_to_spline_from(p, optt)
    }

    /// Projects `p` by Newton steps from parameter `optt` with a
    /// difference derivative (`ProjectToSpline(p, t)`).
    pub fn project_to_spline_from(&self, p: &mut Point3, mut optt: f64) -> f64 {
        let mut cnt = 1000;
        loop {
            let dt = 1e-8;
            let (tl, tu) = (optt - dt, optt + dt);
            let val = (self.evaluate(optt) - *p) * self.evaluate_tangent(optt);
            let vall = (self.evaluate(tl) - *p) * self.evaluate_tangent(tl);
            let valu = (self.evaluate(tu) - *p) * self.evaluate_tangent(tu);
            let dval = (valu - vall) / (2.0 * dt);
            optt -= val / dval;
            if val.abs() < 1e-8 && cnt > 5 {
                cnt = 5;
            }
            cnt -= 1;
            if cnt <= 0 {
                break;
            }
        }
        *p = self.evaluate(optt);
        optt
    }
}

/// The tube of radius `r` around a [`Spline3d`] (`splinetube`).
pub struct SplineTube {
    middlecurve: Spline3d,
    r: f64,
    /// `cp`, `e2x`, `e2y` of the last tangential plane
    plane: Cell<(Point3, Vec2, Vec2)>,
    data: SurfaceData,
}

impl SplineTube {
    /// The tube of radius `r` around `middlecurve`.
    pub fn new(middlecurve: Spline3d, r: f64) -> Self {
        Self {
            middlecurve,
            r,
            plane: Cell::new((Point3::splat(0.0), Vec2::new(0.0, 0.0), Vec2::new(0.0, 0.0))),
            data: SurfaceData::default(),
        }
    }

    /// Is `box` in the tube: 1 yes, 0 no, 2 maybe (`BoxInSolid`).
    pub fn box_in_solid(&self, b: &BoxSphere<3>) -> InSolid {
        let mut pc = *b.center();
        self.middlecurve.project_to_spline(&mut pc);
        let d = dist(&pc, b.center());
        if d < self.r - b.diam() / 2.0 {
            return InSolid::Inside;
        }
        if d > self.r + b.diam() / 2.0 {
            return InSolid::Outside;
        }
        InSolid::Intersect
    }

    /// The description `Print` writes.
    pub fn print(&self) -> String {
        let mut s = format!("SplineTube, {} segments, r = {}\n", self.middlecurve.num_segments(), self.r);
        for seg in self.middlecurve.segments() {
            s += &format!("{:?} - {:?} - {:?}\n", seg.p[0], seg.p[1], seg.p[2]);
        }
        s
    }
}

impl Surface for SplineTube {
    fn data(&self) -> &SurfaceData {
        &self.data
    }
    fn data_mut(&mut self) -> &mut SurfaceData {
        &mut self.data
    }
    fn as_any(&self) -> &dyn Any {
        self
    }

    /// `(rad^2 / r - r) / 2` for the distance `rad` from the curve.
    fn calc_function_value(&self, point: &Point3) -> f64 {
        let mut hcp = *point;
        self.middlecurve.project_to_spline(&mut hcp);
        let rad = dist(&hcp, point);
        0.5 * (rad * rad / self.r - self.r)
    }

    fn calc_gradient(&self, point: &Point3) -> Vec3 {
        let mut hcp = *point;
        self.middlecurve.project_to_spline(&mut hcp);
        let mut grad = *point - hcp;
        grad /= self.r;
        grad
    }

    fn hesse_norm(&self) -> f64 {
        0.5 / self.r
    }

    fn surface_point(&self) -> Point3 {
        let p = self.middlecurve.evaluate(0.0);
        let t = self.middlecurve.evaluate_tangent(0.0);
        let mut n = t.normal();
        n *= self.r;
        p + n
    }

    /// The closest point at distance `r` from the curve.
    fn project(&self, p3d: &mut Point3) {
        let mut hp = *p3d;
        self.middlecurve.project_to_spline(&mut hp);
        *p3d = hp + (self.r / dist(p3d, &hp)) * (*p3d - hp);
    }

    fn define_tangential_plane(&self, tp: &mut TangentPlane, ap1: &Point3, ap2: &Point3) {
        tp.p1 = *ap1;
        tp.p2 = *ap2;
        let mut cp = *ap1;
        let t = self.middlecurve.project_to_spline(&mut cp);
        tp.ex = *ap1 - cp;
        tp.ez = self.middlecurve.evaluate_tangent(t);
        tp.ex.normalize();
        tp.ez.normalize();
        tp.ey = tp.ez.cross(&tp.ex);
        let phi = self.r * atan2(tp.ey * (*ap2 - cp), tp.ex * (*ap2 - cp));
        let z = tp.ez * (*ap2 - cp);
        let mut e2x = Vec2::new(phi, z);
        e2x.normalize();
        let e2y = Vec2::new(-e2x[1], e2x[0]);
        self.plane.set((cp, e2x, e2y));
    }

    fn to_plane(&self, tp: &TangentPlane, p3d: &Point3, h: f64) -> (Point2, i32) {
        let (cp, e2x, e2y) = self.plane.get();
        let v = Vec2::new(self.r * atan2(tp.ey * (*p3d - cp), tp.ex * (*p3d - cp)), tp.ez * (*p3d - cp));
        let mut zone = 0;
        if v[0] > self.r * 2.0 {
            zone = 1;
        }
        if v[0] < self.r * 2.0 {
            zone = 2;
        }
        (Point2::new((v * e2x) / h, (v * e2y) / h), zone)
    }

    fn from_plane(&self, tp: &TangentPlane, pplane: &Point2, h: f64) -> Point3 {
        let (_, e2x, e2y) = self.plane.get();
        let v0 = pplane[0] * h * e2x[0] + pplane[1] * h * e2y[0];
        let v1 = pplane[0] * h * e2x[1] + pplane[1] * h * e2y[1];
        let mut p3d = tp.p1 + v0 * tp.ey + v1 * tp.ez;
        self.project(&mut p3d);
        p3d
    }
}
