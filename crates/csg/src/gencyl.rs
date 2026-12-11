//! Generalized cylinders over explicit 2D curves (`gencyl.cpp`,
//! `curve2d.cpp`, `explicitcurve2d.cpp`, `bspline2d.cpp`). Upstream's parser
//! knows the `tube` and `gencyl` keywords but never builds these surfaces
//! (both give "unknown primary", here too); they are library surfaces.

use std::any::Any;

use netgen_gprim::{dist, BoxSphere, Mat, Point2, Point3, Vec2, Vec3};

use crate::surface::{InSolid, Surface, SurfaceData};

/// A 2D curve (`Curve2d`).
pub trait Curve2d {
    /// Projects `p` onto the curve (`Project`).
    fn project(&self, p: &mut Point2);
    /// The unit normal at `p` (`NormalVector`).
    fn normal_vector(&self, p: &Point2) -> Vec2;
}

/// A circle (`CircleCurve2d`).
#[derive(Clone, Copy, Debug)]
pub struct CircleCurve2d {
    center: Point2,
    rad: f64,
}

impl CircleCurve2d {
    /// A circle around `center` with radius `rad`.
    pub fn new(center: Point2, rad: f64) -> Self {
        Self { center, rad }
    }
}

impl Curve2d for CircleCurve2d {
    fn project(&self, p: &mut Point2) {
        let mut v = *p - self.center;
        v *= self.rad / v.length();
        *p = self.center + v;
    }
    fn normal_vector(&self, p: &Point2) -> Vec2 {
        let mut n = *p - self.center;
        let l = n.length();
        n /= l;
        n
    }
}

/// The curve `cxx x^2 + cyy y^2 + cxy x y + cx x + cy y + c = 0`
/// (`QuadraticCurve2d`).
#[derive(Clone, Copy, Debug, Default)]
pub struct QuadraticCurve2d {
    /// Coefficients `cxx, cyy, cxy, cx, cy, c`.
    pub coeffs: [f64; 6],
}

impl QuadraticCurve2d {
    /// `Read`: the six coefficients from whitespace-separated text.
    ///
    /// # Errors
    ///
    /// If a coefficient is missing or not a number.
    pub fn read(text: &str) -> Result<Self, std::num::ParseFloatError> {
        let mut c = [0.0; 6];
        let mut it = text.split_whitespace();
        for v in &mut c {
            *v = it.next().unwrap_or("").parse()?;
        }
        Ok(Self { coeffs: c })
    }
}

impl Curve2d for QuadraticCurve2d {
    /// Newton steps until `|f| <= 1e-8`, at most 20.
    fn project(&self, p: &mut Point2) {
        let [cxx, cyy, cxy, cx, cy, c] = self.coeffs;
        let (mut x, mut y) = (p[0], p[1]);
        let mut its = 0;
        loop {
            let f = cxx * x * x + cyy * y * y + cxy * x * y + cx * x + cy * y + c;
            let gradx = 2. * cxx * x + cxy * y + cx;
            let grady = 2. * cyy * y + cxy * x + cy;
            let grad2 = gradx * gradx + grady * grady;
            x -= f * gradx / grad2;
            y -= f * grady / grad2;
            its += 1;
            if !(f.abs() > 1e-8 && its < 20) {
                break;
            }
        }
        p[0] = x;
        p[1] = y;
    }
    fn normal_vector(&self, p: &Point2) -> Vec2 {
        let [cxx, cyy, cxy, cx, cy, _] = self.coeffs;
        let mut n = Vec2::from([2. * cxx * p[0] + cxy * p[1] + cx, 2. * cyy * p[1] + cxy * p[0] + cy]);
        n.normalize();
        n
    }
}

/// A parametrized 2D curve (`ExplicitCurve2d`).
pub trait ExplicitCurve2d {
    /// The parameter of the closest point (`ProjectParam`).
    fn project_param(&self, p: &Point2) -> f64;
    /// `MinParam`
    fn min_param(&self) -> f64;
    /// `MaxParam`
    fn max_param(&self) -> f64;
    /// `Eval`
    fn eval(&self, t: f64) -> Point2;
    /// `EvalPrime`
    fn eval_prime(&self, t: f64) -> Vec2;
    /// `EvalPrimePrime`
    fn eval_prime_prime(&self, t: f64) -> Vec2;
    /// Is the section of `t` active? (`SectionUsed`)
    fn section_used(&self, _t: f64) -> bool {
        true
    }
    /// Deactivates sections far from `p` (`Reduce`).
    fn reduce(&mut self, _p: &Point2, _rad: f64) {}
    /// Undoes the last [`ExplicitCurve2d::reduce`] (`UnReduce`).
    fn unreduce(&mut self) {}

    /// `Project`: to the point at the projected parameter.
    fn project(&self, p: &mut Point2) {
        let t = self.project_param(p);
        *p = self.eval(t);
    }

    /// `NumericalProjectParam`: regula falsi on the tangent condition in
    /// `[lb, ub]`, 0 if it does not bracket.
    fn numerical_project_param(&self, p: &Point2, mut lb: f64, mut ub: f64) -> f64 {
        let mut t = -1.0;
        let mut tan = self.eval_prime(lb);
        let mut cp = self.eval(lb);
        let mut fl = tan * (cp - *p);
        if fl > 0.0 {
            return 0.0;
        }
        tan = self.eval_prime(ub);
        cp = self.eval(ub);
        let mut fu = tan * (cp - *p);
        if fu < 0.0 {
            return 0.0;
        }
        while ub - lb > 1e-12 && fu - fl > 1e-12 {
            t = (lb * fu - ub * fl) / (fu - fl);
            if t > 0.9 * ub + 0.1 * lb {
                t = 0.9 * ub + 0.1 * lb;
            }
            if t < 0.1 * ub + 0.9 * lb {
                t = 0.1 * ub + 0.9 * lb;
            }
            tan = self.eval_prime(t);
            cp = self.eval(t);
            let f = tan * (cp - *p);
            if f >= 0.0 {
                ub = t;
                fu = f;
            } else {
                lb = t;
                fl = f;
            }
        }
        t
    }

    /// The unit normal at `t`, the tangent turned clockwise (`Normal`).
    fn normal(&self, t: f64) -> Vec2 {
        let mut tan = self.eval_prime(t);
        tan.normalize();
        Vec2::from([tan[1], -tan[0]])
    }

    /// `NormalVector`: the normal at the projected parameter.
    fn normal_vector(&self, p: &Point2) -> Vec2 {
        self.normal(self.project_param(p))
    }

    /// The center of the osculating circle at `t` (`CurvCircle`).
    fn curv_circle(&self, t: f64) -> Point2 {
        let cp = self.eval(t);
        let tan = self.eval_prime(t);
        let n = self.normal(t);
        let curv = self.eval_prime_prime(t);
        let den = n * curv;
        if den.abs() < 1e-12 {
            return cp + 1e12 * n;
        }
        cp + (tan.length2() / den) * n
    }

    /// The largest curvature at 1001 samples of the active sections
    /// (`MaxCurvature`).
    fn max_curvature(&self) -> f64 {
        let mut maxcurv = 0.0f64;
        let (tmin, tmax) = (self.min_param(), self.max_param());
        let dt = (tmax - tmin) / 1000.;
        let mut t = tmin;
        while t <= tmax + dt {
            if self.section_used(t) {
                let tan = self.eval_prime(t);
                let curv = ((self.normal(t) * self.eval_prime_prime(t)) / tan.length2()).abs();
                if curv > maxcurv {
                    maxcurv = curv;
                }
            }
            t += dt;
        }
        maxcurv
    }

    /// The largest curvature at the samples within `rad` of `p`
    /// (`MaxCurvatureLoc`).
    fn max_curvature_loc(&self, p: &Point2, rad: f64) -> f64 {
        let mut maxcurv = 0.0f64;
        let (tmin, tmax) = (self.min_param(), self.max_param());
        let dt = (tmax - tmin) / 1000.;
        let mut t = tmin;
        while t <= tmax + dt {
            if dist(&self.eval(t), p) < rad {
                let tan = self.eval_prime(t);
                let curv = ((self.normal(t) * self.eval_prime_prime(t)) / tan.length2()).abs();
                if curv > maxcurv {
                    maxcurv = curv;
                }
            }
            t += dt;
        }
        maxcurv
    }
}

/// A closed uniform quadratic B-spline (`BSplineCurve2d`).
#[derive(Clone, Debug, Default)]
pub struct BSplineCurve2d {
    points: Vec<Point2>,
    intervallused: Vec<i32>,
    redlevel: i32,
}

impl BSplineCurve2d {
    /// An empty spline.
    pub fn new() -> Self {
        Self::default()
    }

    /// Appends a control point (`AddPoint`).
    pub fn add_point(&mut self, p: Point2) {
        self.points.push(p);
        self.intervallused.push(0);
    }

    /// Is `p` on the inner side? Also its distance to the curve
    /// (`Inside`).
    pub fn inside(&self, p: &Point2) -> (bool, f64) {
        let t = self.project_param(p);
        let hp = self.eval(t);
        let v = self.eval_prime(t);
        let n = Vec2::from([v[0], -v[1]]);
        let d = dist(p, &hp);
        let scal = (hp - *p) * n;
        (scal >= 0.0, d)
    }

    /// The four control points of parameter interval `n` (1-based).
    fn nums(&self, t: f64) -> [usize; 4] {
        let np = self.points.len() as i32;
        let n = t as i32;
        let n1 = (n + 10 * np - 1) % np + 1;
        let mut n2 = n1 + 1;
        if n2 > np {
            n2 = 1;
        }
        let mut n3 = n2 + 1;
        if n3 > np {
            n3 = 1;
        }
        let mut n4 = n3 + 1;
        if n4 > np {
            n4 = 1;
        }
        [(n1 - 1) as usize, (n2 - 1) as usize, (n3 - 1) as usize, (n4 - 1) as usize]
    }

    fn combine(&self, nums: [usize; 4], b: [f64; 4]) -> [f64; 2] {
        let p = |k: usize, i: usize| self.points[nums[k]][i];
        let c = |i: usize| b[0] * p(0, i) + b[1] * p(1, i) + b[2] * p(2, i) + b[3] * p(3, i);
        [c(0), c(1)]
    }
}

impl ExplicitCurve2d for BSplineCurve2d {
    /// Sampling at steps of 0.2 over the active intervals, a local
    /// descent, then [`ExplicitCurve2d::numerical_project_param`].
    fn project_param(&self, p: &Point2) -> f64 {
        let (mut mindist, mut mint) = (1e10f64, 0.0f64);
        let dt = 0.2;
        let np = self.points.len();
        for n1 in 1..=np {
            if self.intervallused[n1 - 1] == 0 {
                let mut t = n1 as f64;
                while t <= (n1 + 1) as f64 {
                    if dist(&self.eval(t), p) < mindist {
                        mint = t;
                        mindist = dist(&self.eval(t), p);
                    }
                    t += dt;
                }
            }
        }
        if mindist > 1e9 {
            let mut t = 0.0;
            while t <= np as f64 {
                if dist(&self.eval(t), p) < mindist {
                    mint = t;
                    mindist = dist(&self.eval(t), p);
                }
                t += dt;
            }
        }
        while dist(&self.eval(mint - dt), p) < mindist {
            mindist = dist(&self.eval(mint - dt), p);
            mint -= dt;
        }
        while dist(&self.eval(mint + dt), p) < mindist {
            mindist = dist(&self.eval(mint + dt), p);
            mint += dt;
        }
        self.numerical_project_param(p, mint - dt, mint + dt)
    }
    fn min_param(&self) -> f64 {
        0.0
    }
    fn max_param(&self) -> f64 {
        self.points.len() as f64
    }
    fn eval(&self, t: f64) -> Point2 {
        let loct = t - f64::from(t as i32);
        let b1 = 0.25 * (1. - loct) * (1. - loct);
        let b4 = 0.25 * loct * loct;
        let b2 = 0.5 - b4;
        let b3 = 0.5 - b1;
        Point2::from(self.combine(self.nums(t), [b1, b2, b3, b4]))
    }
    fn eval_prime(&self, t: f64) -> Vec2 {
        let loct = t - f64::from(t as i32);
        let db1 = 0.5 * (loct - 1.);
        let db4 = 0.5 * loct;
        let db2 = -db4;
        let db3 = -db1;
        Vec2::from(self.combine(self.nums(t), [db1, db2, db3, db4]))
    }
    fn eval_prime_prime(&self, t: f64) -> Vec2 {
        Vec2::from(self.combine(self.nums(t), [0.5, -0.5, -0.5, 0.5]))
    }
    fn section_used(&self, t: f64) -> bool {
        let np = self.points.len() as i32;
        let n1 = (t as i32 + 10 * np - 1) % np + 1;
        self.intervallused[(n1 - 1) as usize] == 0
    }
    /// Deactivates the intervals whose control polygon box misses the
    /// square of half size `rad` around `p`.
    fn reduce(&mut self, p: &Point2, rad: f64) {
        self.redlevel += 1;
        let np = self.points.len();
        for n1 in 1..=np {
            if self.intervallused[n1 - 1] != 0 {
                continue;
            }
            let (mut minx, mut maxx) = (self.points[n1 - 1][0], self.points[n1 - 1][0]);
            let (mut miny, mut maxy) = (self.points[n1 - 1][1], self.points[n1 - 1][1]);
            let mut n = n1;
            for _ in 1..=3 {
                n += 1;
                if n > np {
                    n = 1;
                }
                let q = self.points[n - 1];
                if q[0] < minx {
                    minx = q[0];
                }
                if q[1] < miny {
                    miny = q[1];
                }
                if q[0] > maxx {
                    maxx = q[0];
                }
                if q[1] > maxy {
                    maxy = q[1];
                }
            }
            self.intervallused[n1 - 1] =
                if minx > p[0] + rad || maxx < p[0] - rad || miny > p[1] + rad || maxy < p[1] - rad {
                    self.redlevel
                } else {
                    0
                };
        }
    }
    fn unreduce(&mut self) {
        for u in &mut self.intervallused {
            if *u == self.redlevel {
                *u = 0;
            }
        }
        self.redlevel -= 1;
    }
}

/// A cylinder over a 2D cross section in the plane through `planep`
/// spanned by `planee1`, `planee2` (`GeneralizedCylinder`).
pub struct GeneralizedCylinder {
    sd: SurfaceData,
    crosssection: Box<dyn ExplicitCurve2d>,
    planep: Point3,
    planee1: Vec3,
    planee2: Vec3,
    planee3: Vec3,
}

impl GeneralizedCylinder {
    /// `GeneralizedCylinder (crosssection, p, e1, e2)`
    pub fn new(crosssection: Box<dyn ExplicitCurve2d>, planep: Point3, planee1: Vec3, planee2: Vec3) -> Self {
        let planee3 = planee1.cross(&planee2);
        Self { sd: SurfaceData::default(), crosssection, planep, planee1, planee2, planee3 }
    }

    fn to_2d(&self, p: &Point3) -> Point2 {
        Point2::from([self.planee1 * (*p - self.planep), self.planee2 * (*p - self.planep)])
    }

    /// The unit normal of the cross section at the projection of `p` and
    /// the 2D point and its projection.
    fn normal_2d(&self, p: &Point3) -> (Vec2, Point2, Point2) {
        let p2d = self.to_2d(p);
        let t = self.crosssection.project_param(&p2d);
        let projp = self.crosssection.eval(t);
        let tan = self.crosssection.eval_prime(t);
        let mut n = Vec2::from([tan[1], -tan[0]]);
        let l = n.length();
        n /= l;
        (n, p2d, projp)
    }

    /// `BoxInSolid`: intersecting if the box reaches the cross section,
    /// else by the side of its center.
    pub fn box_in_solid(&self, b: &BoxSphere<3>) -> InSolid {
        let p2d = self.to_2d(b.center());
        let t = self.crosssection.project_param(&p2d);
        let projp = self.crosssection.eval(t);
        let tan = self.crosssection.eval_prime(t);
        let n = Vec2::from([tan[1], -tan[0]]);
        if dist(&p2d, &projp) < b.diam() / 2. {
            return InSolid::Intersect;
        }
        if n * (p2d - projp) > 0.0 {
            return InSolid::Outside;
        }
        InSolid::Inside
    }

    /// `Reduce`: the cross section's sections near the box.
    pub fn reduce(&mut self, b: &BoxSphere<3>) {
        let c2d = self.to_2d(b.center());
        self.crosssection.reduce(&c2d, b.diam() / 2.);
    }

    /// `UnReduce`
    pub fn unreduce(&mut self) {
        self.crosssection.unreduce();
    }
}

impl Surface for GeneralizedCylinder {
    fn data(&self) -> &SurfaceData {
        &self.sd
    }
    fn data_mut(&mut self) -> &mut SurfaceData {
        &mut self.sd
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn project(&self, p: &mut Point3) {
        let mut p2d = self.to_2d(p);
        let z = self.planee3 * (*p - self.planep);
        self.crosssection.project(&mut p2d);
        *p = self.planep + p2d[0] * self.planee1 + p2d[1] * self.planee2 + z * self.planee3;
    }
    fn calc_function_value(&self, p: &Point3) -> f64 {
        let (n, p2d, projp) = self.normal_2d(p);
        n * (p2d - projp)
    }
    fn calc_gradient(&self, p: &Point3) -> Vec3 {
        let (n, _, _) = self.normal_2d(p);
        n[0] * self.planee1 + n[1] * self.planee2
    }
    /// The curvature of the osculating circle, in the cross section plane.
    fn calc_hesse(&self, p: &Point3) -> Mat<3, 3> {
        let p2d = self.to_2d(p);
        let t = self.crosssection.project_param(&p2d);
        let curvp = self.crosssection.curv_circle(t);
        let mut curvpp = p2d - curvp;
        let d = curvpp.length();
        curvpp /= d;
        let h2d = [
            [(1. - curvpp[0] * curvpp[0]) / d, (-curvpp[0] * curvpp[1]) / d],
            [(-curvpp[0] * curvpp[1]) / d, (1. - curvpp[1] * curvpp[1]) / d],
        ];
        let vmat = [
            [self.planee1[0], self.planee2[0]],
            [self.planee1[1], self.planee2[1]],
            [self.planee1[2], self.planee2[2]],
        ];
        let mut hesse: Mat<3, 3> = Mat::splat(0.0);
        for i in 0..3 {
            for j in 0..3 {
                let mut val = 0.0;
                for k in 0..2 {
                    for l in 0..2 {
                        val += vmat[i][k] * h2d[k][l] * vmat[j][l];
                    }
                }
                hesse[(i, j)] = val;
            }
        }
        hesse
    }
    fn hesse_norm(&self) -> f64 {
        self.crosssection.max_curvature()
    }
    fn max_curvature_loc(&self, c: &Point3, rad: f64) -> f64 {
        self.crosssection.max_curvature_loc(&self.to_2d(c), rad)
    }
    fn surface_point(&self) -> Point3 {
        let p2d = self.crosssection.eval(0.0);
        self.planep + p2d[0] * self.planee1 + p2d[1] * self.planee2
    }
}
