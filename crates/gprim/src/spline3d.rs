//! 3D spline segments (`SplineSeg<3>`: `LineSeg<3>` and `SplineSeg3<3>`),
//! the paths of CSG extrusions.

use crate::point::{dist, dist2, Point3, Vec3};

/// A rational quadratic Bezier spline in 3D (`SplineSeg3<3>`).
#[derive(Clone, Debug)]
pub struct SplineSeg3d {
    /// Start point.
    pub p1: Point3,
    /// Control point.
    pub p2: Point3,
    /// End point.
    pub p3: Point3,
    /// Weight of the control point.
    pub weight: f64,
}

impl SplineSeg3d {
    /// The spline with the default weight
    /// `|p1 p3| / sqrt ((|p1 p2|^2 + |p2 p3|^2) / 2)`, a circular arc for
    /// isosceles control triangles.
    pub fn new(p1: Point3, p2: Point3, p3: Point3) -> Self {
        let weight = dist(&p1, &p3) / (0.5 * (dist2(&p1, &p2) + dist2(&p2, &p3))).sqrt();
        Self { p1, p2, p3, weight }
    }

    /// `GetPoint`.
    pub fn point(&self, t: f64) -> Point3 {
        let b1 = (1.0 - t) * (1.0 - t);
        let b2 = self.weight * t * (1.0 - t);
        let b3 = t * t;
        let hp = b1 * self.p1.to_vector() + b2 * self.p2.to_vector() + b3 * self.p3.to_vector();
        let w = b1 + b2 + b3;
        ((1.0 / w) * hp).to_point()
    }

    /// `GetTangent`.
    pub fn tangent(&self, t: f64) -> Vec3 {
        let w = self.weight;
        let b1 = (1.0 - t) * ((w - 2.0) * t - w);
        let b2 = w * (1.0 - 2.0 * t);
        let b3 = t * ((w - 2.0) * t + 2.0);
        Vec3::from(std::array::from_fn(|i| b1 * self.p1[i] + b2 * self.p2[i] + b3 * self.p3[i]))
    }

    /// `GetDerivatives`.
    pub fn derivatives(&self, t: f64) -> (Point3, Vec3, Vec3) {
        let (v1, v2, v3) = (self.p1.to_vector(), self.p2.to_vector(), self.p3.to_vector());
        let weight = self.weight;
        let mut b1 = (1. - t) * (1. - t);
        let mut b2 = weight * t * (1. - t);
        let mut b3 = t * t;
        let w = b1 + b2 + b3;
        b1 *= 1. / w;
        b2 *= 1. / w;
        b3 *= 1. / w;

        let mut b1p = 2. * (t - 1.);
        let mut b2p = weight * (1. - 2. * t);
        let mut b3p = 2. * t;
        let wp = b1p + b2p + b3p;
        let fac1 = wp / w;
        b1p *= 1. / w;
        b2p *= 1. / w;
        b3p *= 1. / w;

        let b1pp = 2.;
        let b2pp = -2. * weight;
        let b3pp = 2.;
        let wpp = b1pp + b2pp + b3pp;
        let fac2 = (wpp * w - 2. * wp * wp) / (w * w);

        let point = Point3::from(std::array::from_fn(|i| b1 * self.p1[i] + b2 * self.p2[i] + b3 * self.p3[i]));
        let first = (b1p - b1 * fac1) * v1 + (b2p - b2 * fac1) * v2 + (b3p - b3 * fac1) * v3;
        let second = (b1pp / w - 2. * b1p * fac1 - b1 * fac2) * v1
            + (b2pp / w - 2. * b2p * fac1 - b2 * fac2) * v2
            + (b3pp / w - 2. * b3p * fac1 - b3 * fac2) * v3;
        (point, first, second)
    }

    /// `MaxCurvature`.
    pub fn max_curvature(&self) -> f64 {
        let v1 = self.p1 - self.p2;
        let v2 = self.p3 - self.p2;
        let l1 = v1.length();
        let l2 = v2.length();
        let cosalpha = (v1 * v2) / (l1 * l2);
        (cosalpha + 1.).sqrt() / (l1.min(l2) * (1. - cosalpha))
    }

    /// The closest point and its parameter (`Project`): the best of five
    /// samples refined by Newton's method, or a bracketing search if that
    /// diverges.
    pub fn project(&self, point: Point3) -> (Point3, f64) {
        let mut t_old = -1.0;
        let mut tmin = 1.0;
        let mut dist_min2 = dist2(&self.point(tmin), &point);
        let mut ti = 0.0;
        while ti < 0.99 {
            let di = dist2(&self.point(ti), &point);
            if di < dist_min2 {
                tmin = ti;
                dist_min2 = di;
            }
            ti += 0.25;
        }
        let mut t: f64 = tmin;
        let mut i = 0;
        while t > -0.5 && t < 1.5 && i < 20 && (t - t_old).abs() > 1e-15 {
            let (phi, phip, phipp) = self.derivatives(t);
            t_old = t;
            let phimp = phi - point;
            t -= (phip * phimp) / (phipp * phimp + phip * phip);
            i += 1;
        }
        let point_on_curve = if i < 20 && t > -0.4 && t < 1.4 {
            t = t.clamp(0.0, 1.0);
            let mut poc = self.point(t);
            let mut d = dist(&point, &poc);
            let phi = self.point(0.0);
            let auxdist = dist(&phi, &point);
            if auxdist < d {
                t = 0.;
                poc = phi;
                d = auxdist;
            }
            let phi = self.point(1.0);
            let auxdist = dist(&phi, &point);
            if auxdist < d {
                t = 1.;
                poc = phi;
            }
            poc
        } else {
            let (mut t0, mut t1, mut t2) = (0.0, 0.5, 1.0_f64);
            while t2 - t0 > 1e-8 {
                let d0 = dist(&self.point(t0), &point);
                let d1 = dist(&self.point(t1), &point);
                let d2 = dist(&self.point(t2), &point);
                let a = (2. * d0 - 4. * d1 + 2. * d2) / ((t2 - t0) * (t2 - t0));
                if a <= 0.0 {
                    if d0 < d2 {
                        t2 -= 0.3 * (t2 - t0);
                    } else {
                        t0 += 0.3 * (t2 - t0);
                    }
                    t1 = 0.5 * (t2 + t0);
                } else {
                    let b = (d1 - d0 - a * (t1 * t1 - t0 * t0)) / (t1 - t0);
                    let mut auxt1 = -0.5 * b / a;
                    if auxt1 < t0 {
                        t2 -= 0.4 * (t2 - t0);
                        t0 = 0.0_f64.max(t0 - 0.1 * (t2 - t0));
                    } else if auxt1 > t2 {
                        t0 += 0.4 * (t2 - t0);
                        t2 = 1.0_f64.min(t2 + 0.1 * (t2 - t0));
                    } else {
                        t1 = auxt1;
                        auxt1 = 0.25 * (t2 - t0);
                        t0 = 0.0_f64.max(t1 - auxt1);
                        t2 = 1.0_f64.min(t1 + auxt1);
                    }
                    t1 = 0.5 * (t2 + t0);
                }
            }
            let d0 = dist(&self.point(t0), &point);
            let d1 = dist(&self.point(t1), &point);
            let d2 = dist(&self.point(t2), &point);
            let mut mind = d0;
            t = t0;
            if d1 < mind {
                t = t1;
                mind = d1;
            }
            if d2 < mind {
                t = t2;
            }
            self.point(t)
        };
        (point_on_curve, t)
    }
}

/// A 3D spline segment (`SplineSeg<3>`).
#[derive(Clone, Debug)]
pub enum SplineSeg3dEnum {
    /// A straight line (`LineSeg<3>`).
    Line {
        /// Start point.
        p1: Point3,
        /// End point.
        p2: Point3,
    },
    /// A rational quadratic spline (`SplineSeg3<3>`).
    Spline3(SplineSeg3d),
}

impl SplineSeg3dEnum {
    /// `StartPI`
    pub fn start_pi(&self) -> Point3 {
        match self {
            Self::Line { p1, .. } => *p1,
            Self::Spline3(s) => s.p1,
        }
    }

    /// `EndPI`
    pub fn end_pi(&self) -> Point3 {
        match self {
            Self::Line { p2, .. } => *p2,
            Self::Spline3(s) => s.p3,
        }
    }

    /// `GetPoint`
    pub fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Line { p1, p2 } => *p1 + t * (*p2 - *p1),
            Self::Spline3(s) => s.point(t),
        }
    }

    /// `GetTangent`
    pub fn tangent(&self, t: f64) -> Vec3 {
        match self {
            Self::Line { p1, p2 } => *p2 - *p1,
            Self::Spline3(s) => s.tangent(t),
        }
    }

    /// `GetDerivatives`: point, first and second derivative.
    pub fn derivatives(&self, t: f64) -> (Point3, Vec3, Vec3) {
        match self {
            Self::Line { p1, p2 } => {
                let first = *p2 - *p1;
                (*p1 + t * first, first, Vec3::new(0., 0., 0.))
            }
            Self::Spline3(s) => s.derivatives(t),
        }
    }

    /// `MaxCurvature`
    pub fn max_curvature(&self) -> f64 {
        match self {
            Self::Line { .. } => 0.0,
            Self::Spline3(s) => s.max_curvature(),
        }
    }

    /// `GetRawData`
    pub fn raw_data(&self, data: &mut Vec<f64>) {
        match self {
            Self::Line { p1, p2 } => {
                data.push(2.0);
                data.extend([p1[0], p1[1], p1[2], p2[0], p2[1], p2[2]]);
            }
            Self::Spline3(s) => {
                data.push(3.0);
                data.extend([s.p1[0], s.p1[1], s.p1[2], s.p2[0], s.p2[1], s.p2[2], s.p3[0], s.p3[1], s.p3[2]]);
            }
        }
    }
}
