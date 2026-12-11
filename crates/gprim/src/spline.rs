//! Spline curves of 2D geometries (`spline.hpp` / `spline.cpp`): lines,
//! rational quadratic splines, circular arcs, polygons and B-splines.
//!
//! Upstream's class hierarchy (`SplineSeg<D>` with virtual functions) is an
//! enum here, for `D = 2` only (the only instantiation the 2D geometries
//! use).

use crate::math;
use crate::point::{dist, dist2, Point2, Vec2};

/// A geometry point with mesh size hints (`GeomPoint<2>`).
#[derive(Clone, Debug, PartialEq)]
pub struct GeomPoint2 {
    /// The point.
    pub p: Point2,
    /// Refinement factor at the point (`refatpoint`).
    pub refatpoint: f64,
    /// Maximal mesh size at the point (`hmax`).
    pub hmax: f64,
    /// hp-refinement factor (`hpref`).
    pub hpref: f64,
    /// Name; named points become point elements.
    pub name: String,
}

impl GeomPoint2 {
    /// The point `p` with refinement factor `aref` and hp-refinement
    /// `ahpref` (`GeomPoint (ap, aref, ahpref)`).
    pub fn new(p: Point2, aref: f64, ahpref: f64) -> Self {
        Self { p, refatpoint: aref, hmax: 1e99, hpref: ahpref, name: String::new() }
    }
}

impl Default for GeomPoint2 {
    /// Upstream's default constructor leaves the fields uninitialized; zero
    /// here.
    fn default() -> Self {
        Self { p: Point2::default(), refatpoint: 0.0, hmax: 0.0, hpref: 0.0, name: String::new() }
    }
}

/// A rational quadratic Bezier spline (`SplineSeg3<2>`).
#[derive(Clone, Debug)]
pub struct SplineSeg3 {
    /// Start point.
    pub p1: GeomPoint2,
    /// Control point.
    pub p2: GeomPoint2,
    /// End point.
    pub p3: GeomPoint2,
    /// Weight of the control point.
    pub weight: f64,
}

/// A circular arc through three points, the middle one being the
/// intersection of the tangents (`CircleSeg<2>`).
#[derive(Clone, Debug)]
pub struct CircleSeg {
    /// Start point.
    pub p1: GeomPoint2,
    /// Tangent intersection.
    pub p2: GeomPoint2,
    /// End point.
    pub p3: GeomPoint2,
    /// Center.
    pub pm: Point2,
    /// Radius.
    pub radius: f64,
    /// Start angle.
    pub w1: f64,
    /// End angle.
    pub w3: f64,
}

/// A spline segment (`SplineSeg<2>` and its subclasses).
#[derive(Clone, Debug)]
pub enum SplineSeg {
    /// A straight line (`LineSeg<2>`).
    Line {
        /// Start point.
        p1: GeomPoint2,
        /// End point.
        p2: GeomPoint2,
    },
    /// A rational quadratic spline (`SplineSeg3<2>`).
    Spline3(SplineSeg3),
    /// A circular arc (`CircleSeg<2>`).
    Circle(CircleSeg),
    /// A polygon through the points, uniformly parameterized
    /// (`DiscretePointsSeg<2>`).
    DiscretePoints {
        /// The points.
        pts: Vec<Point2>,
        /// Start point.
        p1n: GeomPoint2,
        /// End point.
        p2n: GeomPoint2,
    },
    /// A B-spline with control points `pts` (`BSplineSeg<2, ORDER>`).
    BSpline {
        /// Control points.
        pts: Vec<Point2>,
        /// Start point.
        p1n: GeomPoint2,
        /// End point.
        p2n: GeomPoint2,
        /// Knots.
        ti: Vec<i32>,
        /// Order (2 to 4).
        order: usize,
    },
}

/// `Angle (Vec<2>)`: the angle of `v` in `[0, 2 pi)`.
pub fn angle(v: Vec2) -> f64 {
    if v[0] == 0.0 && v[1] == 0.0 {
        return 0.0;
    }
    let mut ang = math::atan2(v[1], v[0]);
    if ang < 0.0 {
        ang += 2.0 * std::f64::consts::PI;
    }
    ang
}

/// `CrossPoint (Line2d, Line2d)`: the intersection of the line through
/// `a1 a2` and the line through `b1 b2` (`a1` for parallel lines).
pub fn cross_point(a1: Point2, a2: Point2, b1: Point2, b2: Point2) -> Point2 {
    let d1 = a2 - a1;
    let d2 = b2 - b1;
    let den = d1.cross(&d2);
    let num = (b1 - a1).cross(&d2);
    if den == 0.0 {
        a1
    } else {
        a1 + (num / den) * d1
    }
}

impl SplineSeg3 {
    /// The spline with the default weight
    /// `|p1 p3| / sqrt ((|p1 p2|^2 + |p2 p3|^2) / 2)`, a circular arc for
    /// isosceles control triangles.
    pub fn new(p1: GeomPoint2, p2: GeomPoint2, p3: GeomPoint2) -> Self {
        let weight = dist(&p1.p, &p3.p) / (0.5 * (dist2(&p1.p, &p2.p) + dist2(&p2.p, &p3.p))).sqrt();
        Self { p1, p2, p3, weight }
    }

    /// `GetPoint`.
    pub fn point(&self, t: f64) -> Point2 {
        let b1 = (1.0 - t) * (1.0 - t);
        let b2 = self.weight * t * (1.0 - t);
        let b3 = t * t;
        let hp = b1 * self.p1.p.to_vector() + b2 * self.p2.p.to_vector() + b3 * self.p3.p.to_vector();
        let w = b1 + b2 + b3;
        ((1.0 / w) * hp).to_point()
    }

    /// `GetTangent`.
    pub fn tangent(&self, t: f64) -> Vec2 {
        let w = self.weight;
        let b1 = (1.0 - t) * ((w - 2.0) * t - w);
        let b2 = w * (1.0 - 2.0 * t);
        let b3 = t * ((w - 2.0) * t + 2.0);
        Vec2::from(std::array::from_fn(|i| b1 * self.p1.p[i] + b2 * self.p2.p[i] + b3 * self.p3.p[i]))
    }

    /// `GetDerivatives`.
    pub fn derivatives(&self, t: f64) -> (Point2, Vec2, Vec2) {
        let (v1, v2, v3) = (self.p1.p.to_vector(), self.p2.p.to_vector(), self.p3.p.to_vector());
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

        let point = Point2::from(std::array::from_fn(|i| b1 * self.p1.p[i] + b2 * self.p2.p[i] + b3 * self.p3.p[i]));
        let first = (b1p - b1 * fac1) * v1 + (b2p - b2 * fac1) * v2 + (b3p - b3 * fac1) * v3;
        let second = (b1pp / w - 2. * b1p * fac1 - b1 * fac2) * v1
            + (b2pp / w - 2. * b2p * fac1 - b2 * fac2) * v2
            + (b3pp / w - 2. * b3p * fac1 - b3 * fac2) * v3;
        (point, first, second)
    }

    /// `MaxCurvature`.
    pub fn max_curvature(&self) -> f64 {
        let v1 = self.p1.p - self.p2.p;
        let v2 = self.p3.p - self.p2.p;
        let l1 = v1.length();
        let l2 = v2.length();
        let cosalpha = (v1 * v2) / (l1 * l2);
        (cosalpha + 1.).sqrt() / (l1.min(l2) * (1. - cosalpha))
    }

    /// The closest point and its parameter (`Project`): the best of five
    /// samples refined by Newton's method, or a bracketing search if that
    /// diverges.
    pub fn project(&self, point: Point2) -> (Point2, f64) {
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

impl CircleSeg {
    /// The arc from `p1` to `p3` with tangent intersection `p2`.
    pub fn new(p1: GeomPoint2, p2: GeomPoint2, p3: GeomPoint2) -> Self {
        let v1 = p1.p - p2.p;
        let v2 = p3.p - p2.p;
        let p1t = p1.p + v1;
        let p2t = p3.p + v2;
        let pm = cross_point(p1.p, p1t, p3.p, p2t);
        let radius = dist(&pm, &p1.p);
        let mut w1 = angle(p1.p - pm);
        let mut w3 = angle(p3.p - pm);
        if (w3 - w1).abs() > std::f64::consts::PI {
            if w3 > std::f64::consts::PI {
                w3 -= 2.0 * std::f64::consts::PI;
            }
            if w1 > std::f64::consts::PI {
                w1 -= 2.0 * std::f64::consts::PI;
            }
        }
        Self { p1, p2, p3, pm, radius, w1, w3 }
    }

    /// `GetPoint`.
    pub fn point(&self, t: f64) -> Point2 {
        if t >= 1.0 {
            return self.p3.p;
        }
        let phi = self.w1 + t * (self.w3 - self.w1);
        let tmp = Vec2::from([math::cos(phi), math::sin(phi)]);
        self.pm + self.radius * tmp
    }
}

impl SplineSeg {
    /// A straight line.
    pub fn line(p1: GeomPoint2, p2: GeomPoint2) -> Self {
        Self::Line { p1, p2 }
    }

    /// A polygon (`DiscretePointsSeg`).
    pub fn discrete_points(pts: Vec<Point2>) -> Self {
        let p1n = GeomPoint2::new(pts[0], 1.0, 0.0);
        let p2n = GeomPoint2::new(pts[pts.len() - 1], 1.0, 0.0);
        Self::DiscretePoints { pts, p1n, p2n }
    }

    /// A B-spline of `order` 2 to 4 (`BSplineSeg<2, ORDER>`). Upstream
    /// copies the end points into `GeomPoint`s with uninitialized
    /// refinement factors; here they are `1`, no limit, no hp-refinement.
    pub fn bspline(pts: Vec<Point2>, order: usize) -> Self {
        let p1n = GeomPoint2::new(pts[0], 1.0, 0.0);
        let p2n = GeomPoint2::new(pts[pts.len() - 1], 1.0, 0.0);
        let m = pts.len() + order;
        let mut ti = vec![0; m];
        for i in order..m - order + 1 {
            ti[i] = (i - order + 1) as i32;
        }
        for v in ti.iter_mut().take(m).skip(m - order + 1) {
            *v = (m - 2 * order + 1) as i32;
        }
        Self::BSpline { pts, p1n, p2n, ti, order }
    }

    /// `StartPI`.
    pub fn start_pi(&self) -> &GeomPoint2 {
        match self {
            Self::Line { p1, .. } => p1,
            Self::Spline3(s) => &s.p1,
            Self::Circle(c) => &c.p1,
            Self::DiscretePoints { p1n, .. } | Self::BSpline { p1n, .. } => p1n,
        }
    }

    /// `EndPI`.
    pub fn end_pi(&self) -> &GeomPoint2 {
        match self {
            Self::Line { p2, .. } => p2,
            Self::Spline3(s) => &s.p3,
            Self::Circle(c) => &c.p3,
            Self::DiscretePoints { p2n, .. } | Self::BSpline { p2n, .. } => p2n,
        }
    }

    /// The point at parameter `t` in `[0, 1]` (`GetPoint`).
    pub fn point(&self, t: f64) -> Point2 {
        match self {
            Self::Line { p1, p2 } => p1.p + t * (p2.p - p1.p),
            Self::Spline3(s) => s.point(t),
            Self::Circle(c) => c.point(t),
            Self::DiscretePoints { pts, .. } => {
                let t1 = t * (pts.len() - 1) as f64;
                let mut segnr = t1 as i32;
                if segnr < 0 {
                    segnr = 0;
                }
                if segnr >= pts.len() as i32 {
                    segnr = pts.len() as i32 - 1;
                }
                let rest = t1 - segnr as f64;
                let s = segnr as usize;
                // upstream reads one past the end at t = 1 (rest = 0 there)
                let next = if s + 1 < pts.len() { pts[s + 1] } else { pts[s] };
                pts[s] + rest * (next - pts[s])
            }
            Self::BSpline { pts, ti, order, .. } => {
                let order = *order;
                let m = pts.len() + order;
                let t = t * (m - 2 * order + 1) as f64;
                let mut b = [0.0; 4];
                let mut interval_nr = t as i32 + order as i32 - 1;
                if interval_nr < order as i32 - 1 {
                    interval_nr = order as i32 - 1;
                }
                if interval_nr > (m - order) as i32 - 1 {
                    interval_nr = (m - order) as i32 - 1;
                }
                let interval_nr = interval_nr as usize;
                b[order - 1] = 1.0;
                for degree in 1..order {
                    for k in 0..=degree {
                        let j = interval_nr + k - degree;
                        let mut bnew = 0.0;
                        if k != 0 {
                            bnew += (t - ti[j] as f64) / (ti[j + degree] - ti[j]) as f64 * b[k + order - 1 - degree];
                        }
                        if k != degree {
                            bnew += (ti[j + degree + 1] as f64 - t) / (ti[j + degree + 1] - ti[j + 1]) as f64
                                * b[k + order - degree];
                        }
                        b[k + order - 1 - degree] = bnew;
                    }
                }
                let mut p = Vec2::default();
                for i in 0..order {
                    p += b[i] * pts[i + interval_nr + 1 - order].to_vector();
                }
                p.to_point()
            }
        }
    }

    /// `GetTangent`; upstream's base class has none and returns an
    /// uninitialized vector, zero here.
    pub fn tangent(&self, t: f64) -> Vec2 {
        match self {
            Self::Line { p1, p2 } => p2.p - p1.p,
            Self::Spline3(s) => s.tangent(t),
            _ => Vec2::default(),
        }
    }

    /// Point, first and second derivative at `t` (`GetDerivatives`); by
    /// central differences with step `1e-6` for arcs, polygons and
    /// B-splines.
    pub fn derivatives(&self, t: f64) -> (Point2, Vec2, Vec2) {
        match self {
            Self::Line { p1, p2 } => {
                let first = p2.p - p1.p;
                (p1.p + t * first, first, Vec2::default())
            }
            Self::Spline3(s) => s.derivatives(t),
            _ => {
                let eps = 1e-6;
                let point = self.point(t);
                let pl = self.point(t - eps);
                let pr = self.point(t + eps);
                let first = (1.0 / (2.0 * eps)) * (pr - pl);
                let second = (1.0 / (eps * eps)) * ((pr - point) + (pl - point));
                (point, first, second)
            }
        }
    }

    /// The length: exact for lines, else a polygon of 100 pieces (`Length`).
    pub fn length(&self) -> f64 {
        if let Self::Line { p1, p2 } = self {
            return dist(&p1.p, &p2.p);
        }
        let n = 100;
        let dt = 1.0 / n as f64;
        let mut pold = self.point(0.0);
        let mut l = 0.0;
        for i in 1..=n {
            let p = self.point(i as f64 * dt);
            l += dist(&p, &pold);
            pold = p;
        }
        l
    }

    /// `n` uniformly spaced points (`GetPoints`).
    pub fn points(&self, n: usize) -> Vec<Point2> {
        let mut points = vec![Point2::default(); n];
        if n >= 2 {
            for (i, p) in points.iter_mut().enumerate() {
                *p = self.point(i as f64 / (n - 1) as f64);
            }
        }
        points
    }

    /// An upper bound of the curvature, 0 for lines (`MaxCurvature`).
    pub fn max_curvature(&self) -> f64 {
        match self {
            Self::Line { .. } => 0.0,
            Self::Spline3(s) => s.max_curvature(),
            Self::Circle(c) => 1. / c.radius,
            Self::DiscretePoints { .. } | Self::BSpline { .. } => 1.0,
        }
    }

    /// The curvature at `t` from the derivatives (`SplineSegExt::CalcCurvature`).
    pub fn curvature(&self, t: f64) -> f64 {
        let (_, first, second) = self.derivatives(t);
        (first[0] * second[1] - first[1] * second[0]).abs() / (first.length() * first.length() * first.length())
    }

    /// The closest point and its parameter, for lines and rational splines
    /// (`Project`); `None` for the others, whose upstream `Project` only
    /// prints an error.
    pub fn project(&self, point: Point2) -> Option<(Point2, f64)> {
        match self {
            Self::Line { p1, p2 } => {
                let mut v = p2.p - p1.p;
                let l = v.length();
                v *= 1. / l;
                let mut t = (point - p1.p) * v;
                if t < 0.0 {
                    t = 0.0;
                }
                if t > l {
                    t = l;
                }
                let poc = p1.p + t * v;
                t *= 1. / l;
                Some((poc, t))
            }
            Self::Spline3(s) => Some(s.project(point)),
            _ => None,
        }
    }

    /// `GetType`.
    pub fn type_name(&self) -> &'static str {
        match self {
            Self::Line { .. } => "line",
            Self::Spline3(_) => "spline3",
            Self::Circle(_) => "circle",
            _ => "splinebase",
        }
    }
}

/// Solves `a x = f` for a dense square matrix by Gaussian elimination
/// without pivoting (`DenseMatrix::Solve`).
fn dense_solve<const N: usize>(mut a: [[f64; N]; N], f: [f64; N]) -> [f64; N] {
    let mut sol = f;
    for i in 0..N {
        for j in i + 1..N {
            let q = a[j][i] / a[i][i];
            if q != 0.0 {
                for k in i + 1..N {
                    a[j][k] -= q * a[i][k];
                }
                sol[j] -= q * sol[i];
            }
        }
    }
    for i in (0..N).rev() {
        let mut q = sol[i];
        for j in i + 1..N {
            q -= a[i][j] * sol[j];
        }
        sol[i] = q / a[i][i];
    }
    sol
}

impl SplineSeg3 {
    /// The implicit conic through the curve, in coordinates relative to
    /// `pref` (`GetCoeff (u)` / `GetCoeff (u, pref)`), as a least squares
    /// fit through five points with `u(0) = 1`, signed so that the
    /// gradient points to the right of the curve.
    fn coeff_impl(&self, pref: Option<Point2>) -> [f64; 6] {
        let mut a = [[0.0; 6]; 6];
        let mut t = 0.0;
        for row in a.iter_mut().take(5) {
            let q = self.point(t);
            let p = match pref {
                Some(r) => q - r,
                None => q.to_vector(),
            };
            *row = [p[0] * p[0], p[1] * p[1], p[0] * p[1], p[0], p[1], 1.0];
            t += 0.25;
        }
        a[5][0] = 1.0;
        let mut ata = [[0.0; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                let mut sum = 0.0;
                for row in &a {
                    sum += row[i] * row[j];
                }
                ata[i][j] = sum;
            }
        }
        let mut u = [0.0; 6];
        u[5] = 1.0;
        let mut f = [0.0; 6];
        for (i, row) in a.iter().enumerate() {
            let val = u[i];
            for j in 0..6 {
                f[j] += val * row[j];
            }
        }
        let mut u = dense_solve(ata, f);
        let ht = self.tangent(0.0);
        let tang = Vec2::new(ht[0], ht[1]);
        let (gradx, grady) = match pref {
            Some(_) => (u[3], u[4]),
            None => {
                let p0 = self.point(0.0);
                (2. * u[0] * p0[0] + u[2] * p0[1] + u[3], 2. * u[1] * p0[1] + u[2] * p0[0] + u[4])
            }
        };
        let gradn = Vec2::new(grady, -gradx);
        if tang * gradn < 0.0 {
            for x in &mut u {
                *x *= -1.0;
            }
        }
        u
    }

    /// Intersections with the line `a x + b y + c = 0`, with parameters
    /// in `[-eps, 1 + eps]` (`LineIntersections`).
    pub fn line_intersections(&self, a: f64, b: f64, c: f64, eps: f64) -> Vec<Point2> {
        let mut points = Vec::new();
        let (p1, p2, p3, weight) = (self.p1.p, self.p2.p, self.p3.p, self.weight);
        let c1 =
            a * p1[0] - weight * a * p2[0] + a * p3[0] + b * p1[1] - weight * b * p2[1] + b * p3[1] + (2. - weight) * c;
        let c2 = -2. * a * p1[0] + weight * a * p2[0] - 2. * b * p1[1] + weight * b * p2[1] + (weight - 2.) * c;
        let c3 = a * p1[0] + b * p1[1] + c;
        let mut push = |t: f64| {
            if t > -eps && t < 1. + eps {
                points.push(self.point(t));
            }
        };
        if c1.abs() < 1e-20 {
            if c2.abs() < 1e-20 {
                return points;
            }
            push(-c3 / c2);
            return points;
        }
        let discr = c2 * c2 - 4. * c1 * c3;
        if discr < 0.0 {
            return points;
        }
        if (discr / (c1 * c1)).abs() < 1e-14 {
            push(-0.5 * c2 / c1);
            return points;
        }
        push((-c2 + discr.sqrt()) / (2. * c1));
        push((-c2 - discr.sqrt()) / (2. * c1));
        points
    }
}

impl SplineSeg {
    /// The implicit curve `u0 x^2 + u1 y^2 + u2 xy + u3 x + u4 y + u5`
    /// (`GetCoeff`), for lines and rational splines.
    pub fn coeff(&self) -> [f64; 6] {
        self.coeff_rel(None)
    }

    /// [`coeff`](Self::coeff) in coordinates relative to `pref`
    /// (`GetCoeff (coeffs, p0)`).
    pub fn coeff_shifted(&self, pref: Point2) -> [f64; 6] {
        self.coeff_rel(Some(pref))
    }

    fn coeff_rel(&self, pref: Option<Point2>) -> [f64; 6] {
        match self {
            Self::Line { p1, p2 } => {
                let dx = p2.p[0] - p1.p[0];
                let dy = p2.p[1] - p1.p[1];
                let r = pref.unwrap_or_default();
                let c5 = match pref {
                    Some(_) => -dx * (p1.p[1] - r[1]) + dy * (p1.p[0] - r[0]),
                    None => -dx * p1.p[1] + dy * p1.p[0],
                };
                [0., 0., 0., -dy, dx, c5]
            }
            Self::Spline3(s) => s.coeff_impl(pref),
            _ => [0.0; 6],
        }
    }

    /// Intersections with the line `a x + b y + c = 0`
    /// (`LineIntersections`), for lines and rational splines.
    pub fn line_intersections(&self, a: f64, b: f64, c: f64, eps: f64) -> Vec<Point2> {
        match self {
            Self::Line { p1, p2 } => {
                let (p1, p2) = (p1.p, p2.p);
                let denom = -a * p2[0] + a * p1[0] - b * p2[1] + b * p1[1];
                if denom.abs() < 1e-20 {
                    return Vec::new();
                }
                let t = (a * p1[0] + b * p1[1] + c) / denom;
                if t > -eps && t < 1. + eps {
                    vec![self.point(t)]
                } else {
                    Vec::new()
                }
            }
            Self::Spline3(s) => s.line_intersections(a, b, c, eps),
            _ => Vec::new(),
        }
    }

    /// Is `p` within `eps` of the control polygon's hull (`InConvexHull`)?
    pub fn in_convex_hull(&self, p: &Point2, eps: f64) -> bool {
        match self {
            Self::Line { p1, p2 } => crate::geomtest3d::min_dist_lp2_2d(&p1.p, &p2.p, p) < eps * eps,
            Self::Spline3(s) => crate::geomtest3d::min_dist_tp2_2d(&s.p1.p, &s.p2.p, &s.p3.p, p) < eps * eps,
            _ => false,
        }
    }
}
