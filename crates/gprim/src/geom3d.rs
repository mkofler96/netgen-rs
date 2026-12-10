//! 3D helper functions from `geom3d.hpp` / `geom3d.cpp`, and the 2D angle
//! functions from `geom2d.cpp`.
//!
//! Functions that return an error code and fill an output parameter upstream
//! return an `Option` here: `None` where upstream returns 1 ("degenerate").

use crate::math::{acos, atan2};
use crate::point::{Point3, Vec2, Vec3};

/// The angle between two vectors in `[0, pi]` (`Angle(Vec<3>, Vec<3>)`).
pub fn angle(v1: &Vec3, v2: &Vec3) -> f64 {
    let co = (*v1 * *v2) / (v1.length() * v2.length());
    acos(co.clamp(-1.0, 1.0))
}

/// A unit vector normal to `v`; `(1, 0, 0)` if `v` is zero
/// (`GetNormal(const Vec<3>&, Vec<3>&)`).
pub fn unit_normal(v: &Vec3) -> Vec3 {
    let mut n = v.normal();
    let len = n.length();
    if len == 0.0 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        n /= len;
        n
    }
}

/// Transposes the 3x3 matrix whose rows are `v1, v2, v3` in place (`Transpose`).
pub fn transpose(v1: &mut Vec3, v2: &mut Vec3, v3: &mut Vec3) {
    std::mem::swap(&mut v1[1], &mut v2[0]);
    std::mem::swap(&mut v1[2], &mut v3[0]);
    std::mem::swap(&mut v2[2], &mut v3[1]);
}

/// Solves the 3x3 system with the given columns by Gaussian elimination with
/// partial pivoting (`SolveLinearSystem`).
///
/// Returns `None` if a pivot is smaller than `1e-40`.
pub fn solve_linear_system(col1: &Vec3, col2: &Vec3, col3: &Vec3, rhs: &Vec3) -> Option<Vec3> {
    let mut matrix = [[0.0; 3]; 3];
    let mut locrhs = [0.0; 3];
    let mut singular = false;
    for i in 0..3 {
        matrix[i] = [col1[i], col2[i], col3[i]];
        locrhs[i] = rhs[i];
    }
    for i in 0..2 {
        let mut pivot = i;
        let mut maxv = matrix[i][i].abs();
        for j in i + 1..3 {
            if matrix[j][i].abs() > maxv {
                maxv = matrix[j][i].abs();
                pivot = j;
            }
        }
        if maxv.abs() > 1e-40 {
            if pivot != i {
                matrix.swap(i, pivot);
                locrhs.swap(i, pivot);
            }
            for j in i + 1..3 {
                let fac = matrix[j][i] / matrix[i][i];
                for k in i + 1..3 {
                    matrix[j][k] -= fac * matrix[i][k];
                }
                locrhs[j] -= fac * locrhs[i];
            }
        } else {
            singular = true;
        }
    }
    if matrix[2][2].abs() < 1e-40 || singular {
        return None;
    }
    let mut sol = Vec3::splat(0.0);
    for i in (0..3).rev() {
        let mut sum = locrhs[i];
        for j in (i + 1..3).rev() {
            sum -= matrix[i][j] * sol[j];
        }
        sol[i] = sum / matrix[i][i];
    }
    Some(sol)
}

/// Least-squares solve of `[col1 col2]^T x = rhs` returning `x` as a
/// combination of the columns (`SolveLinearSystemLS`).
///
/// Returns `None` if `det^2 <= 1e-24 * a11 * a22`.
pub fn solve_linear_system_ls(col1: &Vec3, col2: &Vec3, rhs: &Vec2) -> Option<Vec3> {
    let a11 = *col1 * *col1;
    let a12 = *col1 * *col2;
    let a22 = *col2 * *col2;
    let det = a11 * a22 - a12 * a12;
    if det * det <= 1e-24 * a11 * a22 {
        return None;
    }
    let i0 = (a22 * rhs[0] - a12 * rhs[1]) / det;
    let i1 = (-a12 * rhs[0] + a11 * rhs[1]) / det;
    Some(Vec3::new(i0 * col1[0] + i1 * col2[0], i0 * col1[1] + i1 * col2[1], i0 * col1[2] + i1 * col2[2]))
}

/// Like [`solve_linear_system_ls`] but with a different degeneracy test, and
/// also returning the coefficients `(x, y)` of the columns
/// (`SolveLinearSystemLS2`).
pub fn solve_linear_system_ls2(col1: &Vec3, col2: &Vec3, rhs: &Vec2) -> Option<(Vec3, f64, f64)> {
    let a11 = *col1 * *col1;
    let a12 = *col1 * *col2;
    let a22 = *col2 * *col2;
    let det = a11 * a22 - a12 * a12;
    if det.abs() <= 1e-12 * col1.length() * col2.length() || col1.length2() == 0.0 || col2.length2() == 0.0 {
        return None;
    }
    let i0 = (a22 * rhs[0] - a12 * rhs[1]) / det;
    let i1 = (-a12 * rhs[0] + a11 * rhs[1]) / det;
    let sol = Vec3::new(i0 * col1[0] + i1 * col2[0], i0 * col1[1] + i1 * col2[1], i0 * col1[2] + i1 * col2[2]);
    Some((sol, i0, i1))
}

/// Pseudo-inverse rows of the 3x2 matrix `[col1 col2]` (`PseudoInverse`).
pub fn pseudo_inverse(col1: &Vec3, col2: &Vec3) -> Option<(Vec3, Vec3)> {
    let a11 = *col1 * *col1;
    let a12 = *col1 * *col2;
    let a22 = *col2 * *col2;
    let det = a11 * a22 - a12 * a12;
    if det.abs() < 1e-12 * col1.length() * col2.length() {
        return None;
    }
    let ia11 = a22 / det;
    let ia12 = -a12 / det;
    let ia22 = a11 / det;
    Some((ia11 * *col1 + ia12 * *col2, ia12 * *col1 + ia22 * *col2))
}

/// Squared distance to the line through `p` with direction `v`, as a quadratic
/// polynomial in `(x, y, z)` (`QuadraticFunction3d`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QuadraticFunction3d {
    c0: f64,
    cx: f64,
    cy: f64,
    cz: f64,
    cxx: f64,
    cyy: f64,
    czz: f64,
    cxy: f64,
    cxz: f64,
    cyz: f64,
}

impl QuadraticFunction3d {
    /// The function for the line through `p` with direction `v`.
    pub fn new(p: &Point3, v: &Vec3) -> Self {
        let mut hv = *v;
        hv /= hv.length() + 1e-12;
        let t1 = unit_normal(&hv);
        let t2 = hv.cross(&t1);
        let sqr = |x: f64| x * x;
        let t1p = t1[0] * p[0] + t1[1] * p[1] + t1[2] * p[2];
        let t2p = t2[0] * p[0] + t2[1] * p[1] + t2[2] * p[2];
        Self {
            c0: sqr(t1p) + sqr(t2p),
            cx: -2. * (t1p * t1[0] + t2p * t2[0]),
            cy: -2. * (t1p * t1[1] + t2p * t2[1]),
            cz: -2. * (t1p * t1[2] + t2p * t2[2]),
            cxx: t1[0] * t1[0] + t2[0] * t2[0],
            cyy: t1[1] * t1[1] + t2[1] * t2[1],
            czz: t1[2] * t1[2] + t2[2] * t2[2],
            cxy: 2. * t1[0] * t1[1] + 2. * t2[0] * t2[1],
            cxz: 2. * t1[0] * t1[2] + 2. * t2[0] * t2[2],
            cyz: 2. * t1[1] * t1[2] + 2. * t2[1] * t2[2],
        }
    }

    /// Evaluates at `p` (`Eval`).
    pub fn eval(&self, p: &Point3) -> f64 {
        self.c0
            + p[0] * (self.cx + self.cxx * p[0] + self.cxy * p[1] + self.cxz * p[2])
            + p[1] * (self.cy + self.cyy * p[1] + self.cyz * p[2])
            + p[2] * (self.cz + self.czz * p[2])
    }
}

/// An orthonormal frame on a triangle, scaled by `h`, mapping to and from
/// "plain" coordinates (`referencetransform`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReferenceTransform {
    exh: Vec3,
    eyh: Vec3,
    ezh: Vec3,
    ex_h: Vec3,
    ey_h: Vec3,
    ez_h: Vec3,
    rp: Point3,
    h: f64,
}

impl ReferenceTransform {
    /// Frame with origin `p1`, x-axis towards `p2`, y-axis in the plane of
    /// `p3`, and scale `h` (`Set`).
    pub fn new(p1: &Point3, p2: &Point3, p3: &Point3, h: f64) -> Self {
        let mut ex = *p2 - *p1;
        ex /= ex.length();
        let mut ey = *p3 - *p1;
        ey -= (ex * ey) * ex;
        ey /= ey.length();
        let ez = ex.cross(&ey);
        let ih = 1.0 / h;
        Self { exh: h * ex, eyh: h * ey, ezh: h * ez, ex_h: ih * ex, ey_h: ih * ey, ez_h: ih * ez, rp: *p1, h }
    }

    /// The scale `h`.
    pub fn h(&self) -> f64 {
        self.h
    }

    /// World to plain coordinates (`ToPlain`).
    pub fn to_plain(&self, p: &Point3) -> Point3 {
        let v = *p - self.rp;
        Point3::new(self.ex_h * v, self.ey_h * v, self.ez_h * v)
    }

    /// Plain to world coordinates (`FromPlain`).
    pub fn from_plain(&self, pp: &Point3) -> Point3 {
        let (exh, eyh, ezh) = (&self.exh, &self.eyh, &self.ezh);
        let v = Vec3::new(
            pp[0] * exh[0] + pp[1] * eyh[0] + pp[2] * ezh[0],
            pp[0] * exh[1] + pp[1] * eyh[1] + pp[2] * ezh[1],
            pp[0] * exh[2] + pp[1] * eyh[2] + pp[2] * ezh[2],
        );
        Point3::new(self.rp[0] + v[0], self.rp[1] + v[1], self.rp[2] + v[2])
    }
}

/// A cheap monotone substitute for `atan2`, mapping the full circle to
/// `[0, 4)` (`Fastatan2`).
pub fn fast_atan2(x: f64, y: f64) -> f64 {
    if y > 0.0 {
        if x > 0.0 {
            y / (x + y)
        } else {
            1.0 - x / (y - x)
        }
    } else if y < 0.0 {
        if x < 0.0 {
            2.0 + y / (x + y)
        } else {
            3.0 - x / (y - x)
        }
    } else if x >= 0.0 {
        0.0
    } else {
        2.0
    }
}

/// The polar angle of `v` in `[0, 2pi)`; 0 for the zero vector (`Angle(Vec<2>)`).
pub fn angle2(v: &Vec2) -> f64 {
    if v[0] == 0.0 && v[1] == 0.0 {
        return 0.0;
    }
    let ang = atan2(v[1], v[0]);
    if ang < 0.0 {
        ang + 2.0 * std::f64::consts::PI
    } else {
        ang
    }
}

/// [`fast_atan2`] of `v` (`FastAngle(Vec<2>)`).
pub fn fast_angle2(v: &Vec2) -> f64 {
    fast_atan2(v[0], v[1])
}

/// Counterclockwise angle from `v1` to `v2` in `[0, 2pi)` (`Angle(Vec<2>, Vec<2>)`).
pub fn angle2_between(v1: &Vec2, v2: &Vec2) -> f64 {
    let ang = angle2(v2) - angle2(v1);
    if ang < 0.0 {
        ang + 2.0 * std::f64::consts::PI
    } else {
        ang
    }
}

/// [`fast_atan2`]-based counterclockwise angle from `v1` to `v2` in `[0, 4)`
/// (`FastAngle(Vec<2>, Vec<2>)`).
pub fn fast_angle2_between(v1: &Vec2, v2: &Vec2) -> f64 {
    let ang = fast_angle2(v2) - fast_angle2(v1);
    if ang < 0.0 {
        ang + 4.0
    } else {
        ang
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solve_recovers_solution() {
        let c1 = Vec3::new(0.0, 1.0, 2.0);
        let c2 = Vec3::new(3.0, 1.0, 0.0);
        let c3 = Vec3::new(1.0, 0.0, 1.0);
        let x = Vec3::new(1.0, -2.0, 0.5);
        let rhs = x[0] * c1 + x[1] * c2 + x[2] * c3;
        let sol = solve_linear_system(&c1, &c2, &c3, &rhs).unwrap();
        assert!((sol - x).length() < 1e-14);
        assert!(solve_linear_system(&c1, &c1, &c3, &rhs).is_none());
    }

    #[test]
    fn reference_transform_round_trip() {
        let t = ReferenceTransform::new(
            &Point3::new(1.0, 0.0, 0.0),
            &Point3::new(2.0, 1.0, 0.0),
            &Point3::new(0.0, 3.0, 1.0),
            0.5,
        );
        let p = Point3::new(0.3, -1.0, 2.0);
        assert!((t.from_plain(&t.to_plain(&p)) - p).length() < 1e-14);
    }

    #[test]
    fn quadratic_function_is_squared_line_distance() {
        let f = QuadraticFunction3d::new(&Point3::new(0.0, 0.0, 1.0), &Vec3::new(1.0, 0.0, 0.0));
        assert!(f.eval(&Point3::new(5.0, 0.0, 1.0)).abs() < 1e-12);
        assert!((f.eval(&Point3::new(5.0, 2.0, 1.0)) - 4.0).abs() < 1e-12);
    }

    #[test]
    fn fast_atan2_is_monotone_on_circle() {
        let mut last = -1.0;
        for k in 0..64 {
            let a = k as f64 / 64.0 * 2.0 * std::f64::consts::PI;
            let f = fast_atan2(crate::math::libm::cos(a), crate::math::libm::sin(a));
            assert!(f > last, "k={k}");
            last = f;
        }
    }
}
