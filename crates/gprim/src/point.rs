//! Points and vectors in `D` dimensions.
//!
//! Port of `Point<D>` and `Vec<D>` from `geomobjects.hpp`, plus the operators of
//! `geomops.hpp` and the small helpers of `geomfuncs.hpp`. netgen distinguishes
//! points (positions) from vectors (differences), and so do we: `Point - Point`
//! is a [`Vector`], `Point + Vector` is a [`Point`], and `Point + Point` does not
//! compile.
//!
//! Every loop sums in the same order as upstream (index 0 first, starting from
//! `0.0`), so results are bit-identical to the C++ build as long as neither side
//! contracts `a*b+c` into an FMA (netgen builds with `-ffp-contract=off`).

use std::fmt;
use std::ops::{Add, AddAssign, Div, DivAssign, Index, IndexMut, Mul, MulAssign, Neg, Sub, SubAssign};

/// A position in `D`-dimensional space (`Point<D>` upstream).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Point<const D: usize>(pub [f64; D]);

/// A direction or difference in `D`-dimensional space (`Vec<D>` upstream).
///
/// Named `Vector` so that it does not shadow `std::vec::Vec`.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Vector<const D: usize>(pub [f64; D]);

/// `Point<2>`.
pub type Point2 = Point<2>;
/// `Point<3>`.
pub type Point3 = Point<3>;
/// `Vec<2>`.
pub type Vec2 = Vector<2>;
/// `Vec<3>`.
pub type Vec3 = Vector<3>;

macro_rules! common_impls {
    ($t:ident) => {
        impl<const D: usize> $t<D> {
            /// All coordinates set to `value` (`Point(T ax)` / `Vec(T ax)`).
            pub const fn splat(value: f64) -> Self {
                Self([value; D])
            }

            /// The coordinates as an array.
            pub const fn coords(&self) -> &[f64; D] {
                &self.0
            }
        }

        impl<const D: usize> Default for $t<D> {
            /// All zeros. (Upstream leaves coordinates uninitialized.)
            fn default() -> Self {
                Self([0.0; D])
            }
        }

        impl<const D: usize> Index<usize> for $t<D> {
            type Output = f64;
            #[inline]
            fn index(&self, i: usize) -> &f64 {
                &self.0[i]
            }
        }

        impl<const D: usize> IndexMut<usize> for $t<D> {
            #[inline]
            fn index_mut(&mut self, i: usize) -> &mut f64 {
                &mut self.0[i]
            }
        }

        impl<const D: usize> From<[f64; D]> for $t<D> {
            fn from(a: [f64; D]) -> Self {
                Self(a)
            }
        }

        impl<const D: usize> fmt::Display for $t<D> {
            /// Formats as `(x, y, z)`, like upstream's `operator<<`.
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                write!(f, "(")?;
                for (i, x) in self.0.iter().enumerate() {
                    if i > 0 {
                        write!(f, ", ")?;
                    }
                    write!(f, "{x}")?;
                }
                write!(f, ")")
            }
        }
    };
}

common_impls!(Point);
common_impls!(Vector);

impl Point<2> {
    /// `Point<2>(x, y)`.
    pub const fn new(x: f64, y: f64) -> Self {
        Self([x, y])
    }
}

impl Point<3> {
    /// `Point<3>(x, y, z)`.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self([x, y, z])
    }
}

impl Vector<2> {
    /// `Vec<2>(x, y)`.
    pub const fn new(x: f64, y: f64) -> Self {
        Self([x, y])
    }

    /// A vector normal to `self`: `(-y, x)` (`Vec<2>::GetNormal`).
    pub fn normal(&self) -> Self {
        Self([-self.0[1], self.0[0]])
    }
}

impl Vector<3> {
    /// `Vec<3>(x, y, z)`.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self([x, y, z])
    }

    /// A vector normal to `self`, not normalized (`Vec<3>::GetNormal`).
    ///
    /// See [`crate::geom3d::unit_normal`] for the normalized variant.
    pub fn normal(&self) -> Self {
        let x = &self.0;
        if x[0].abs() > x[2].abs() {
            Self([-x[1], x[0], 0.0])
        } else {
            Self([0.0, x[2], -x[1]])
        }
    }
}

impl<const D: usize> Point<D> {
    /// The vector from the origin to this point (`Vec<D>(const Point<D>&)`).
    pub fn to_vector(self) -> Vector<D> {
        Vector(self.0)
    }

    /// Componentwise minimum, in place (`SetToMin`).
    pub fn set_to_min(&mut self, q: &Self) {
        for i in 0..D {
            if q.0[i] < self.0[i] {
                self.0[i] = q.0[i];
            }
        }
    }

    /// Componentwise maximum, in place (`SetToMax`).
    pub fn set_to_max(&mut self, q: &Self) {
        for i in 0..D {
            if q.0[i] > self.0[i] {
                self.0[i] = q.0[i];
            }
        }
    }
}

impl<const D: usize> Vector<D> {
    /// The vector `p2 - p1` (`Vec<D>(p1, p2)`).
    pub fn between(p1: &Point<D>, p2: &Point<D>) -> Self {
        *p2 - *p1
    }

    /// The point at this offset from the origin (`Point<D>(const Vec<D>&)`).
    pub fn to_point(self) -> Point<D> {
        Point(self.0)
    }

    /// Squared Euclidean length (`Length2`, `Abs2`).
    #[inline]
    pub fn length2(&self) -> f64 {
        let mut l = 0.0;
        for i in 0..D {
            l += self.0[i] * self.0[i];
        }
        l
    }

    /// Euclidean length (`Length`, `Abs`).
    #[inline]
    pub fn length(&self) -> f64 {
        self.length2().sqrt()
    }

    /// Divides by `length + 1e-40` in place and returns `self` (`Normalize`).
    ///
    /// Upstream adds `1e-40` to avoid dividing by zero, so a zero vector stays
    /// zero instead of becoming NaN. Kept as is because results depend on it.
    pub fn normalize(&mut self) -> &mut Self {
        let l = self.length();
        for i in 0..D {
            self.0[i] /= l + 1e-40;
        }
        self
    }

    /// A normalized copy, see [`Vector::normalize`].
    pub fn normalized(mut self) -> Self {
        self.normalize();
        self
    }

    /// Scalar product (`operator*(Vec, Vec)`).
    #[inline]
    pub fn dot(&self, other: &Self) -> f64 {
        let mut sum = 0.0;
        for i in 0..D {
            sum += self.0[i] * other.0[i];
        }
        sum
    }
}

impl Vector<3> {
    /// Cross product (`Cross`).
    #[inline]
    pub fn cross(&self, v2: &Self) -> Self {
        let (a, b) = (&self.0, &v2.0);
        Self([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])
    }
}

impl Vector<2> {
    /// The scalar 2D cross product `v1 x v2` (`Cross2`).
    #[inline]
    pub fn cross(&self, v2: &Self) -> f64 {
        self.0[0] * v2.0[1] - self.0[1] * v2.0[0]
    }
}

/// Euclidean distance (`Dist`).
#[inline]
pub fn dist<const D: usize>(a: &Point<D>, b: &Point<D>) -> f64 {
    (*a - *b).length()
}

/// Squared Euclidean distance (`Dist2`).
#[inline]
pub fn dist2<const D: usize>(a: &Point<D>, b: &Point<D>) -> f64 {
    (*a - *b).length2()
}

/// Midpoint of two points (`Center(a, b)`).
pub fn center2<const D: usize>(a: &Point<D>, b: &Point<D>) -> Point<D> {
    Point(std::array::from_fn(|i| 0.5 * (a.0[i] + b.0[i])))
}

/// Centroid of three points (`Center(a, b, c)`).
pub fn center3<const D: usize>(a: &Point<D>, b: &Point<D>, c: &Point<D>) -> Point<D> {
    Point(std::array::from_fn(|i| (1.0 / 3.0) * (a.0[i] + b.0[i] + c.0[i])))
}

/// Centroid of four points (`Center(a, b, c, d)`).
pub fn center4<const D: usize>(a: &Point<D>, b: &Point<D>, c: &Point<D>, d: &Point<D>) -> Point<D> {
    Point(std::array::from_fn(|i| (1.0 / 4.0) * (a.0[i] + b.0[i] + c.0[i] + d.0[i])))
}

/// Are the points clockwise? (`CW`)
pub fn cw(p1: &Point2, p2: &Point2, p3: &Point2) -> bool {
    (*p2 - *p1).cross(&(*p3 - *p2)) < 0.0
}

/// Are the points counterclockwise? (`CCW`)
pub fn ccw(p1: &Point2, p2: &Point2, p3: &Point2) -> bool {
    (*p2 - *p1).cross(&(*p3 - *p2)) > 0.0
}

/// Are the points strictly counterclockwise, relative to `eps`? (`CCW(p1, p2, p3, eps)`)
pub fn ccw_eps(p1: &Point2, p2: &Point2, p3: &Point2, eps: f64) -> bool {
    let v1 = *p2 - *p1;
    let v2 = *p3 - *p2;
    v1.cross(&v2) > eps * eps * crate::max2(v1.length2(), v2.length2())
}

/// Determinant of the 3x3 matrix with the given columns (`Determinant`).
pub fn determinant(col1: &Vec3, col2: &Vec3, col3: &Vec3) -> f64 {
    let (c1, c2, c3) = (&col1.0, &col2.0, &col3.0);
    c1[0] * (c2[1] * c3[2] - c2[2] * c3[1])
        + c1[1] * (c2[2] * c3[0] - c2[0] * c3[2])
        + c1[2] * (c2[0] * c3[1] - c2[1] * c3[0])
}

// ---- operators (geomops.hpp) ----

impl<const D: usize> Add for Vector<D> {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] + b.0[i]))
    }
}

impl<const D: usize> Sub for Vector<D> {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] - b.0[i]))
    }
}

impl<const D: usize> Neg for Vector<D> {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self(std::array::from_fn(|i| -self.0[i]))
    }
}

impl<const D: usize> Add<Vector<D>> for Point<D> {
    type Output = Self;
    #[inline]
    fn add(self, b: Vector<D>) -> Self {
        Self(std::array::from_fn(|i| self.0[i] + b.0[i]))
    }
}

impl<const D: usize> Sub<Vector<D>> for Point<D> {
    type Output = Self;
    #[inline]
    fn sub(self, b: Vector<D>) -> Self {
        Self(std::array::from_fn(|i| self.0[i] - b.0[i]))
    }
}

impl<const D: usize> Sub for Point<D> {
    type Output = Vector<D>;
    #[inline]
    fn sub(self, b: Self) -> Vector<D> {
        Vector(std::array::from_fn(|i| self.0[i] - b.0[i]))
    }
}

/// `s * v`
impl<const D: usize> Mul<Vector<D>> for f64 {
    type Output = Vector<D>;
    #[inline]
    fn mul(self, b: Vector<D>) -> Vector<D> {
        Vector(std::array::from_fn(|i| self * b.0[i]))
    }
}

/// `v * s`, computed as `s * v[i]` like upstream.
impl<const D: usize> Mul<f64> for Vector<D> {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        Self(std::array::from_fn(|i| s * self.0[i]))
    }
}

/// Scalar product.
impl<const D: usize> Mul for Vector<D> {
    type Output = f64;
    #[inline]
    fn mul(self, b: Self) -> f64 {
        self.dot(&b)
    }
}

impl<const D: usize> AddAssign for Vector<D> {
    #[inline]
    fn add_assign(&mut self, b: Self) {
        for i in 0..D {
            self.0[i] += b.0[i];
        }
    }
}

impl<const D: usize> SubAssign for Vector<D> {
    #[inline]
    fn sub_assign(&mut self, b: Self) {
        for i in 0..D {
            self.0[i] -= b.0[i];
        }
    }
}

impl<const D: usize> MulAssign<f64> for Vector<D> {
    #[inline]
    fn mul_assign(&mut self, s: f64) {
        for i in 0..D {
            self.0[i] *= s;
        }
    }
}

impl<const D: usize> DivAssign<f64> for Vector<D> {
    #[inline]
    fn div_assign(&mut self, s: f64) {
        for i in 0..D {
            self.0[i] /= s;
        }
    }
}

impl<const D: usize> Div<f64> for Vector<D> {
    type Output = Self;
    #[inline]
    fn div(mut self, s: f64) -> Self {
        self /= s;
        self
    }
}

impl<const D: usize> AddAssign<Vector<D>> for Point<D> {
    #[inline]
    fn add_assign(&mut self, b: Vector<D>) {
        for i in 0..D {
            self.0[i] += b.0[i];
        }
    }
}

impl<const D: usize> SubAssign<Vector<D>> for Point<D> {
    #[inline]
    fn sub_assign(&mut self, b: Vector<D>) {
        for i in 0..D {
            self.0[i] -= b.0[i];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn point_vector_algebra() {
        let p = Point3::new(1.0, 2.0, 3.0);
        let q = Point3::new(4.0, 6.0, 3.0);
        let v = q - p;
        assert_eq!(v, Vec3::new(3.0, 4.0, 0.0));
        assert_eq!(v.length(), 5.0);
        assert_eq!(p + v, q);
        assert_eq!(dist(&p, &q), 5.0);
        assert_eq!(2.0 * v, v * 2.0);
        assert_eq!(v * v, 25.0);
    }

    #[test]
    fn normalize_zero_vector_stays_zero() {
        let mut v = Vec3::splat(0.0);
        v.normalize();
        assert_eq!(v, Vec3::splat(0.0));
    }

    #[test]
    fn cross_is_orthogonal() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let b = Vec3::new(-2.0, 0.5, 4.0);
        let c = a.cross(&b);
        assert_eq!(c.dot(&a), 0.0);
        assert_eq!(c.dot(&b), 0.0);
    }

    #[test]
    fn orientation() {
        let a = Point2::new(0.0, 0.0);
        let b = Point2::new(1.0, 0.0);
        let c = Point2::new(0.0, 1.0);
        assert!(ccw(&a, &b, &c));
        assert!(cw(&a, &c, &b));
        assert!(!ccw(&a, &b, &Point2::new(2.0, 0.0)));
    }

    #[test]
    fn display_matches_upstream() {
        assert_eq!(Point3::new(1.0, 2.5, -3.0).to_string(), "(1, 2.5, -3)");
    }
}
