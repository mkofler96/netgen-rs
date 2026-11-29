//! Small dense matrices (`Mat<H,W>` from `geomobjects.hpp`) with the products,
//! inverses and determinants of `geomops.hpp`, `geomfuncs.hpp` and
//! `geomfuncs.cpp`.

use std::fmt;
use std::ops::{Index, IndexMut, Mul};

use crate::math::{acos, cos};
use crate::point::{Vec3, Vector};

/// An `H` x `W` matrix of `f64`, row-major (`Mat<H,W>` upstream).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Mat<const H: usize, const W: usize = H>(pub [[f64; W]; H]);

/// `Mat<2,2>`.
pub type Mat2 = Mat<2, 2>;
/// `Mat<3,3>`.
pub type Mat3 = Mat<3, 3>;

impl<const H: usize, const W: usize> Default for Mat<H, W> {
    fn default() -> Self {
        Self::splat(0.0)
    }
}

impl<const H: usize, const W: usize> Mat<H, W> {
    /// All entries set to `s` (`Mat::operator=(T s)`).
    pub const fn splat(s: f64) -> Self {
        Self([[s; W]; H])
    }

    /// Column `i` (`Col`).
    pub fn col(&self, i: usize) -> Vector<H> {
        Vector(std::array::from_fn(|j| self.0[j][i]))
    }

    /// Row `i` (`Row`).
    pub fn row(&self, i: usize) -> Vector<W> {
        Vector(self.0[i])
    }

    /// The transpose (`Trans`).
    pub fn transpose(&self) -> Mat<W, H> {
        Mat(std::array::from_fn(|j| std::array::from_fn(|i| self.0[i][j])))
    }
}

impl<const D: usize> Mat<D, D> {
    /// The identity matrix.
    pub fn identity() -> Self {
        let mut m = Self::splat(0.0);
        for i in 0..D {
            m.0[i][i] = 1.0;
        }
        m
    }
}

impl<const H: usize, const W: usize> Index<(usize, usize)> for Mat<H, W> {
    type Output = f64;
    #[inline]
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.0[i][j]
    }
}

impl<const H: usize, const W: usize> IndexMut<(usize, usize)> for Mat<H, W> {
    #[inline]
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.0[i][j]
    }
}

/// Matrix-vector product. Sums `m(i,0)*v(0) + m(i,1)*v(1) + ...` starting from
/// `0.0`, like upstream.
impl<const H: usize, const W: usize> Mul<Vector<W>> for Mat<H, W> {
    type Output = Vector<H>;
    #[inline]
    fn mul(self, v: Vector<W>) -> Vector<H> {
        Vector(std::array::from_fn(|i| {
            let mut sum = 0.0;
            for j in 0..W {
                sum += self.0[i][j] * v.0[j];
            }
            sum
        }))
    }
}

/// Matrix-matrix product.
impl<const H: usize, const K: usize, const W: usize> Mul<Mat<K, W>> for Mat<H, K> {
    type Output = Mat<H, W>;
    #[inline]
    fn mul(self, b: Mat<K, W>) -> Mat<H, W> {
        Mat(std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let mut sum = 0.0;
                for k in 0..K {
                    sum += self.0[i][k] * b.0[k][j];
                }
                sum
            })
        }))
    }
}

impl<const H: usize, const W: usize> fmt::Display for Mat<H, W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "(")?;
        for row in &self.0 {
            for x in row {
                write!(f, "{x}   ")?;
            }
            writeln!(f)?;
        }
        Ok(())
    }
}

/// Matrices with a (pseudo-)inverse, mirroring upstream's `CalcInverse`
/// overloads.
pub trait Inverse {
    /// The type of the inverse (`Mat<W,H>` for `Mat<H,W>`).
    type Output;

    /// The (pseudo-)inverse.
    ///
    /// For square matrices a singular input gives the zero matrix, like
    /// upstream. The 2x3 and 3x2 pseudo-inverses don't check for singularity.
    fn inverse(&self) -> Self::Output;
}

impl Mat<2, 2> {
    /// Determinant (`Det(Mat<2,2>)`).
    pub fn det(&self) -> f64 {
        let m = &self.0;
        m[0][0] * m[1][1] - m[0][1] * m[1][0]
    }
}

impl Inverse for Mat<2, 2> {
    type Output = Mat<2, 2>;
    fn inverse(&self) -> Self {
        let m = &self.0;
        let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        if det == 0.0 {
            return Self::splat(0.0);
        }
        let idet = 1.0 / det;
        Mat([[idet * m[1][1], -idet * m[0][1]], [-idet * m[1][0], idet * m[0][0]]])
    }
}

impl Mat<3, 3> {
    /// Determinant (`Det(Mat<3,3>)`).
    pub fn det(&self) -> f64 {
        let m = &self.0;
        m[0][0] * m[1][1] * m[2][2] + m[1][0] * m[2][1] * m[0][2] + m[2][0] * m[0][1] * m[1][2]
            - m[0][0] * m[2][1] * m[1][2]
            - m[1][0] * m[0][1] * m[2][2]
            - m[2][0] * m[1][1] * m[0][2]
    }

    /// Eigenvalues of a symmetric matrix, via the trigonometric form of
    /// Cardano's formula (`EigenValues`). Not sorted.
    ///
    /// Evaluates `(...) / 3. * a` left to right, exactly like upstream's
    /// `(...) / 3.*a` with `a = -1`.
    pub fn eigenvalues(&self) -> Vec3 {
        let m = &self.0;
        let pi = std::f64::consts::PI;
        let sqr = |x: f64| x * x;
        let a = -1.0;
        let b = m[0][0] + m[1][1] + m[2][2];
        let c =
            -(m[0][0] * m[2][2] + m[1][1] * m[2][2] + m[0][0] * m[1][1] - sqr(m[0][1]) - sqr(m[0][2]) - sqr(m[1][2]));
        let d = self.det();
        let p = 3. * a * c - sqr(b);
        let q = 27. * sqr(a) * d - 9. * a * b * c + 2. * sqr(b) * b;
        let arg = acos((-q / 2.0) / (-(p * p * p)).sqrt());
        Vec3::new(
            (2. * (-p).sqrt() * cos(arg / 3.) - b) / 3. * a,
            (-2. * (-p).sqrt() * cos(arg / 3. + pi / 3.) - b) / 3. * a,
            (-2. * (-p).sqrt() * cos(arg / 3. - pi / 3.) - b) / 3. * a,
        )
    }
}

impl Inverse for Mat<3, 3> {
    type Output = Mat<3, 3>;
    fn inverse(&self) -> Self {
        let det = self.det();
        if det == 0.0 {
            return Self::splat(0.0);
        }
        let m = &self.0;
        let idet = 1.0 / det;
        let mut inv = Self::splat(0.0);
        inv.0[0][0] = idet * (m[1][1] * m[2][2] - m[1][2] * m[2][1]);
        inv.0[1][0] = -idet * (m[1][0] * m[2][2] - m[1][2] * m[2][0]);
        inv.0[2][0] = idet * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        inv.0[0][1] = -idet * (m[0][1] * m[2][2] - m[0][2] * m[2][1]);
        inv.0[1][1] = idet * (m[0][0] * m[2][2] - m[0][2] * m[2][0]);
        inv.0[2][1] = -idet * (m[0][0] * m[2][1] - m[0][1] * m[2][0]);
        inv.0[0][2] = idet * (m[0][1] * m[1][2] - m[0][2] * m[1][1]);
        inv.0[1][2] = -idet * (m[0][0] * m[1][2] - m[0][2] * m[1][0]);
        inv.0[2][2] = idet * (m[0][0] * m[1][1] - m[0][1] * m[1][0]);
        inv
    }
}

impl Inverse for Mat<2, 3> {
    type Output = Mat<3, 2>;
    /// Right pseudo-inverse via cross products (`CalcInverse(Mat<2,3>, Mat<3,2>)`).
    fn inverse(&self) -> Mat<3, 2> {
        let a0 = self.row(0);
        let a1 = self.row(1);
        let n = a0.cross(&a1);
        let d0 = a1.cross(&n);
        let d1 = a0.cross(&n);
        let s0 = 1.0 / (a0 * d0);
        let s1 = 1.0 / (a1 * d1);
        Mat(std::array::from_fn(|i| [s0 * d0[i], s1 * d1[i]]))
    }
}

impl Inverse for Mat<3, 2> {
    type Output = Mat<2, 3>;
    /// Left pseudo-inverse `(m^T m)^-1 m^T` (`CalcInverse(Mat<3,2>, Mat<2,3>)`).
    fn inverse(&self) -> Mat<2, 3> {
        let a = self.transpose() * *self;
        a.inverse() * self.transpose()
    }
}

impl<const D: usize> Mat<D, D>
where
    Mat<D, D>: Inverse<Output = Mat<D, D>>,
{
    /// Solves `self * sol = rhs` via the explicit inverse (`Mat::Solve`).
    pub fn solve(&self, rhs: &Vector<D>) -> Vector<D> {
        self.inverse() * *rhs
    }
}

impl Mat<2, 3> {
    /// The minimum-norm solution of the underdetermined system
    /// `self * x = rhs` (`StableSolve`).
    pub fn stable_solve(&self, rhs: &Vector<2>) -> Vec3 {
        let a0 = self.row(0);
        let a1 = self.row(1);
        let n = a0.cross(&a1);
        let d0 = a1.cross(&n);
        let d1 = a0.cross(&n);
        let alpha = rhs[0] / (a0 * d0);
        let beta = rhs[1] / (a1 * d1);
        alpha * d0 + beta * d1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_times_matrix_is_identity() {
        let m: Mat3 = Mat([[2.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 4.0]]);
        let p = m * m.inverse();
        for i in 0..3 {
            for j in 0..3 {
                let e = if i == j { 1.0 } else { 0.0 };
                assert!((p[(i, j)] - e).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn singular_inverse_is_zero() {
        let m: Mat2 = Mat([[1.0, 2.0], [2.0, 4.0]]);
        assert_eq!(m.inverse(), Mat2::splat(0.0));
    }

    #[test]
    fn pseudo_inverses() {
        let m = Mat::<2, 3>([[1.0, 0.0, 1.0], [0.0, 2.0, 1.0]]);
        let p = m * m.inverse();
        assert!((p[(0, 0)] - 1.0).abs() < 1e-14 && p[(0, 1)].abs() < 1e-14);
        let t = m.transpose();
        let q = t.inverse() * t;
        assert!((q[(1, 1)] - 1.0).abs() < 1e-14 && q[(1, 0)].abs() < 1e-14);
    }

    #[test]
    fn eigenvalues_of_diagonal() {
        let m: Mat3 = Mat([[3.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]]);
        let mut ev = m.eigenvalues().0;
        ev.sort_by(f64::total_cmp);
        for (got, want) in ev.iter().zip([1.0, 2.0, 3.0]) {
            assert!((got - want).abs() < 1e-12, "{ev:?}");
        }
    }
}
