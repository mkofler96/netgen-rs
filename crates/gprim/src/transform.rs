//! Affine transformations (`Transformation<D>` from `transform3d.hpp` /
//! `transform3d.cpp`).
//!
//! The legacy `Transformation3d` class is not ported: nothing outside gprim
//! uses it.

use std::fmt;

use crate::mat::{Inverse, Mat};
use crate::math::sincos;
use crate::point::{Point, Point3, Vec3, Vector};

/// The affine map `p -> m p + v` (`Transformation<D>` upstream).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Transformation<const D: usize> {
    m: Mat<D, D>,
    v: Vector<D>,
}

impl<const D: usize> Default for Transformation<D> {
    /// The zero map (`m = 0, v = 0`), like upstream's default constructor.
    fn default() -> Self {
        Self { m: Mat::splat(0.0), v: Vector::splat(0.0) }
    }
}

impl<const D: usize> Transformation<D> {
    /// The map with matrix `m` and offset `v`.
    pub fn new(m: Mat<D, D>, v: Vector<D>) -> Self {
        Self { m, v }
    }

    /// Translation by `translate`.
    pub fn translation(translate: Vector<D>) -> Self {
        Self { m: Mat::identity(), v: translate }
    }

    /// The linear part (`GetMatrix`).
    pub fn matrix(&self) -> &Mat<D, D> {
        &self.m
    }

    /// The linear part, mutable.
    pub fn matrix_mut(&mut self) -> &mut Mat<D, D> {
        &mut self.m
    }

    /// The offset (`GetVector`).
    pub fn vector(&self) -> &Vector<D> {
        &self.v
    }

    /// The offset, mutable.
    pub fn vector_mut(&mut self) -> &mut Vector<D> {
        &mut self.v
    }

    /// `ta x tb`, i.e. first `tb`, then `ta` (`Combine`).
    pub fn combine(ta: &Self, tb: &Self) -> Self {
        Self { v: ta.v + ta.m * tb.v, m: ta.m * tb.m }
    }

    /// Applies the map to a point (`Transform(Point)`).
    pub fn apply(&self, p: &Point<D>) -> Point<D> {
        (self.v + self.m * p.to_vector()).to_point()
    }

    /// Applies only the linear part to a vector (`Transform(Vec)`).
    pub fn apply_vec(&self, v: &Vector<D>) -> Vector<D> {
        self.m * *v
    }
}

impl<const D: usize> Transformation<D>
where
    Mat<D, D>: Inverse<Output = Mat<D, D>>,
{
    /// The inverse map (`CalcInverse`). A singular matrix gives a zero matrix.
    pub fn inverse(&self) -> Self {
        let m = self.m.inverse();
        Self { m, v: m * (-self.v) }
    }
}

impl Transformation<3> {
    /// Rotation by `alpha` about coordinate axis `dir` (1 = x, 2 = y, 3 = z)
    /// (`SetAxisRotation`).
    ///
    /// # Panics
    ///
    /// If `dir` is not 1, 2 or 3.
    pub fn axis_rotation(dir: usize, alpha: f64) -> Self {
        assert!((1..=3).contains(&dir), "axis_rotation: dir must be 1, 2 or 3, got {dir}");
        let (si, co) = sincos(alpha);
        let dir = dir - 1;
        let pos1 = (dir + 1) % 3;
        let pos2 = (dir + 2) % 3;
        let mut m = Mat::splat(0.0);
        m[(dir, dir)] = 1.0;
        m[(pos1, pos1)] = co;
        m[(pos2, pos2)] = co;
        m[(pos1, pos2)] = si;
        m[(pos2, pos1)] = -si;
        Self { m, v: Vector::splat(0.0) }
    }

    /// Rotation about center `c` by Euler angles: `alpha` about z, then `beta`
    /// about x, then `gamma` about z (`Transformation(c, alpha, beta, gamma)`).
    pub fn euler_rotation(c: &Point3, alpha: f64, beta: f64, gamma: f64) -> Self {
        let vc = c.to_vector();
        let tc = Self::translation(vc);
        let tcinv = Self::translation(-vc);
        let r1 = Self::axis_rotation(3, alpha);
        let r2 = Self::axis_rotation(1, beta);
        let r3 = Self::axis_rotation(3, gamma);
        let ht = Self::combine(&tc, &r3);
        let ht2 = Self::combine(&ht, &r2);
        let ht = Self::combine(&ht2, &r1);
        Self::combine(&ht, &tcinv)
    }

    /// Rotation by `angle` about the axis through `c` with direction `axes`
    /// (`Transformation(c, axes, angle)`).
    ///
    /// Quirk kept from upstream: the frame vector `n1 = naxes.normal()` is not
    /// normalized, so the result is an exact rotation only when `n1` happens to
    /// have unit length (e.g. axes along a coordinate axis). The rotation sense
    /// is clockwise about `axes` (`m = ... + sin * (n2 n1^T - n1 n2^T)`).
    pub fn axis_angle_rotation(c: &Point3, axes: &Vec3, angle: f64) -> Self {
        let vc = c.to_vector();
        let tc = Self::translation(vc);
        let tcinv = Self::translation(-vc);

        let mut naxes = *axes;
        naxes.normalize();
        let n1 = naxes.normal();
        let n2 = naxes.cross(&n1);
        let (si, co) = sincos(angle);
        let mut r = Self::default();
        for i in 0..3 {
            for j in 0..3 {
                r.m[(i, j)] =
                    naxes[i] * naxes[j] + co * (n1[i] * n1[j] + n2[i] * n2[j]) + si * (n2[i] * n1[j] - n2[j] * n1[i]);
            }
        }
        let ht = Self::combine(&tc, &r);
        Self::combine(&ht, &tcinv)
    }

    /// The map taking the unit tet `(0, e_x, e_y, e_z)` to `pp`
    /// (`Transformation(const Point<D>* pp)`).
    pub fn from_tet(pp: [&Point3; 4]) -> Self {
        let v = pp[0].to_vector();
        let mut m = Mat::splat(0.0);
        for i in 1..=3 {
            for j in 0..3 {
                m[(j, i - 1)] = pp[i][j] - pp[0][j];
            }
        }
        Self { m, v }
    }
}

impl<const D: usize> fmt::Display for Transformation<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "m = {}", self.m)?;
        writeln!(f, "v = {}", self.v)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotation_then_inverse_is_identity() {
        // axis along z, so upstream's unnormalized frame vector has unit length
        let t = Transformation::<3>::axis_angle_rotation(&Point3::new(1.0, 2.0, 3.0), &Vec3::new(0.0, 0.0, 2.0), 0.7);
        let p = Point3::new(-1.0, 0.5, 4.0);
        let q = t.inverse().apply(&t.apply(&p));
        assert!((q - p).length() < 1e-14);
    }

    #[test]
    fn axis_rotation_rotates() {
        let t = Transformation::<3>::axis_rotation(3, std::f64::consts::FRAC_PI_2);
        let q = t.apply(&Point3::new(1.0, 0.0, 0.0));
        // upstream's convention: m(pos1,pos2) = +sin, so x maps to -y
        assert!((q - Point3::new(0.0, -1.0, 0.0)).length() < 1e-15, "{q}");
    }

    #[test]
    fn from_tet_maps_corners() {
        let pp = [Point3::new(1., 1., 1.), Point3::new(2., 1., 1.), Point3::new(1., 3., 1.), Point3::new(1., 1., 4.)];
        let t = Transformation::<3>::from_tet([&pp[0], &pp[1], &pp[2], &pp[3]]);
        assert_eq!(t.apply(&Point3::new(0., 0., 1.)), pp[3]);
    }
}
