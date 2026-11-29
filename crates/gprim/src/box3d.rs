//! The legacy axis-parallel box `Box3d` (`geom3d.hpp` / `geom3d.cpp`).
//!
//! It differs from [`crate::BBox`] in details that matter for bit-identical
//! results: [`Box3d::corner`] is 1-based, and [`Box3d::increase_rel`] ignores
//! its argument and grows each side by half the extent (quirks kept from
//! upstream). The volume mesher's rules and front use it.

use crate::point::Point3;
use crate::{max2, min2};

/// An axis-parallel box (`Box3d`).
#[derive(Clone, Copy, PartialEq, Debug, Default)]
pub struct Box3d {
    minx: [f64; 3],
    maxx: [f64; 3],
}

impl Box3d {
    /// The box with the given extents (`Box3d(minx, maxx, miny, ...)`).
    pub fn new(aminx: f64, amaxx: f64, aminy: f64, amaxy: f64, aminz: f64, amaxz: f64) -> Self {
        Self { minx: [aminx, aminy, aminz], maxx: [amaxx, amaxy, amaxz] }
    }

    /// The smallest box containing `p1` and `p2` (`Box3d(p1, p2)`).
    pub fn from_points(p1: &Point3, p2: &Point3) -> Self {
        Self { minx: std::array::from_fn(|i| min2(p1[i], p2[i])), maxx: std::array::from_fn(|i| max2(p1[i], p2[i])) }
    }

    /// The degenerate box of `p` (a box after `SetPoint(p)`).
    pub fn from_point(p: &Point3) -> Self {
        let mut b = Self::default();
        b.set_point(p);
        b
    }

    /// Lower corner (`PMin`).
    pub fn pmin(&self) -> Point3 {
        Point3::new(self.minx[0], self.minx[1], self.minx[2])
    }

    /// Upper corner (`PMax`).
    pub fn pmax(&self) -> Point3 {
        Point3::new(self.maxx[0], self.maxx[1], self.maxx[2])
    }

    /// Minimum in coordinate `i` (1-based, `Mini`).
    pub fn mini(&self, i: usize) -> f64 {
        self.minx[i - 1]
    }

    /// Maximum in coordinate `i` (1-based, `Maxi`).
    pub fn maxi(&self, i: usize) -> f64 {
        self.maxx[i - 1]
    }

    /// Corner `i`, 1-based: bit `k` of `i - 1` picks the maximum in
    /// coordinate `k` (`GetPointNr`).
    pub fn corner(&self, i: usize) -> Point3 {
        let i = i - 1;
        Point3::new(
            if i & 1 != 0 { self.maxx[0] } else { self.minx[0] },
            if i & 2 != 0 { self.maxx[1] } else { self.minx[1] },
            if i & 4 != 0 { self.maxx[2] } else { self.minx[2] },
        )
    }

    /// Moves every side out by `d` (`Increase`).
    pub fn increase(&mut self, d: f64) {
        for i in 0..3 {
            self.minx[i] -= d;
            self.maxx[i] += d;
        }
    }

    /// Grows every side by half the extent, whatever `rel` is
    /// (`IncreaseRel`; upstream ignores the argument).
    pub fn increase_rel(&mut self, _rel: f64) {
        for i in 0..3 {
            let d = 0.5 * (self.maxx[i] - self.minx[i]);
            self.minx[i] -= d;
            self.maxx[i] += d;
        }
    }

    /// Do the closed boxes intersect? (`Intersect`)
    pub fn intersects(&self, b: &Box3d) -> bool {
        !(0..3).any(|i| self.minx[i] > b.maxx[i] || self.maxx[i] < b.minx[i])
    }

    /// Is `p` in the closed box? (`IsIn`)
    pub fn contains(&self, p: &Point3) -> bool {
        (0..3).all(|i| self.minx[i] <= p[i] && self.maxx[i] >= p[i])
    }

    /// Resets to the degenerate box of `p` (`SetPoint`).
    pub fn set_point(&mut self, p: &Point3) {
        for i in 0..3 {
            self.minx[i] = p[i];
            self.maxx[i] = p[i];
        }
    }

    /// Grows to contain `p` (`AddPoint`).
    pub fn add_point(&mut self, p: &Point3) {
        for i in 0..3 {
            if p[i] < self.minx[i] {
                self.minx[i] = p[i];
            }
            if p[i] > self.maxx[i] {
                self.maxx[i] = p[i];
            }
        }
    }

    /// Grows to contain `b` (`operator+=`).
    pub fn add_box(&mut self, b: &Box3d) {
        for i in 0..3 {
            self.minx[i] = min2(self.minx[i], b.minx[i]);
            self.maxx[i] = max2(self.maxx[i], b.maxx[i]);
        }
    }

    /// Centre (`CalcCenter`).
    pub fn center(&self) -> Point3 {
        Point3::new(
            0.5 * (self.minx[0] + self.maxx[0]),
            0.5 * (self.minx[1] + self.maxx[1]),
            0.5 * (self.minx[2] + self.maxx[2]),
        )
    }

    /// Length of the diagonal (`CalcDiam`).
    pub fn diam(&self) -> f64 {
        let s = |i: usize| (self.maxx[i] - self.minx[i]) * (self.maxx[i] - self.minx[i]);
        (s(0) + s(1) + s(2)).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn increase_rel_ignores_its_argument() {
        let mut b = Box3d::from_points(&Point3::new(0.0, 0.0, 0.0), &Point3::new(2.0, 2.0, 2.0));
        b.increase_rel(1e-8);
        assert_eq!(b.pmin(), Point3::splat(-1.0));
        assert_eq!(b.corner(8), Point3::splat(3.0));
        assert!(b.contains(&Point3::splat(2.5)));
    }
}
