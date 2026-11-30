//! Axis-aligned bounding boxes (`Box<D>` and `BoxSphere<D>` from
//! `geomobjects.hpp`).

use std::fmt;

use crate::point::{dist, Point};
use crate::{max2, min2};

/// An axis-aligned box, closed on all sides (`Box<D>` upstream).
///
/// Named `BBox` so that it does not shadow `std::boxed::Box`.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct BBox<const D: usize> {
    pmin: Point<D>,
    pmax: Point<D>,
}

impl<const D: usize> BBox<D> {
    /// The degenerate box containing only `p`.
    pub fn from_point(p: Point<D>) -> Self {
        Self { pmin: p, pmax: p }
    }

    /// The smallest box containing `p1` and `p2`.
    pub fn new(p1: Point<D>, p2: Point<D>) -> Self {
        Self {
            pmin: Point(std::array::from_fn(|i| min2(p1[i], p2[i]))),
            pmax: Point(std::array::from_fn(|i| max2(p1[i], p2[i]))),
        }
    }

    /// The smallest box containing three points.
    pub fn from_points3(p1: Point<D>, p2: Point<D>, p3: Point<D>) -> Self {
        let mut b = Self::new(p1, p2);
        b.add(&p3);
        b
    }

    /// The smallest box containing all `points`, or the empty box for none.
    pub fn from_points<'a>(points: impl IntoIterator<Item = &'a Point<D>>) -> Self {
        let mut b = Self::empty();
        for p in points {
            b.add(p);
        }
        b
    }

    /// The empty box: `pmin = 1e99`, `pmax = -1e99` (`Box(EMPTY_BOX)`).
    ///
    /// Adding a point to it gives the degenerate box of that point.
    pub fn empty() -> Self {
        Self { pmin: Point::splat(1e99), pmax: Point::splat(-1e99) }
    }

    /// Lower corner.
    pub fn pmin(&self) -> &Point<D> {
        &self.pmin
    }

    /// Upper corner.
    pub fn pmax(&self) -> &Point<D> {
        &self.pmax
    }

    /// Resets to the degenerate box containing only `p` (`Set`).
    pub fn set(&mut self, p: &Point<D>) {
        self.pmin = *p;
        self.pmax = *p;
    }

    /// Grows the box to contain `p` (`Add`).
    pub fn add(&mut self, p: &Point<D>) {
        for i in 0..D {
            if p[i] < self.pmin[i] {
                self.pmin[i] = p[i];
            }
            if p[i] > self.pmax[i] {
                self.pmax[i] = p[i];
            }
        }
    }

    /// The center point.
    pub fn center(&self) -> Point<D> {
        Point(std::array::from_fn(|i| 0.5 * (self.pmin[i] + self.pmax[i])))
    }

    /// Length of the diagonal (`Diam`).
    pub fn diam(&self) -> f64 {
        (self.pmax - self.pmin).length()
    }

    /// Corner number `nr`: bit `i` of `nr` picks `pmax` (1) or `pmin` (0) in
    /// coordinate `i` (`GetPointNr`, 0-based).
    pub fn corner(&self, nr: usize) -> Point<D> {
        let mut nr = nr;
        Point(std::array::from_fn(|i| {
            let x = if nr & 1 != 0 { self.pmax[i] } else { self.pmin[i] };
            nr >>= 1;
            x
        }))
    }

    /// Do the closed boxes intersect? (`Intersect`)
    pub fn intersects(&self, box2: &Self) -> bool {
        for i in 0..D {
            if self.pmin[i] > box2.pmax[i] || self.pmax[i] < box2.pmin[i] {
                return false;
            }
        }
        true
    }

    /// Is `p` in the closed box? (`IsIn`)
    pub fn contains(&self, p: &Point<D>) -> bool {
        for i in 0..D {
            if p[i] < self.pmin[i] || p[i] > self.pmax[i] {
                return false;
            }
        }
        true
    }

    /// Is `p` in the box enlarged by `eps` on every side? (`IsIn(p, eps)`)
    pub fn contains_eps(&self, p: &Point<D>, eps: f64) -> bool {
        for i in 0..D {
            if p[i] < self.pmin[i] - eps || p[i] > self.pmax[i] + eps {
                return false;
            }
        }
        true
    }

    /// Moves every side outwards by `dist` (`Increase`).
    pub fn increase(&mut self, dist: f64) {
        for i in 0..D {
            self.pmin[i] -= dist;
            self.pmax[i] += dist;
        }
    }

    /// Scales about the center by `factor` (`Scale`).
    pub fn scale(&mut self, factor: f64) {
        let center = self.center();
        self.pmin = center + factor * (self.pmin - center);
        self.pmax = center + factor * (self.pmax - center);
    }
}

impl<const D: usize> fmt::Display for BBox<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} - {}", self.pmin, self.pmax)
    }
}

/// A box that caches its center, diameter and smallest side length, used for
/// octree-style subdivision (`BoxSphere<D>` upstream).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct BoxSphere<const D: usize> {
    bbox: BBox<D>,
    c: Point<D>,
    diam: f64,
    inner: f64,
}

impl<const D: usize> BoxSphere<D> {
    /// Wraps `bbox` and computes its center and sizes.
    pub fn new(bbox: BBox<D>) -> Self {
        let mut s = Self { bbox, c: Point::default(), diam: 0.0, inner: 0.0 };
        s.calc_diam_center();
        s
    }

    /// The smallest box sphere containing `pmin` and `pmax`.
    pub fn from_corners(pmin: Point<D>, pmax: Point<D>) -> Self {
        Self::new(BBox::new(pmin, pmax))
    }

    /// The underlying box.
    pub fn bbox(&self) -> &BBox<D> {
        &self.bbox
    }

    /// The cached center.
    pub fn center(&self) -> &Point<D> {
        &self.c
    }

    /// The cached diagonal length.
    pub fn diam(&self) -> f64 {
        self.diam
    }

    /// The cached smallest side length.
    pub fn inner(&self) -> f64 {
        self.inner
    }

    /// Octant (quadrant) `nr` of this box, with sizes halved rather than
    /// recomputed (`GetSubBox`).
    pub fn sub_box(&self, nr: usize) -> Self {
        let mut nr = nr;
        let mut sub = *self;
        for i in 0..D {
            if nr & 1 != 0 {
                sub.bbox.pmin[i] = self.c[i];
                sub.bbox.pmax[i] = self.bbox.pmax[i];
            } else {
                sub.bbox.pmin[i] = self.bbox.pmin[i];
                sub.bbox.pmax[i] = self.c[i];
            }
            sub.c[i] = 0.5 * (sub.bbox.pmin[i] + sub.bbox.pmax[i]);
            nr >>= 1;
        }
        sub.diam = 0.5 * self.diam;
        sub.inner = 0.5 * self.inner;
        sub
    }

    /// Enlarges the box by `dist` in every direction without updating the
    /// cached center and sizes (`Box::Increase` on a `BoxSphere`).
    pub fn increase(&mut self, dist: f64) {
        self.bbox.increase(dist);
    }

    /// Recomputes center, diameter and inner size (`CalcDiamCenter`).
    pub fn calc_diam_center(&mut self) {
        let (pmin, pmax) = (&self.bbox.pmin, &self.bbox.pmax);
        self.c = self.bbox.center();
        self.diam = dist(pmin, pmax);
        self.inner = pmax[0] - pmin[0];
        for i in 1..D {
            if pmax[i] - pmin[i] < self.inner {
                self.inner = pmax[i] - pmin[i];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point::Point3;

    #[test]
    fn empty_box_plus_point_is_degenerate() {
        let mut b = BBox::<3>::empty();
        let p = Point3::new(1.0, -2.0, 3.0);
        b.add(&p);
        assert_eq!(b, BBox::from_point(p));
    }

    #[test]
    fn corners_and_containment() {
        let b = BBox::new(Point3::new(1.0, 1.0, 1.0), Point3::new(0.0, 0.0, 0.0));
        assert_eq!(b.corner(0), Point3::new(0.0, 0.0, 0.0));
        assert_eq!(b.corner(5), Point3::new(1.0, 0.0, 1.0));
        assert!(b.contains(&Point3::new(1.0, 0.5, 0.0)));
        assert!(!b.contains(&Point3::new(1.0 + 1e-9, 0.5, 0.0)));
        assert!(b.contains_eps(&Point3::new(1.0 + 1e-9, 0.5, 0.0), 1e-8));
    }

    #[test]
    fn sub_boxes_tile_the_parent() {
        let s = BoxSphere::from_corners(Point3::splat(0.0), Point3::new(2.0, 4.0, 8.0));
        assert_eq!(s.inner(), 2.0);
        let sub = s.sub_box(0b110);
        assert_eq!(*sub.bbox().pmin(), Point3::new(0.0, 2.0, 4.0));
        assert_eq!(*sub.bbox().pmax(), Point3::new(1.0, 4.0, 8.0));
        assert_eq!(sub.diam(), 0.5 * s.diam());
    }
}
