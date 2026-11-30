//! Mesh edges and lines (`stlline.hpp` / `stlline.cpp`): edges where the
//! mesh must have segments, chained into lines between corner points, and
//! the division of lines by the mesh size.

use netgen_gprim::{dist, BBox, Point3};
use netgen_mesh::Mesh;

use crate::tool::add_point_if_not_exists;

/// Edge status: excluded (`ED_EXCLUDED`).
pub const ED_EXCLUDED: i32 = 0;
/// Edge status: confirmed (`ED_CONFIRMED`).
pub const ED_CONFIRMED: i32 = 1;
/// Edge status: candidate (`ED_CANDIDATE`).
pub const ED_CANDIDATE: i32 = 2;
/// Edge status: undefined (`ED_UNDEFINED`).
pub const ED_UNDEFINED: i32 = 3;

/// An edge of the mesh with its left and right triangle (`STLEdge`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StlEdge {
    /// End points.
    pub pts: [i32; 2],
    /// Left and right triangle.
    pub trigs: [i32; 2],
}

impl StlEdge {
    /// The edge `v1 v2` without triangles.
    pub fn new(v1: i32, v2: i32) -> Self {
        Self { pts: [v1, v2], trigs: [0, 0] }
    }
    /// Point `i` (1-based) (`PNum`).
    pub fn pnum(&self, i: i32) -> i32 {
        self.pts[i as usize - 1]
    }
    /// `LeftTrig`
    pub fn left_trig(&self) -> i32 {
        self.trigs[0]
    }
    /// `RightTrig`
    pub fn right_trig(&self) -> i32 {
        self.trigs[1]
    }
}

/// A chain of edges, or of mesh segments after meshing (`STLLine`).
#[derive(Clone, Debug, Default)]
pub struct StlLine {
    pub(crate) pts: Vec<i32>,
    pub(crate) lefttrigs: Vec<i32>,
    pub(crate) righttrigs: Vec<i32>,
    pub(crate) dists: Vec<f64>,
    pub(crate) split: bool,
}

impl StlLine {
    /// Point `i` (1-based) (`PNum`).
    pub fn pnum(&self, i: i32) -> i32 {
        self.pts[i as usize - 1]
    }
    /// Number of points (`NP`).
    pub fn np(&self) -> i32 {
        self.pts.len() as i32
    }
    /// Number of segments (`GetNS`).
    pub fn ns(&self) -> i32 {
        if self.pts.len() <= 1 {
            0
        } else {
            self.pts.len() as i32 - 1
        }
    }
    /// Segment `nr` (1-based) (`GetSeg`).
    pub fn seg(&self, nr: i32) -> (i32, i32) {
        (self.pts[nr as usize - 1], self.pts[nr as usize])
    }
    /// Left triangle of segment `nr` (`GetLeftTrig`); 0 past the end.
    pub fn left_trig(&self, nr: i32) -> i32 {
        self.lefttrigs.get(nr as usize - 1).copied().unwrap_or(0)
    }
    /// Right triangle of segment `nr` (`GetRightTrig`); 0 past the end.
    pub fn right_trig(&self, nr: i32) -> i32 {
        self.righttrigs.get(nr as usize - 1).copied().unwrap_or(0)
    }
    /// Arc length at point `nr` (`GetDist`).
    pub fn dist(&self, nr: i32) -> f64 {
        self.dists[nr as usize - 1]
    }
    /// `StartP`
    pub fn start_p(&self) -> i32 {
        self.pts[0]
    }
    /// `EndP`
    pub fn end_p(&self) -> i32 {
        self.pts[self.pts.len() - 1]
    }
    /// Must be divided into at least two segments (`ShouldSplit`).
    pub fn should_split(&self) -> bool {
        self.split
    }

    fn pt(ap: &[Point3], i: i32) -> Point3 {
        ap[i as usize - 1]
    }

    /// Length of segment `nr` (`GetSegLen`).
    pub fn seg_len(&self, ap: &[Point3], nr: i32) -> f64 {
        dist(&Self::pt(ap, self.pnum(nr)), &Self::pt(ap, self.pnum(nr + 1)))
    }

    /// `GetLength`
    pub fn length(&self, ap: &[Point3]) -> f64 {
        let mut len = 0.0;
        for i in 2..=self.pts.len() {
            len += (Self::pt(ap, self.pts[i - 1]) - Self::pt(ap, self.pts[i - 2])).length();
        }
        len
    }

    fn bounding_box(&self, ap: &[Point3]) -> BBox<3> {
        let mut b = BBox::from_point(Self::pt(ap, self.pts[0]));
        for &p in &self.pts[1..] {
            b.add(&Self::pt(ap, p));
        }
        b
    }

    /// The point at arc length `d` and its segment (`GetPointInDist`).
    pub fn point_in_dist(&self, ap: &[Point3], d: f64) -> (Point3, i32) {
        if d <= 0.0 {
            return (Self::pt(ap, self.start_p()), 1);
        }
        let mut len = 0.0;
        for i in 1..self.pts.len() {
            let a = Self::pt(ap, self.pts[i - 1]);
            let b = Self::pt(ap, self.pts[i]);
            let seglen = dist(&a, &b);
            if len + seglen > d {
                let relval = (d - len) / (seglen + 1e-16);
                return (a + relval * (b - a), i as i32);
            }
            len += seglen;
        }
        (Self::pt(ap, self.end_p()), self.pts.len() as i32 - 1)
    }

    /// Divides the line by the mesh size into a new line through mesh
    /// points, appended to `mp` if new (`Mesh`).
    pub(crate) fn mesh(&self, ap: &[Point3], mp: &mut Vec<Point3>, mesh: &Mesh) -> StlLine {
        let mut line = StlLine::default();
        let mut inthl = 0.0;
        let mut d = 0.0;
        let bbox = self.bounding_box(ap);
        let diam = bbox.diam();
        let minh = mesh.local_h(1).expect("mesh size tree").get_min_h(*bbox.pmin(), *bbox.pmax());
        let mut maxseglen: f64 = 0.0;
        for i in 1..=self.ns() {
            let l = self.seg_len(ap, i);
            if l > maxseglen {
                maxseglen = l;
            }
        }
        let nph = 10 + (maxseglen / minh) as i32;
        let n = (self.ns() * nph) as usize;
        let mut inthi = vec![0.0; n];
        let mut curvelen = vec![0.0; n];
        for i in 1..=self.ns() {
            for j in 1..=nph {
                let (p, _) = self.point_in_dist(ap, d);
                let h = mesh.get_h(p, 1);
                let sl = self.seg_len(ap, i);
                d += sl / f64::from(nph);
                inthl += sl / f64::from(nph) / h;
                let k = ((i - 1) * nph + j - 1) as usize;
                inthi[k] = sl / f64::from(nph) / h;
                curvelen[k] = sl / f64::from(nph);
            }
        }
        let mut inthlint = (inthl + 1.0) as i32;
        if inthlint < 3 && self.start_p() == self.end_p() {
            inthlint = 3;
        }
        if inthlint == 1 && self.should_split() {
            inthlint = 2;
        }
        let fact = inthl / f64::from(inthlint);
        d = 0.0;
        let mut j: usize = 1;
        let p = Self::pt(ap, self.start_p());
        let mut pn = add_point_if_not_exists(mp, p, 1e-10 * diam);
        let mut segn = 1;
        line.pts.push(pn);
        line.lefttrigs.push(self.left_trig(segn));
        line.righttrigs.push(self.right_trig(segn));
        line.dists.push(d);
        inthl = 0.0;
        for i in 1..=inthlint {
            while inthl < 1.000000001 && j <= inthi.len() {
                inthl += inthi[j - 1] / fact;
                d += curvelen[j - 1];
                j += 1;
            }
            j -= 1;
            let tofar = (inthl - 1.) / inthi[j - 1];
            d -= tofar * curvelen[j - 1] * fact;
            if i != inthlint {
                let (p, ind) = self.point_in_dist(ap, d);
                pn = add_point_if_not_exists(mp, p, 1e-10 * diam);
                segn = ind;
                line.pts.push(pn);
                line.lefttrigs.push(self.left_trig(segn));
                line.righttrigs.push(self.right_trig(segn));
                line.dists.push(d);
            }
            inthl = tofar * inthi[j - 1];
            d += tofar * curvelen[j - 1] * fact;
            j += 1;
        }
        let p = Self::pt(ap, self.end_p());
        pn = add_point_if_not_exists(mp, p, 1e-10 * diam);
        segn = self.ns();
        line.pts.push(pn);
        line.lefttrigs.push(self.left_trig(segn));
        line.righttrigs.push(self.right_trig(segn));
        line.dists.push(d);
        line
    }
}
