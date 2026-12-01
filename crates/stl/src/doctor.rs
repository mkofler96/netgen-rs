//! The batch functions of the STL doctor (`stlgeom.cpp`): marking dirty,
//! reverted and inconsistent triangles, smoothing the normals of dirty
//! triangles and moving the points of reverted ones. The interactive edge
//! editing (selection, confirm/exclude/candidate edges, external edges)
//! belongs to upstream's GUI and is not ported.

use netgen_gprim::geom3d::angle;
use netgen_gprim::{dist, Point3};

use crate::geom::StlGeometry;
use crate::tool::StlParameters;

/// The STL doctor's parameters these functions use (`STLDoctorParams`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StlDoctorParameters {
    /// Triangles flatter than this times their longest side are dirty
    /// (`dirtytrigfact`); also the smoothing factor of reverted points.
    pub dirtytrigfact: f64,
    /// Angle in degrees above which triangles are reverted
    /// (`smoothangle`).
    pub smoothangle: f64,
}

impl Default for StlDoctorParameters {
    fn default() -> Self {
        Self { dirtytrigfact: 0.001, smoothangle: 90.0 }
    }
}

impl StlGeometry {
    /// Is triangle `trig` marked? (`IsMarkedTrig`)
    pub fn is_marked_trig(&self, trig: i32) -> bool {
        trig >= 1 && (trig as usize) <= self.markedtrigs.len() && self.markedtrigs[trig as usize - 1] != 0
    }

    /// Marks triangle `trig` (`SetMarkedTrig`).
    pub fn set_marked_trig(&mut self, trig: i32, num: i32) {
        self.markedtrigs[trig as usize - 1] = num;
    }

    /// Unmarks all triangles (`InitMarkedTrigs`).
    pub fn init_marked_trigs(&mut self) {
        self.markedtrigs = vec![0; self.nt() as usize];
    }

    /// The angle between the stored normals of two triangles (`GetAngle`).
    pub fn trig_angle(&self, t1: i32, t2: i32) -> f64 {
        angle(&self.triangle(t1).normal(), &self.triangle(t2).normal())
    }

    /// The angle between the geometric normals of two triangles
    /// (`GetGeomAngle`).
    pub fn trig_geom_angle(&self, t1: i32, t2: i32) -> f64 {
        angle(&self.triangle(t1).geom_normal(&self.points), &self.triangle(t2).geom_normal(&self.points))
    }

    /// Marks the triangles with a neighbour more than half the `yangle`
    /// away that are flatter than `dirtytrigfact` times their longest side
    /// (`MarkDirtyTrigs`); returns their number.
    pub fn mark_dirty_trigs(&mut self, stlparam: &StlParameters, doctor: &StlDoctorParameters) -> usize {
        self.init_marked_trigs();
        let dirtyangle = stlparam.yangle / 2. / 180. * std::f64::consts::PI;
        let mut cnt = 0;
        for i in 1..=self.nt() {
            let mut found = 0;
            for j in 1..=self.n_neighbour_trigs(i) {
                if self.trig_angle(i, self.neighbour_trig(i, j)) > dirtyangle {
                    found += 1;
                }
            }
            let t = self.triangle(i);
            let maxl = t.max_length(&self.points);
            let minh = if maxl != 0.0 { 2. * t.area(&self.points) / maxl } else { 0.0 };
            if found != 0 && minh < doctor.dirtytrigfact * maxl {
                self.set_marked_trig(i, 1);
                cnt += 1;
            }
        }
        cnt
    }

    /// Marks the triangles with topology errors (`MarkTopErrorTrigs`);
    /// returns their number.
    pub fn mark_top_error_trigs(&mut self) -> usize {
        self.init_marked_trigs();
        let mut cnt = 0;
        for i in 1..=self.nt() {
            let e = self.triangle(i).toperror;
            self.set_marked_trig(i, i32::from(e));
            cnt += usize::from(e);
        }
        cnt
    }

    /// The largest geometric angle to a neighbour across a non-edge
    /// (`CalcTrigBadness`).
    pub fn trig_badness(&self, i: i32) -> f64 {
        let mut maxbadness = 0.0;
        for j in 1..=self.n_neighbour_trigs(i) {
            let nb = self.neighbour_trig(i, j);
            let (ap1, ap2) = self.triangle(i).neighbour_points(self.triangle(nb));
            if !self.is_edge(ap1, ap2) && self.trig_geom_angle(i, nb) > maxbadness {
                maxbadness = self.trig_geom_angle(i, nb);
            }
        }
        maxbadness
    }

    /// Marks the triangles with a neighbour across a non-edge more than
    /// `smoothangle` away (`MarkRevertedTrigs`), building the edges first if
    /// needed; returns their number.
    pub fn mark_reverted_trigs(&mut self, stlparam: &StlParameters, doctor: &StlDoctorParameters) -> usize {
        if self.edgesperpoint.len() != self.np() as usize {
            self.build_edges(stlparam);
        }
        self.init_marked_trigs();
        let revertedangle = doctor.smoothangle / 180. * std::f64::consts::PI;
        let mut cnt = 0;
        for i in 1..=self.nt() {
            let mut found = false;
            for j in 1..=self.n_neighbour_trigs(i) {
                let nb = self.neighbour_trig(i, j);
                let (ap1, ap2) = self.triangle(i).neighbour_points(self.triangle(nb));
                if !self.is_edge(ap1, ap2) && self.trig_geom_angle(i, nb) > revertedangle {
                    found = true;
                    break;
                }
            }
            if found {
                self.set_marked_trig(i, 1);
                cnt += 1;
            }
        }
        cnt
    }

    /// Moves the points of reverted triangles towards the mean of their
    /// neighbours by `dirtytrigfact`, keeping moves that lower the badness
    /// below 0.9 times the old (`GeomSmoothRevertedTrigs`).
    pub fn geom_smooth_reverted_trigs(&mut self, stlparam: &StlParameters, doctor: &StlDoctorParameters) {
        let fact = doctor.dirtytrigfact;
        self.mark_reverted_trigs(stlparam, doctor);
        for i in 1..=self.nt() {
            if !self.is_marked_trig(i) {
                continue;
            }
            for j in 1..=3 {
                let origbadness = self.trig_badness(i);
                let p = self.triangle(i).pnum(j);
                let mut pm = Point3::splat(0.0);
                let p0 = Point3::splat(0.0);
                let mut cnt = 0;
                for k in 1..=self.n_trigs_per_point(p) {
                    let tr = self.triangle(self.trig_per_point(p, k)).clone();
                    for l in 1..=3 {
                        if tr.pnum(l) != p {
                            cnt += 1;
                            let q = self.point(tr.pnum(l));
                            for c in 0..3 {
                                pm[c] += q[c];
                            }
                        }
                    }
                }
                let origp = self.point(p);
                let newp = p0 + (fact * (1. / f64::from(cnt))) * (pm - p0) + (1. - fact) * (origp - p0);
                self.points[p as usize - 1] = newp;
                if self.trig_badness(i) > 0.9 * origbadness {
                    self.points[p as usize - 1] = origp;
                }
            }
        }
        self.mark_reverted_trigs(stlparam, doctor);
    }

    /// Gives dirty triangles the normal of their unmarked neighbour across
    /// the longest side (at least 1/2.1 of their longest side), until none
    /// changes, then marks the dirty triangles again (`SmoothDirtyTrigs`);
    /// returns how many are still marked.
    pub fn smooth_dirty_trigs(&mut self, stlparam: &StlParameters, doctor: &StlDoctorParameters) -> usize {
        self.mark_dirty_trigs(stlparam, doctor);
        let mut changed = true;
        while changed {
            changed = false;
            for i in 1..=self.nt() {
                if !self.is_marked_trig(i) {
                    continue;
                }
                let mut foundtrig = 0;
                let mut maxlen = self.triangle(i).max_length(&self.points) / 2.1;
                for j in 1..=self.n_neighbour_trigs(i) {
                    let nb = self.neighbour_trig(i, j);
                    if self.is_marked_trig(nb) {
                        continue;
                    }
                    let (ap1, ap2) = self.triangle(i).neighbour_points(self.triangle(nb));
                    let d = dist(&self.point(ap1), &self.point(ap2));
                    if d >= maxlen {
                        foundtrig = nb;
                        maxlen = d;
                    }
                }
                if foundtrig != 0 {
                    let n = self.triangle(foundtrig).normal();
                    self.triangle_mut(i).set_normal(n);
                    changed = true;
                    self.set_marked_trig(i, 0);
                }
            }
        }
        self.calcedgedataanglesnew = true;
        self.mark_dirty_trigs(stlparam, doctor);
        (1..=self.nt()).filter(|&i| self.is_marked_trig(i)).count()
    }
}
