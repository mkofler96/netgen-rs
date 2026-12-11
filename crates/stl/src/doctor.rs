//! The batch functions of the STL doctor (`stlgeom.cpp`, `stltopology.cpp`):
//! marking dirty, reverted, inconsistent and non-smooth triangles, smoothing
//! normals and points, normals from the geometry, removing dirty triangles,
//! inverting, deleting and orienting triangles, and geometry statistics.
//! The interactive edge editing (selection, confirm/exclude/candidate
//! edges, external edges, vicinity, edge and marked triangle files) is in
//! `doctor_edit.rs`.

use netgen_gprim::geom3d::angle;
use netgen_gprim::{dist, Point3, Vec3};
use netgen_meshing::linalg::DenseMatrix;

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
    /// Weight of the neighbours' normals against the geometry when
    /// smoothing normals (`smoothnormalsweight`).
    pub smoothnormalsweight: f64,
    /// What a selection picks (`selectmode`): 0 a triangle, 1 an edge,
    /// 2 a point, 3 a line of edges with equal status, 4 a cluster of
    /// such edges.
    pub selectmode: i32,
    /// The status a selected edge gets (`edgeselectmode`): 0 none,
    /// 1 undefined, 2 confirmed, 3 candidate, 4 excluded.
    pub edgeselectmode: i32,
    /// Draw the external edges instead of the edges (`useexternaledges`);
    /// only upstream's visualization reads it.
    pub useexternaledges: bool,
    /// The vicinity of the selected triangle is computed and limits
    /// deleting external edges (`showvicinity`).
    pub showvicinity: bool,
    /// Size of the vicinity in neighbour steps (`vicinity`).
    pub vicinity: i32,
}

impl Default for StlDoctorParameters {
    fn default() -> Self {
        Self {
            dirtytrigfact: 0.001,
            smoothangle: 90.0,
            smoothnormalsweight: 0.2,
            selectmode: 0,
            edgeselectmode: 0,
            useexternaledges: false,
            showvicinity: false,
            vicinity: 0,
        }
    }
}

impl StlGeometry {
    /// Is triangle `trig` marked? (`IsMarkedTrig`)
    pub fn is_marked_trig(&self, trig: i32) -> bool {
        self.marked_trig(trig) != 0
    }

    /// The mark of triangle `trig`, 0 for an invalid number
    /// (`IsMarkedTrig`).
    pub fn marked_trig(&self, trig: i32) -> i32 {
        if trig >= 1 && (trig as usize) <= self.markedtrigs.len() {
            self.markedtrigs[trig as usize - 1]
        } else {
            0
        }
    }

    /// Marks triangle `trig`; ignores an invalid number (`SetMarkedTrig`).
    pub fn set_marked_trig(&mut self, trig: i32, num: i32) {
        if trig >= 1 && (trig as usize) <= self.markedtrigs.len() {
            self.markedtrigs[trig as usize - 1] = num;
        }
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
    /// Builds the edges per point if there are none, as upstream's
    /// `GetNEPP` does on first use.
    pub(crate) fn ensure_edges_per_point(&mut self) {
        if self.edgesperpoint.is_empty() {
            self.build_edges_per_point();
        }
    }

    /// Marks the triangles whose stored normal is more than the `yangle`
    /// away from a neighbour's across a non-edge (`MarkNonSmoothNormals`);
    /// returns their number.
    pub fn mark_non_smooth_normals(&mut self, stlparam: &StlParameters) -> usize {
        self.init_marked_trigs();
        self.ensure_edges_per_point();
        let dirtyangle = stlparam.yangle / 180. * std::f64::consts::PI;
        let mut cnt = 0;
        for i in 1..=self.nt() {
            for j in 1..=self.n_neighbour_trigs(i) {
                let nb = self.neighbour_trig(i, j);
                if self.trig_angle(i, nb) > dirtyangle {
                    let (lp1, lp2) = self.triangle(i).neighbour_points(self.triangle(nb));
                    if !self.is_edge(lp1, lp2) && !self.is_marked_trig(i) {
                        self.set_marked_trig(i, 1);
                        cnt += 1;
                    }
                }
            }
        }
        cnt
    }

    /// Recomputes each normal as the least squares compromise between the
    /// geometric normal (weight `1 - smoothnormalsweight`) and the
    /// neighbours' normals across non-edges, both measured along the sides
    /// (`SmoothNormals`). Builds the edges first.
    ///
    /// A side without a neighbour (an open surface) makes upstream read
    /// triangle 0; its neighbour term is left out here.
    pub fn smooth_normals(&mut self, stlparam: &StlParameters, doctor: &StlDoctorParameters) {
        self.terminate = false;
        self.build_edges(stlparam);
        let wnb = doctor.smoothnormalsweight;
        let wgeom = 1. - wnb;
        for i in 1..=self.nt() {
            let trig = self.triangle(i).clone();
            let mut m = DenseMatrix::square(3);
            let mut rhs = [0.0; 3];
            let mut hv2 = [0.0; 3];
            let ngeom = trig.geom_normal(&self.points).normalized();
            for j in 1..=3 {
                let pi1 = trig.pnum_mod(j);
                let pi2 = trig.pnum_mod(j + 1);
                let ri = self.point(pi2) - self.point(pi1);
                let mut hm = DenseMatrix::square(3);
                for k in 0..3 {
                    for l in 0..3 {
                        *hm.at_mut(k, l) = wgeom * ri[k] * ri[l];
                    }
                }
                hm.mult(&[ngeom[0], ngeom[1], ngeom[2]], &mut hv2);
                for k in 0..3 {
                    rhs[k] += hv2[k];
                    for l in 0..3 {
                        *m.at_mut(k, l) += hm.at(k, l);
                    }
                }
                let mut nbt = 0;
                for k in 1..=self.n_neighbour_trigs(i) {
                    let nb = self.neighbour_trig(i, k);
                    let (fp1, fp2) = trig.neighbour_points(self.triangle(nb));
                    if fp1 == pi1 && fp2 == pi2 {
                        nbt = nb;
                    }
                }
                if nbt == 0 {
                    continue;
                }
                let nnb = self.triangle(nbt).normal().normalized();
                if !self.is_edge(pi1, pi2) {
                    let lr2 = ri * ri;
                    for k in 0..3 {
                        for l in 0..k {
                            *hm.at_mut(k, l) = -wnb * ri[k] * ri[l];
                            *hm.at_mut(l, k) = -wnb * ri[k] * ri[l];
                        }
                        *hm.at_mut(k, k) = wnb * (lr2 - ri[k] * ri[k]);
                    }
                    hm.mult(&[nnb[0], nnb[1], nnb[2]], &mut hv2);
                    for k in 0..3 {
                        rhs[k] += hv2[k];
                        for l in 0..3 {
                            *m.at_mut(k, l) += hm.at(k, l);
                        }
                    }
                }
            }
            let sol = m.solve(&rhs);
            let mut newn = Vec3::new(sol[0], sol[1], sol[2]);
            let len = newn.length() + 1e-24;
            for c in 0..3 {
                newn[c] /= len;
            }
            self.triangle_mut(i).set_normal(newn);
        }
    }

    /// Sets each normal to the normalized geometric normal
    /// (`CalcNormalsFromGeometry`).
    pub fn calc_normals_from_geometry(&mut self) {
        for i in 1..=self.nt() {
            let tr = self.triangle(i);
            let (ap1, ap2, ap3) = (self.point(tr.p(0)), self.point(tr.p(1)), self.point(tr.p(2)));
            let mut normal = (ap2 - ap1).cross(&(ap3 - ap1));
            let len = normal.length();
            if len != 0.0 {
                for c in 0..3 {
                    normal[c] /= len;
                }
            }
            self.triangle_mut(i).set_normal(normal);
        }
        self.calcedgedataanglesnew = true;
    }

    /// Removes, one at a time, the triangles with fewer than three
    /// neighbours, a point in at most two triangles or a repeated point,
    /// then rebuilds the neighbours (`DestroyDirtyTrigs`).
    ///
    /// As upstream, the neighbour and point tables are not rebuilt between
    /// removals, so later triangles are judged by the tables of the
    /// triangles that were at their numbers before.
    pub fn destroy_dirty_trigs(&mut self) {
        loop {
            self.clear();
            let mut changed = false;
            for i in 1..=self.nt() {
                let mut dirty = self.n_neighbour_trigs(i) < 3;
                for j in 1..=3 {
                    if self.n_trigs_per_point(self.triangle(i).pnum(j)) <= 2 {
                        dirty = true;
                    }
                }
                let t = self.triangle(i);
                let (pi1, pi2, pi3) = (t.p(0), t.p(1), t.p(2));
                if pi1 == pi2 || pi1 == pi3 || pi2 == pi3 {
                    dirty = true;
                }
                if dirty {
                    self.trias.remove(i as usize - 1);
                    changed = true;
                    break;
                }
            }
            if !changed {
                break;
            }
        }
        self.find_neighbour_trigs();
    }

    /// Moves the points not on edges whose triangles' stored normals are
    /// more than 1.1 rad off their geometric normals a tenth towards each
    /// triangle's centre in turn, keeping moves that halve that error
    /// (`SmoothGeometry`).
    pub fn smooth_geometry(&mut self) {
        self.ensure_edges_per_point();
        let max_err = |geo: &Self, i: i32| {
            let mut maxerr = 0.0;
            for j in 1..=geo.n_trigs_per_point(i) {
                let t = geo.triangle(geo.trig_per_point(i, j));
                let err = angle(&t.normal(), &t.geom_normal(&geo.points));
                if err > maxerr {
                    maxerr = err;
                }
            }
            maxerr
        };
        for i in 1..=self.np() {
            if self.n_edges_per_point(i) != 0 {
                continue;
            }
            let mut maxerr0 = max_err(self, i);
            let mut pi = self.point(i);
            if maxerr0 < 1.1 {
                continue;
            }
            maxerr0 /= 2.;
            for k in 1..=self.n_trigs_per_point(i) {
                let trig = self.triangle(self.trig_per_point(i, k));
                let c = netgen_gprim::point::center3(
                    &self.point(trig.p(0)),
                    &self.point(trig.p(1)),
                    &self.point(trig.p(2)),
                );
                let np = pi + 0.1 * (c - pi);
                self.points[i as usize - 1] = np;
                if max_err(self, i) < maxerr0 {
                    pi = np;
                }
            }
            self.points[i as usize - 1] = pi;
        }
    }

    /// Flips triangle `trig` and rebuilds the neighbours (`InvertTrig`);
    /// does nothing for an invalid number.
    pub fn invert_trig(&mut self, trig: i32) {
        if trig >= 1 && trig <= self.nt() {
            self.triangle_mut(trig).change_orientation();
            self.find_neighbour_trigs();
        }
    }

    /// Removes triangle `trig`, moving the last triangle to its number, and
    /// rebuilds the neighbours (`DeleteTrig`); does nothing for an invalid
    /// number.
    pub fn delete_trig(&mut self, trig: i32) {
        if trig >= 1 && trig <= self.nt() {
            self.trias.swap_remove(trig as usize - 1);
            self.find_neighbour_trigs();
        }
    }

    /// Orients the triangles connected to `trig` like it, flipping those
    /// that run against a neighbour already oriented, front by front, then
    /// rebuilds the neighbours (`OrientAfterTrig`); returns how many
    /// triangles were reached.
    ///
    /// # Panics
    ///
    /// On a triangle without a neighbour across a side (upstream reads out
    /// of bounds).
    pub fn orient_after_trig(&mut self, trig: i32) -> usize {
        if trig < 1 || trig > self.nt() {
            return 0;
        }
        let mut oriented = vec![false; self.nt() as usize];
        oriented[trig as usize - 1] = true;
        let mut list1 = vec![trig];
        let mut cnt = 1;
        while !list1.is_empty() {
            let mut list2 = Vec::new();
            for &t in &list1 {
                for k in 1..=3 {
                    let nt = self.triangle(t).nb_trig_num(k);
                    assert!(nt >= 1, "OrientAfterTrig: triangle {t} has no neighbour");
                    if !oriented[nt as usize - 1] {
                        if self.triangle(t).is_wrong_neighbour_from(self.triangle(nt)) {
                            self.triangle_mut(nt).change_orientation();
                        }
                        oriented[nt as usize - 1] = true;
                        list2.push(nt);
                        cnt += 1;
                    }
                }
            }
            list1 = list2;
        }
        self.find_neighbour_trigs();
        cnt
    }

    /// The number of triangles, the bounding box (x, y, z ranges) and
    /// whether every triangle has three neighbours (`STLInfo`).
    pub fn stl_info(&self) -> [f64; 8] {
        let b = self.bounding_box();
        let (pmin, pmax) = (b.pmin(), b.pmax());
        let cons = (1..=self.nt()).all(|i| self.n_neighbour_trigs(i) == 3);
        [f64::from(self.nt()), pmin[0], pmax[0], pmin[1], pmax[1], pmin[2], pmax[2], f64::from(u8::from(cons))]
    }

    /// The number of separate bodies: triangles connected through
    /// neighbours (`GetNOBodys`).
    pub fn n_bodies(&self) -> usize {
        let nt = self.nt() as usize;
        let mut bodynum = vec![0; nt];
        let mut marked = 0;
        let mut starttrig = 1;
        let mut bodycnt = 0;
        while marked < nt {
            for i in starttrig..=nt {
                if bodynum[i - 1] == 0 {
                    starttrig = i;
                    break;
                }
            }
            bodycnt += 1;
            marked += 1;
            bodynum[starttrig - 1] = bodycnt;
            let mut todo = vec![starttrig as i32];
            while !todo.is_empty() {
                let mut next = Vec::new();
                for &t in &todo {
                    for k in 1..=self.n_neighbour_trigs(t) {
                        let nnt = self.neighbour_trig(t, k);
                        if bodynum[nnt as usize - 1] == 0 {
                            next.push(nnt);
                            bodynum[nnt as usize - 1] = bodycnt;
                            marked += 1;
                        }
                    }
                }
                todo = next;
            }
        }
        bodycnt
    }
}

impl StlGeometry {
    /// The geometry as an ASCII STL file (`STLTopology::Save`): stored
    /// normals and coordinates with nine significant digits. Upstream also
    /// writes the triangles to `geom.surf` in the working directory; that
    /// side effect is left out.
    pub fn to_ascii_stl(&self) -> String {
        use netgen_mesh::cpp_io::format_general;
        let g = |v: f64| format_general(v, 9, false);
        let mut out = String::from("solid\n");
        for i in 1..=self.nt() {
            let t = self.triangle(i);
            let n = t.normal();
            out += &format!("facet normal {} {} {}\nouter loop\n", g(n[0]), g(n[1]), g(n[2]));
            for j in 1..=3 {
                let p = self.point(t.pnum(j));
                out += &format!("vertex {} {} {}\n", g(p[0]), g(p[1]), g(p[2]));
            }
            out += "endloop\nendfacet\n";
        }
        out += "endsolid\n";
        out
    }

    /// The geometry as a binary STL file (`SaveBinary`): `name` (cut to 80
    /// bytes, zero padded) as header, then the triangles as single
    /// precision normals and points, each followed by two spaces.
    pub fn to_binary_stl(&self, name: &str) -> Vec<u8> {
        let mut out = vec![0u8; 80];
        for (d, s) in out.iter_mut().zip(name.bytes().take_while(|&b| b != 0)) {
            *d = s;
        }
        out.extend_from_slice(&self.nt().to_le_bytes());
        let put = |out: &mut Vec<u8>, v: f64| out.extend_from_slice(&(v as f32).to_le_bytes());
        for i in 1..=self.nt() {
            let t = self.triangle(i);
            let n = t.normal();
            for c in 0..3 {
                put(&mut out, n[c]);
            }
            for j in 1..=3 {
                let p = self.point(t.pnum(j));
                for c in 0..3 {
                    put(&mut out, p[c]);
                }
            }
            out.extend_from_slice(b"  ");
        }
        out
    }

    /// The geometry as an STLE file (`SaveSTLE`): the triangles' points,
    /// then the end points of the confirmed topology edges, with six
    /// significant digits.
    pub fn to_stle(&self) -> String {
        use crate::line::ED_CONFIRMED;
        use netgen_mesh::cpp_io::format_general;
        let g = |v: f64| format_general(v, 6, false);
        let mut out = format!("{}\n", self.nt());
        for i in 1..=self.nt() {
            let t = self.triangle(i);
            for j in 1..=3 {
                let p = self.point(t.pnum(j));
                out += &format!("{} {} {}\n", g(p[0]), g(p[1]), g(p[2]));
            }
        }
        let confirmed: Vec<i32> = (1..=self.nte()).filter(|&i| self.top_edge(i).status == ED_CONFIRMED).collect();
        out += &format!("{}\n", confirmed.len());
        for i in confirmed {
            let e = self.top_edge(i);
            for j in 0..2 {
                let p = self.point(e.p(j));
                out += &format!("{} {} {}\n", g(p[0]), g(p[1]), g(p[2]));
            }
        }
        out
    }

    /// Writes the geometry in the format of the file's extension, `.stl`,
    /// `.stlb` or `.stle` (`STLGeometry::Save`).
    ///
    /// # Errors
    ///
    /// For another extension, or if the file cannot be written.
    pub fn save(&self, path: impl AsRef<std::path::Path>) -> std::io::Result<()> {
        let path = path.as_ref();
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase();
        let bytes = match ext.as_str() {
            "stl" => self.to_ascii_stl().into_bytes(),
            "stlb" => self.to_binary_stl("Binary STL Geometry"),
            "stle" => self.to_stle().into_bytes(),
            _ => {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    format!("Unknown target format: {}", path.display()),
                ))
            }
        };
        std::fs::write(path, bytes)
    }
}
