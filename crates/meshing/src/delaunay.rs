//! Delaunay volume meshing (`delaunay.cpp`) and the point filling before it
//! (`Meshing3::BlockFillLocalH` in `meshing3.cpp`).
//!
//! The points of the front (and new inner points from the mesh size tree)
//! are inserted into a Delaunay tetrahedralization of a large box
//! (Bowyer-Watson with neighbour tables and lists of co-spherical tets). The
//! result is swap-optimized for conformity with the front, cleaned of
//! degenerate, intersecting and outer tets, and added to the mesh.
//!
//! Upstream's arrays delete by moving the last element into the hole; the
//! port does the same (`swap_remove`), so element order matches.

use netgen_gprim::fxhash::{FxHashMap as HashMap, FxHashSet};

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::geomtest3d::{calc_sphere_center, intersect_tet_triangle};
use netgen_gprim::point::{center2, center4};
use netgen_gprim::{dist, dist2, BBox, Box3d, Point3, Vec3};
use netgen_mesh::{
    Element, Element2d, FaceRegion, FaceRegionIndex, Front3Inside, LocalH, Mesh, PointIndex, VolumeRegionIndex,
};

use crate::adfront3::AdFront3;
use crate::improve3::{MeshOptimize3d, OptimizeGoal};
use crate::meshing3::Meshing3;
use crate::params::MeshingParameters;

/// `deltetfaces`
const DELTETFACES: [[usize; 3]; 4] = [[1, 2, 3], [2, 0, 3], [0, 1, 3], [1, 0, 2]];

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

fn sorted3(mut a: [PointIndex; 3]) -> [PointIndex; 3] {
    a.sort();
    a
}

impl Front3Inside for AdFront3 {
    fn n_faces(&self) -> i32 {
        self.nf()
    }
    fn face_box(&self, i: i32) -> Box3d {
        self.face_bounding_box(i)
    }
    fn same_side(&self, p1: &Point3, p2: &Point3, testfaces: Option<&[i32]>) -> bool {
        AdFront3::same_side(self, p1, p2, testfaces)
    }
}

/// A tet of the Delaunay mesh with its neighbours across faces
/// (`DelaunayTet`); neighbour numbers are 1-based, 0 for none.
#[derive(Clone, Copy, Debug)]
struct DelaunayTet {
    pnums: [PointIndex; 4],
    nb: [i32; 4],
}

impl DelaunayTet {
    fn new(pnums: [PointIndex; 4]) -> Self {
        Self { pnums, nb: [0; 4] }
    }

    /// Which face is `face`? (`FaceNr`)
    fn face_nr(&self, face: &[PointIndex; 3]) -> usize {
        for i in 0..3 {
            if self.pnums[i] != face[0] && self.pnums[i] != face[1] && self.pnums[i] != face[2] {
                return i;
            }
        }
        3
    }

    fn face(&self, i: usize) -> [PointIndex; 3] {
        [self.pnums[DELTETFACES[i][0]], self.pnums[DELTETFACES[i][1]], self.pnums[DELTETFACES[i][2]]]
    }
}

/// Face -> tet table for neighbour bookkeeping (`MeshNB`).
#[derive(Default)]
struct MeshNb {
    faces: HashMap<[PointIndex; 3], i32>,
}

impl MeshNb {
    fn add(&mut self, tets: &mut [DelaunayTet], elnr: i32) {
        for i in 0..4 {
            let i3 = sorted3(tets[(elnr - 1) as usize].face(i));
            match self.faces.get(&i3) {
                Some(&othertet) => {
                    tets[(elnr - 1) as usize].nb[i] = othertet;
                    if othertet != 0 {
                        let fnr = tets[(othertet - 1) as usize].face_nr(&i3);
                        tets[(othertet - 1) as usize].nb[fnr] = elnr;
                    }
                }
                None => {
                    self.faces.insert(i3, elnr);
                    tets[(elnr - 1) as usize].nb[i] = 0;
                }
            }
        }
    }

    fn delete(&mut self, tets: &[DelaunayTet], elnr: i32) {
        let el = &tets[(elnr - 1) as usize];
        for i in 0..4 {
            self.faces.insert(sorted3(el.face(i)), el.nb[i]);
        }
    }
}

/// Cyclic lists of co-spherical tets (`SphereList`).
#[derive(Default)]
struct SphereList {
    links: Vec<i32>,
}

impl SphereList {
    fn add_element(&mut self, elnr: i32) {
        if elnr as usize > self.links.len() {
            self.links.push(1);
        }
        self.links[(elnr - 1) as usize] = elnr;
    }
    fn delete_element(&mut self, elnr: i32) {
        self.links[(elnr - 1) as usize] = 0;
    }
    fn connect_element(&mut self, eli: i32, toi: i32) {
        self.links[(eli - 1) as usize] = self.links[(toi - 1) as usize];
        self.links[(toi - 1) as usize] = eli;
    }
}

/// ngcore's `IndexSet`: a set of small indices with insertion order.
#[derive(Default)]
struct IndexSet {
    set: Vec<i32>,
    flags: Vec<bool>,
}

impl IndexSet {
    fn set_max_index(&mut self, maxind: usize) {
        if maxind > self.flags.len() {
            self.flags = vec![false; 2 * maxind];
        }
    }
    fn contains(&self, ind: i32) -> bool {
        self.flags[ind as usize]
    }
    fn add(&mut self, ind: i32) {
        if !self.flags[ind as usize] {
            self.set.push(ind);
            self.flags[ind as usize] = true;
        }
    }
    fn clear(&mut self) {
        for &ind in &self.set {
            self.flags[ind as usize] = false;
        }
        self.set.clear();
    }
}

/// State of the incremental Delaunay construction.
struct DelaunayState {
    tempels: Vec<DelaunayTet>,
    tettree: BoxTree<3, i32>,
    meshnb: MeshNb,
    centers: Vec<Point3>,
    radi2: Vec<f64>,
    freelist: Vec<i32>,
    list: SphereList,
    insphere: IndexSet,
    closesphere: IndexSet,
    newels: Vec<DelaunayTet>,
    /// last sphere centre: upstream keeps it when a new tet is flat
    pc: Point3,
}

impl DelaunayState {
    /// Inserts point `newpi` (`AddDelaunayPoint`).
    fn add_point(&mut self, mesh: &mut Mesh, newpi: PointIndex, newp: Point3) {
        let pt = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();

        // find a sphere containing newp
        let mut cfelind: i32 = -1;
        let mut minquot = 1e20;
        let (centers, radi2) = (&self.centers, &self.radi2);
        self.tettree.get_first_intersecting(&newp, &newp, |pi: i32| {
            let rad2 = radi2[(pi - 1) as usize];
            let d2 = dist2(&centers[(pi - 1) as usize], &newp);
            if d2 >= rad2 {
                return false;
            }
            if d2 < 0.99 * rad2 {
                cfelind = pi;
                return true;
            }
            if cfelind == -1 || d2 < 0.99 * minquot * rad2 {
                minquot = d2 / rad2;
                cfelind = pi;
            }
            false
        });
        if cfelind == -1 {
            // upstream: "Delaunay, point not in any sphere"
            return;
        }

        let n = 2 * self.tempels.len() + 5 * mesh.points().len();
        self.insphere.set_max_index(n);
        self.closesphere.set_max_index(n);
        self.insphere.clear();
        self.closesphere.clear();
        self.insphere.add(cfelind);

        let mut changed = true;
        let mut nstarti = 1;
        while changed {
            changed = false;
            let starti = nstarti;
            nstarti = self.insphere.set.len() + 1;

            for j in starti..nstarti {
                let helind = self.insphere.set[j - 1];
                if !self.closesphere.contains(helind) {
                    self.closesphere.add(helind);
                }
            }

            for j in starti..nstarti {
                let start = self.insphere.set[j - 1];
                let mut celind = start;
                loop {
                    if self.tempels[(celind - 1) as usize].pnums[0] != PointIndex::INVALID
                        && !self.insphere.contains(celind)
                    {
                        changed = true;
                        self.insphere.add(celind);
                    }
                    celind = self.list.links[(celind - 1) as usize];
                    if celind == start {
                        break;
                    }
                }
            }

            for j in starti..nstarti {
                for k in 0..4 {
                    let helind = self.insphere.set[j - 1];
                    let nbind = self.tempels[(helind - 1) as usize].nb[k];
                    if nbind != 0 && !self.insphere.contains(nbind) {
                        let d2 = dist2(&self.centers[(nbind - 1) as usize], &newp);
                        if d2 < self.radi2[(nbind - 1) as usize] * (1.0 + 1e-8) {
                            self.closesphere.add(nbind);
                        }
                        if d2 < self.radi2[(nbind - 1) as usize] * (1.0 + 1e-12) {
                            self.insphere.add(nbind);
                            changed = true;
                        } else {
                            let hel = &self.tempels[(helind - 1) as usize];
                            let i3 = hel.face(k);
                            let p1 = pt(mesh, i3[0]);
                            let p2 = pt(mesh, i3[1]);
                            let p3 = pt(mesh, i3[2]);
                            let mut nv = (p2 - p1).cross(&(p3 - p1));
                            nv /= nv.length();
                            let mut d = nv * (newp - p1);
                            let scal = nv * (pt(mesh, hel.pnums[k]) - p1);
                            if scal > 0.0 {
                                d *= -1.0;
                            }
                            if d > -1e-10 {
                                self.insphere.add(nbind);
                                changed = true;
                            }
                        }
                    }
                }
            }
        }

        self.newels.clear();
        for &celind in &self.insphere.set {
            for k in 0..4 {
                let nbind = self.tempels[(celind - 1) as usize].nb[k];
                if nbind == 0 || !self.insphere.contains(nbind) {
                    let face = self.tempels[(celind - 1) as usize].face(k);
                    self.newels.push(DelaunayTet::new([face[0], face[1], face[2], newpi]));
                }
            }
        }

        self.meshnb.faces.clear();
        for &celind in &self.insphere.set {
            self.meshnb.delete(&self.tempels, celind);
            self.list.delete_element(celind);
            self.tempels[(celind - 1) as usize].pnums = [PointIndex::INVALID; 4];
            self.tettree.delete_element(celind);
            self.freelist.push(celind);
        }

        let mut hasclose = false;
        for &ind in &self.closesphere.set {
            if !self.insphere.contains(ind)
                && (dist2(&self.centers[(ind - 1) as usize], &newp) - self.radi2[(ind - 1) as usize]).abs() < 1e-8
            {
                hasclose = true;
            }
        }

        let newels = std::mem::take(&mut self.newels);
        for newel in &newels {
            let nelind = match self.freelist.pop() {
                None => {
                    self.tempels.push(*newel);
                    self.tempels.len() as i32
                }
                Some(i) => {
                    self.tempels[(i - 1) as usize] = *newel;
                    i
                }
            };
            self.meshnb.add(&mut self.tempels, nelind);
            self.list.add_element(nelind);

            let pp: [Point3; 4] = std::array::from_fn(|k| pt(mesh, newel.pnums[k]));
            if let Some(c) = calc_sphere_center([&pp[0], &pp[1], &pp[2], &pp[3]]) {
                self.pc = c;
            }
            let mut pc = self.pc;
            let mut r2 = dist2(&pp[0], &pc);
            if hasclose {
                for &csameind in &self.closesphere.set {
                    if !self.insphere.contains(csameind)
                        && (r2 - self.radi2[(csameind - 1) as usize]).abs() < 1e-10
                        && dist2(&pc, &self.centers[(csameind - 1) as usize]) < 1e-20
                    {
                        pc = self.centers[(csameind - 1) as usize];
                        r2 = self.radi2[(csameind - 1) as usize];
                        self.list.connect_element(nelind, csameind);
                        break;
                    }
                }
            }
            self.pc = pc;
            if self.centers.len() < nelind as usize {
                self.centers.push(pc);
                self.radi2.push(r2);
            } else {
                self.centers[(nelind - 1) as usize] = pc;
                self.radi2[(nelind - 1) as usize] = r2;
            }
            self.closesphere.add(nelind);

            let mut tpmin = pp[0];
            let mut tpmax = pp[0];
            for p in &pp[1..] {
                tpmin.set_to_min(p);
                tpmax.set_to_max(p);
            }
            tpmax = tpmax + 0.01 * (tpmax - tpmin);
            self.tettree.insert(&tpmin, &tpmax, nelind);
        }
        self.newels = newels;
    }
}

/// `max3`
fn max3(a: f64, b: f64, c: f64) -> f64 {
    if a > b {
        if a > c {
            a
        } else {
            c
        }
    } else if b > c {
        b
    } else {
        c
    }
}

/// What both Delaunay constructions start from: the points to insert
/// (`usep`, for the first `np`), the large start tet whose corners were
/// added to the mesh, the front's bounding box and the start tet's.
struct Delaunay1Setup {
    np: usize,
    usep: Vec<bool>,
    startel: DelaunayTet,
    pmin: Point3,
    pmax: Point3,
    pmin2: Point3,
    pmax2: Point3,
}

/// The first part of `Delaunay1`.
fn delaunay1_setup(mesh: &mut Mesh, domainnr: i32, adfront: &AdFront3, oldnp: usize) -> Delaunay1Setup {
    let mut bbox = BBox::<3>::empty();
    for face in adfront.faces() {
        for &fpi in face.face().pnums() {
            bbox.add(mesh.points()[pidx(adfront.global_index(fpi))].point());
        }
    }
    for &pi in mesh.locked_points() {
        bbox.add(mesh.points()[pidx(pi)].point());
    }
    let pmin = *bbox.pmin();
    let pmax = *bbox.pmax();

    let vdiag = pmax - pmin;
    let r1 = 3.0f64.sqrt() * max3(vdiag[0], vdiag[1], vdiag[2]);
    let vdiag = Vec3::splat(r1);
    let pmin2 = pmin - 8.0 * vdiag;
    let pmax2 = pmax + 8.0 * vdiag;
    let cp1 = pmin2;
    let (mut cp2, mut cp3, mut cp4) = (pmax2, pmax2, pmax2);
    cp2[0] = pmin2[0];
    cp3[1] = pmin2[1];
    cp4[2] = pmin2[2];

    let np = mesh.points().len();
    let startel =
        DelaunayTet::new([mesh.add_point(cp1), mesh.add_point(cp2), mesh.add_point(cp3), mesh.add_point(cp4)]);

    let mut usep = vec![false; np];
    for face in adfront.faces() {
        for &fpi in face.face().pnums() {
            usep[pidx(adfront.global_index(fpi))] = true;
        }
    }
    for u in &mut usep[oldnp..np] {
        *u = true;
    }
    for &pi in mesh.locked_points() {
        usep[pidx(pi)] = true;
    }
    for seg in mesh.segments() {
        if let Some(ed) = mesh.edge_descriptor(seg.index()) {
            if ed.domain_in() == domainnr && ed.domain_out() == domainnr {
                usep[pidx(seg[0])] = true;
                usep[pidx(seg[1])] = true;
            }
        }
    }

    Delaunay1Setup { np, usep, startel, pmin, pmax, pmin2, pmax2 }
}

/// `Delaunay1`: the Delaunay tetrahedralization of the front points, new
/// inner points and locked points inside a large start tet; returns the
/// tets, the start tet and the bounding box of the front.
fn delaunay1(
    mesh: &mut Mesh,
    domainnr: i32,
    adfront: &AdFront3,
    oldnp: usize,
) -> (Vec<DelaunayTet>, DelaunayTet, Point3, Point3) {
    let Delaunay1Setup { np, usep, startel, pmin, pmax, mut pmin2, mut pmax2 } =
        delaunay1_setup(mesh, domainnr, adfront, oldnp);
    pmin2 = pmin2 + 0.1 * (pmin2 - pmax2);
    pmax2 = pmax2 + 0.1 * (pmax2 - pmin2);
    let mut st = DelaunayState {
        tempels: vec![startel],
        tettree: BoxTree::new(&pmin2, &pmax2),
        meshnb: MeshNb::default(),
        centers: Vec::new(),
        radi2: Vec::new(),
        freelist: Vec::new(),
        list: SphereList::default(),
        insphere: IndexSet::default(),
        closesphere: IndexSet::default(),
        newels: Vec::new(),
        pc: Point3::default(),
    };
    st.meshnb.add(&mut st.tempels, 1);
    st.list.add_element(1);

    let sp: [Point3; 4] = std::array::from_fn(|k| *mesh.points()[pidx(startel.pnums[k])].point());
    let mut tbox = BBox::<3>::empty();
    for p in &sp {
        tbox.add(p);
    }
    let tpmin = *tbox.pmin();
    let tpmax = *tbox.pmax() + 0.01 * (*tbox.pmax() - tpmin);
    st.tettree.insert(&tpmin, &tpmax, 1);

    if let Some(c) = calc_sphere_center([&sp[0], &sp[1], &sp[2], &sp[3]]) {
        st.pc = c;
    }
    st.centers.push(st.pc);
    st.radi2.push(dist2(&sp[0], &st.pc));

    let n = mesh.points().len();
    st.insphere.set_max_index(n);
    st.closesphere.set_max_index(n);

    // "random" reordering of points
    const PRIMS: [usize; 10] = [211, 223, 227, 229, 233, 239, 241, 251, 257, 263];
    let mut i = 0;
    while np % PRIMS[i] == 0 {
        i += 1;
    }
    let prim = PRIMS[i];
    for p in 0..np {
        let newpi = PointIndex::from_usize((prim * (p + 1)) % np);
        if !usep[pidx(newpi)] {
            continue;
        }
        let newp = *mesh.points()[pidx(newpi)].point();
        st.add_point(mesh, newpi, newp);
    }

    let mut tempels = st.tempels;
    let mut i = tempels.len();
    while i > 0 {
        i -= 1;
        if !tempels[i].pnums[0].is_valid() {
            tempels.swap_remove(i);
        }
    }
    (tempels, startel, pmin, pmax)
}

/// `DelaunayRemoveDegenerated`: removes the tets touching a point of a flat
/// tet among the original points.
fn remove_degenerated(mesh: &Mesh, tempels: &mut Vec<DelaunayTet>, np: usize) {
    let pts = mesh.points();
    let mut badnode = vec![false; pts.len()];
    for el in tempels.iter() {
        let p = |i: usize| *pts[pidx(el.pnums[i])].point();
        let v1: Vec3 = p(1) - p(0);
        let v2: Vec3 = p(2) - p(0);
        let v3: Vec3 = p(3) - p(0);
        let vol = v1.cross(&v2) * v3;
        let h = v1.length() + v2.length() + v3.length();
        if vol.abs() < 1e-8 * (h * h * h) && el.pnums.iter().all(|pi| (pi.nr0() as usize) < np) {
            for pi in el.pnums {
                badnode[pidx(pi)] = true;
            }
        }
        // upstream swaps two points of a local copy here, with no effect
    }
    let mut i = tempels.len();
    while i > 0 {
        i -= 1;
        if tempels[i].pnums.iter().any(|&pi| badnode[pidx(pi)]) {
            tempels.swap_remove(i);
        }
    }
}

/// `DelaunayRemoveTwoTriaTets`: removes flat tets spanned by two adjacent
/// open triangles; returns the open elements that are no face of any tet.
fn remove_two_tria_tets(mesh: &Mesh, tempels: &mut Vec<DelaunayTet>) -> Vec<usize> {
    let np = mesh.points().len();
    let mut bnd_points = vec![false; np];
    for tri in mesh.open_elements() {
        for j in 0..3 {
            bnd_points[pidx(tri[j])] = true;
        }
    }

    let ne = tempels.len();
    let mut p2el: Vec<Vec<usize>> = vec![Vec::new(); np];
    let mut tets3 = Vec::new();
    for (ei, el) in tempels.iter().enumerate() {
        let nbnd = el.pnums.iter().filter(|&&pi| bnd_points[pidx(pi)]).count();
        if nbnd > 1 {
            for pi in el.pnums {
                p2el[pidx(pi)].push(ei);
            }
        }
        if nbnd > 2 {
            tets3.push(ei);
        }
    }
    for row in &mut p2el {
        row.sort();
    }

    let mut face_table = FxHashSet::default();
    for &ei in &tets3 {
        for j in 0..4 {
            let i3 = tempels[ei].face(j);
            if i3.iter().all(|&pi| bnd_points[pidx(pi)]) {
                face_table.insert(sorted3(i3));
            }
        }
    }

    let nopen = mesh.n_open_elements();
    let mut openels = Vec::new();
    for i in 1..=nopen {
        let tri = mesh.open_element(i);
        if !face_table.contains(&sorted3([tri[0], tri[1], tri[2]])) {
            openels.push(i);
        }
    }

    let mut p2sel: Vec<Vec<usize>> = vec![Vec::new(); np];
    for &oi in &openels {
        let tri = mesh.open_element(oi);
        for j in 0..3 {
            p2sel[pidx(tri[j])].push(oi);
        }
    }
    for row in &mut p2sel {
        row.sort();
    }

    let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();
    let mut badnode = vec![false; np];
    for &i in &openels {
        let tri = mesh.open_element(i);
        for edge in 0..3 {
            let mut pi0 = tri[edge];
            let mut pi1 = tri[(edge + 1) % 3];
            if pi0 > pi1 {
                std::mem::swap(&mut pi0, &mut pi1);
            }
            let mut i_other: Option<usize> = None;
            for &ii in &p2sel[pidx(pi0)] {
                if ii == i {
                    continue;
                }
                let to = mesh.open_element(ii);
                if to[0] == pi1 || to[1] == pi1 || to[2] == pi1 {
                    i_other = Some(ii);
                    break;
                }
            }
            if let Some(io) = i_other.filter(|&io| io > i) {
                let to = mesh.open_element(io);
                let mut pi2 = tri[(edge + 2) % 3];
                let mut pi3 = PointIndex::from_nr0(to[0].nr0() - pi0.nr0() + to[1].nr0() - pi1.nr0() + to[2].nr0());
                if pi2 > pi3 {
                    std::mem::swap(&mut pi2, &mut pi3);
                }
                for &ei in &p2el[pidx(pi2)] {
                    let el = &tempels[ei];
                    if el.pnums.contains(&pi3) {
                        let (p1, p2, p3, p4) = (pt(pi0), pt(pi1), pt(pi2), pt(pi3));
                        let v1: Vec3 = p2 - p1;
                        let v2: Vec3 = p3 - p1;
                        let v3: Vec3 = p4 - p1;
                        let vol = v1.cross(&v2) * v3;
                        let h = v1.length() + v2.length() + v3.length();
                        if vol.abs() < 1e-4 * (h * h * h) {
                            badnode[pidx(pi2)] = true;
                            badnode[pidx(pi3)] = true;
                        }
                        break;
                    }
                }
            }
        }
    }

    let mut i = ne;
    while i > 0 {
        i -= 1;
        if tempels[i].pnums.iter().any(|&pi| badnode[pidx(pi)]) {
            tempels.swap_remove(i);
        }
    }
    openels
}

/// `DelaunayRemoveIntersecting`: removes tets that intersect an open element
/// not covered by tets.
fn remove_intersecting(mesh: &Mesh, tempels: &mut Vec<DelaunayTet>, openels: &[usize], pmin: Point3, pmax: Point3) {
    if openels.is_empty() {
        return;
    }
    let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();
    let mut setree = BoxTree::<3, i32>::new(&pmin, &pmax);
    for &fnr in openels {
        if fnr != 0 {
            let tri = mesh.open_element(fnr);
            let mut ltpmin = pt(tri[0]);
            let mut ltpmax = ltpmin;
            for k in 1..3 {
                ltpmin.set_to_min(&pt(tri[k]));
                ltpmax.set_to_max(&pt(tri[k]));
            }
            setree.insert(&ltpmin, &ltpmax, fnr as i32);
        }
    }

    let mut i = 1;
    while i <= tempels.len() {
        let el = tempels[i - 1];
        let pp: [Point3; 4] = std::array::from_fn(|j| pt(el.pnums[j]));
        let tetpi: [i32; 4] = std::array::from_fn(|j| el.pnums[j].nr1());
        let mut tetpmin = pp[0];
        let mut tetpmax = tetpmin;
        for p in &pp[1..] {
            tetpmin.set_to_min(p);
            tetpmax.set_to_max(p);
        }
        tetpmin = tetpmin + 0.01 * (tetpmin - tetpmax);
        tetpmax = tetpmax + 0.01 * (tetpmax - tetpmin);
        let neartrias = setree.get_intersecting(&tetpmin, &tetpmax);
        let mut intersect = false;
        for &j in &neartrias {
            let tri = mesh.open_element(j as usize);
            let tripp: [Point3; 3] = std::array::from_fn(|k| pt(tri[k]));
            let tripi: [i32; 3] = std::array::from_fn(|k| tri[k].nr1());
            if intersect_tet_triangle(
                [&pp[0], &pp[1], &pp[2], &pp[3]],
                [&tripp[0], &tripp[1], &tripp[2]],
                Some((&tetpi, &tripi)),
            ) {
                intersect = true;
                break;
            }
        }
        if intersect {
            tempels.swap_remove(i - 1);
        } else {
            i += 1;
        }
    }
}

/// `DelaunayRemoveOuter`: classifies connected groups of tets (not separated
/// by open faces) by the inside test of the first tet's centroid and removes
/// the outer ones.
fn remove_outer(mesh: &Mesh, tempels: &mut Vec<DelaunayTet>, adfront: &AdFront3) {
    let boundaryfaces: FxHashSet<[PointIndex; 3]> =
        mesh.open_elements().iter().map(|tri| sorted3([tri[0], tri[1], tri[2]])).collect();
    for el in tempels.iter_mut() {
        el.nb = [0; 4];
    }

    let np = mesh.points().len();
    let mut elsonpoint: Vec<Vec<i32>> = vec![Vec::new(); np];
    for (i, el) in tempels.iter().enumerate() {
        let mut i4 = el.pnums;
        i4.sort();
        elsonpoint[pidx(i4[0])].push(i as i32 + 1);
        elsonpoint[pidx(i4[1])].push(i as i32 + 1);
    }

    for p in 0..np {
        let pi = PointIndex::from_usize(p);
        let mut faceht: HashMap<[PointIndex; 3], (i32, i32)> = HashMap::default();
        for &i in &elsonpoint[p] {
            for j in 1..=4 {
                let el = tempels[(i - 1) as usize];
                let f = el.face(j - 1);
                let mut hel = Element2d::trig(f);
                hel.invert();
                hel.normalize_numbering();
                if hel[0] == pi {
                    let i3 = [hel[0], hel[1], hel[2]];
                    if !boundaryfaces.contains(&i3) {
                        if let Some(&(e, fj)) = faceht.get(&i3) {
                            tempels[(i - 1) as usize].nb[j - 1] = e;
                            tempels[(e - 1) as usize].nb[(fj - 1) as usize] = i;
                        } else {
                            hel.invert();
                            hel.normalize_numbering();
                            faceht.insert([hel[0], hel[1], hel[2]], (i, j as i32));
                        }
                    }
                }
            }
        }
    }

    let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();
    let ne = tempels.len();
    let mut inner = vec![false; ne + 1];
    let mut outer = vec![false; ne + 1];
    let mut lowest_undefined_el = 1;
    while let Some(i) = (lowest_undefined_el..=ne).find(|&i| !inner[i] && !outer[i]) {
        lowest_undefined_el = i + 1;
        let el = tempels[i - 1];
        let ci = center4(&pt(el.pnums[0]), &pt(el.pnums[1]), &pt(el.pnums[2]), &pt(el.pnums[3]));
        let inside = adfront.inside(&ci);
        let mut elstack = vec![i as i32];
        while let Some(ei) = elstack.pop() {
            let e = ei as usize;
            if !inner[e] && !outer[e] {
                if inside {
                    inner[e] = true;
                } else {
                    outer[e] = true;
                }
                for j in 0..4 {
                    let nb = tempels[e - 1].nb[j];
                    if nb != 0 {
                        elstack.push(nb);
                    }
                }
            }
        }
    }

    let mut i = ne;
    while i >= 1 {
        if outer[i] {
            tempels.swap_remove(i - 1);
        }
        i -= 1;
    }
}

impl Meshing3 {
    /// Adds inner points from the mesh size tree: cuts the tree's boxes at
    /// the front, marks the inner ones, refines them to the maximal size and
    /// adds their centres; then adds outer points of a coarse tree around the
    /// front (`BlockFillLocalH`).
    pub fn block_fill_local_h(&mut self, mesh: &mut Mesh, mp: &MeshingParameters) {
        let filldist = mp.filldist;
        let adfront = self.front_mut();
        adfront.create_trees();

        let mut bbox = BBox::<3>::empty();
        let mut maxh: f64 = 0.0;
        for i in 1..=adfront.nf() {
            let el = *adfront.face(i);
            for j in 1..=3 {
                let p1 = *adfront.point(el.pnum_mod(j));
                let p2 = *adfront.point(el.pnum_mod(j + 1));
                let hi = dist(&p1, &p2);
                if hi > maxh {
                    maxh = hi;
                }
                bbox.add(&p1);
            }
        }

        let mut mpmin = *bbox.pmin();
        let mut mpmax = *bbox.pmax();
        let mpc = center2(&mpmin, &mpmax);
        let d = max3(mpmax[0] - mpmin[0], mpmax[1] - mpmin[1], mpmax[2] - mpmin[2]) / 2.0;
        mpmin = mpc - Vec3::splat(d);
        mpmax = mpc + Vec3::splat(d);
        let meshbox = Box3d::from_points(&mpmin, &mpmax);
        let mut loch2 = LocalH::new(mpmin, mpmax, 1.0, 3);

        if mp.maxh < maxh {
            maxh = mp.maxh;
        }

        let mut loch =
            mesh.local_h_mut(1).expect("no mesh size function").copy_in(&bbox).expect("mesh size box misses the front");

        let face_box = |adfront: &AdFront3, i: i32| -> (Point3, Point3) {
            let el = *adfront.face(i);
            let mut pmin = *adfront.point(el[0]);
            let mut pmax = pmin;
            for j in 2..=3 {
                let p = adfront.point(el.pnum(j));
                pmin.set_to_min(p);
                pmax.set_to_max(p);
            }
            (pmin, pmax)
        };

        let adfront = self.front_mut();
        let mut npoints;
        loop {
            loch.clear_flags();
            for i in 1..=adfront.nf() {
                let el = *adfront.face(i);
                let mut b = BBox::from_point(*adfront.point(el[0]));
                b.add(adfront.point(el[1]));
                b.add(adfront.point(el[2]));
                let filld = filldist * b.diam();
                b.increase(filld);
                loch.cut_boundary(&b);
            }
            loch.find_inner_boxes(&*adfront);
            npoints = loch.inner_points();
            let mut changed = false;
            for p in &npoints {
                if loch.get_h(*p) > 1.5 * maxh {
                    loch.set_h(*p, maxh);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }

        for p in &npoints {
            if meshbox.contains(p) {
                let gpnum = mesh.add_point(*p);
                self.front_mut().add_point(*p, gpnum);
            }
        }

        let adfront = self.front_mut();
        loch2.clear_flags();
        for i in 1..=adfront.nf() {
            let (pmin, pmax) = face_box(adfront, i);
            loch2.set_h(center2(&pmin, &pmax), dist(&pmin, &pmax));
        }
        for i in 1..=adfront.nf() {
            let (mut pmin, mut pmax) = face_box(adfront, i);
            let filld = filldist * dist(&pmin, &pmax);
            pmin -= Vec3::splat(filld);
            pmax += Vec3::splat(filld);
            loch2.cut_boundary(&BBox::new(pmin, pmax));
        }
        loch2.find_inner_boxes(&*adfront);
        let npoints = loch2.outer_points();
        for p in &npoints {
            if meshbox.contains(p) {
                let gpnum = mesh.add_point(*p);
                self.front_mut().add_point(*p, gpnum);
            }
        }
    }

    /// The modern Delaunay step: exact tetrahedralization, front faces
    /// recovered by flips, tets classified against the front
    /// ([`crate::delaunay_modern`]); the inner tets are added to `mesh`.
    fn delaunay_modern(&mut self, mesh: &mut Mesh, domainnr: i32, oldnp: usize) {
        let Delaunay1Setup { np, usep, startel, .. } = delaunay1_setup(mesh, domainnr, self.front(), oldnp);
        let pts: Vec<[f64; 3]> = mesh
            .points()
            .iter()
            .map(|p| {
                let q = p.point();
                [q[0], q[1], q[2]]
            })
            .collect();
        let raw = |pi: PointIndex| pidx(pi) as u32;
        let start = startel.pnums.map(raw);
        let insert: Vec<u32> = (0..np).filter(|&i| usep[i]).map(|i| i as u32).collect();
        let faces: Vec<[u32; 3]> =
            mesh.open_elements().iter().filter(|f| f.np() == 3).map(|f| [raw(f[0]), raw(f[1]), raw(f[2])]).collect();
        let (inner, stats) = crate::delaunay_modern::tetrahedralize_recover(&pts, start, &insert, &faces);
        if std::env::var_os("NG_DELAUNAY_STATS").is_some() {
            eprintln!("recovery: {stats:?}; {} inner tets", inner.len());
        }
        for t in inner {
            let mut el = Element::from_np(4).unwrap_or_else(|_| unreachable!());
            for k in 0..4 {
                el[k] = PointIndex::from_usize(t[k] as usize);
            }
            let p = |k: usize| *mesh.points()[pidx(el[k])].point();
            let (v1, v2, v3): (Vec3, Vec3, Vec3) = (p(1) - p(0), p(2) - p(0), p(3) - p(0));
            if v1.cross(&v2) * v3 > 0.0 {
                let (a, b) = (el[2], el[3]);
                el[2] = b;
                el[3] = a;
            }
            mesh.add_volume_element(el);
        }
        mesh.find_open_elements(domainnr);
        mesh.compress();
    }

    /// Delaunay meshing of the front (`Meshing3::Delaunay`): optional block
    /// filling, Delaunay tetrahedralization, swap optimization towards the
    /// front, removal of degenerate, intersecting and outer tets; the tets
    /// are added to `mesh`, then open elements are recomputed and the mesh
    /// compressed.
    pub fn delaunay(&mut self, mesh: &mut Mesh, domainnr: i32, mp: &MeshingParameters) {
        let oldnp = mesh.points().len();
        if mp.blockfill {
            self.block_fill_local_h(mesh, mp);
        }
        let np = mesh.points().len();
        if mp.modern {
            self.delaunay_modern(mesh, domainnr, oldnp);
            return;
        }

        let (tempels, startel, pmin, pmax) = delaunay1(mesh, domainnr, self.front(), oldnp);

        // improve the Delaunay mesh by swapping
        let mut tempels = {
            let mut tempmesh = Mesh::new();
            for p in mesh.points() {
                tempmesh.add_point(*p.point());
            }
            let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();
            for t in &tempels {
                let mut el = Element::from_np(4).unwrap_or_else(|_| unreachable!());
                el.pnums_mut().copy_from_slice(&t.pnums);
                el.set_index(VolumeRegionIndex::from_nr1(1));
                let v1: Vec3 = pt(el[1]) - pt(el[0]);
                let v2: Vec3 = pt(el[2]) - pt(el[0]);
                let v3: Vec3 = pt(el[3]) - pt(el[0]);
                if v1.cross(&v2) * v3 > 0.0 {
                    let (a, b) = (el[2], el[3]);
                    el[2] = b;
                    el[3] = a;
                }
                tempmesh.add_volume_element(el);
            }

            tempmesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 0));
            tempmesh.add_face_descriptor(FaceRegion::new(2, 1, 0, 0));
            for i in 1..=mesh.n_open_elements() {
                let mut sel = *mesh.open_element(i);
                sel.set_index(FaceRegionIndex::from_nr1(1));
                tempmesh.add_surface_element(sel);
                let (a, b) = (sel[1], sel[2]);
                sel[1] = b;
                sel[2] = a;
                tempmesh.add_surface_element(sel);
            }
            for i in 0..4 {
                let mut sf = Element2d::trig(startel.face(i));
                sf.set_index(FaceRegionIndex::from_nr1(1));
                tempmesh.add_surface_element(sf);
            }
            for p in 0..tempmesh.points().len() {
                tempmesh.add_locked_point(PointIndex::from_usize(p));
            }

            {
                tempmesh.compress();
                tempmesh.find_open_elements(0);
                let mut meshopt = MeshOptimize3d::new(&mut tempmesh, mp, OptimizeGoal::Conform);
                for i in 0..10 {
                    if i % 5 == 0 {
                        meshopt.mesh().free_open_elements_environment(1);
                    }
                    meshopt.swap_improve(None);
                }
                meshopt.mesh().compress();
            }
            tempmesh
                .volume_elements()
                .iter()
                .map(|el| DelaunayTet::new([el[0], el[1], el[2], el[3]]))
                .collect::<Vec<_>>()
        };

        let stats = std::env::var_os("NG_DELAUNAY_STATS").is_some();
        let n0 = tempels.len();
        remove_degenerated(mesh, &mut tempels, np);
        let n1 = tempels.len();
        let openels = remove_two_tria_tets(mesh, &mut tempels);
        let n2 = tempels.len();
        remove_intersecting(mesh, &mut tempels, &openels, pmin, pmax);
        let n3 = tempels.len();
        remove_outer(mesh, &mut tempels, self.front());
        if stats {
            eprintln!(
                "cleanup: degenerated -{}, two-tria -{}, intersecting -{} ({} uncovered), outer -{}; {} tets",
                n0 - n1,
                n1 - n2,
                n2 - n3,
                openels.len(),
                n3 - tempels.len(),
                tempels.len()
            );
        }

        for t in &tempels {
            let mut el = Element::from_np(4).unwrap_or_else(|_| unreachable!());
            el.pnums_mut().copy_from_slice(&t.pnums);
            mesh.add_volume_element(el);
        }
        mesh.find_open_elements(domainnr);
        mesh.compress();
    }
}
