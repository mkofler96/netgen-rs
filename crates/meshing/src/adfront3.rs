//! The advancing front for volume meshing (`AdFront3` in `adfront3.hpp` /
//! `adfront3.cpp`) and its spatial hash (`GeomSearch3d` in
//! `geomsearch.hpp` / `geomsearch.cpp`).
//!
//! Faces are numbered from 1 like upstream (`GetFace(i)`), points by
//! [`Front3PointIndex`]. Deleted points are reused (last deleted first), and
//! the face list is compacted when the internal tables are rebuilt, both
//! like upstream, so face numbers and selection order match.

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::geomtest3d::intersect_triangle_line;
use netgen_gprim::point::center3;
use netgen_gprim::{dist2, max2, min2, Box3d, Point3, Vec3};
use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::PointIndex;

use crate::index::{Front3PointIndex, LocalPointIndex};
use crate::linalg::{calc_inverse, DenseMatrix};
use crate::mini::MiniElement2d;

/// A face in front numbering (`FrontElement2d`).
pub type FrontElement2d = MiniElement2d<Front3PointIndex>;
/// A face in local numbering (`MiniElement2d`).
pub type LocalFace = MiniElement2d<LocalPointIndex>;

/// A point of the front (`FrontPoint3`).
#[derive(Clone, Copy, Debug)]
pub struct FrontPoint3 {
    p: Point3,
    globalindex: PointIndex,
    nfacetopoint: i32,
    frontnr: i32,
    cluster: Front3PointIndex,
}

impl FrontPoint3 {
    fn new(p: Point3, globalindex: PointIndex) -> Self {
        Self { p, globalindex, nfacetopoint: 0, frontnr: 1000, cluster: Front3PointIndex::INVALID }
    }

    /// Coordinates (`P`).
    pub fn p(&self) -> &Point3 {
        &self.p
    }

    /// The mesh point (`GlobalIndex`).
    pub fn global_index(&self) -> PointIndex {
        self.globalindex
    }

    /// Does the point still belong to a face? (`Valid`)
    pub fn valid(&self) -> bool {
        self.nfacetopoint >= 0
    }

    /// Distance to the original boundary in front generations (`FrontNr`).
    pub fn front_nr(&self) -> i32 {
        self.frontnr
    }

    fn remove_face(&mut self) {
        self.nfacetopoint -= 1;
        if self.nfacetopoint == 0 {
            self.nfacetopoint = -1;
        }
    }

    fn dec_front_nr(&mut self, afrontnr: i32) {
        if self.frontnr > afrontnr {
            self.frontnr = afrontnr;
        }
    }
}

/// A face of the front (`FrontFace`).
#[derive(Clone, Copy, Debug)]
pub struct FrontFace {
    f: FrontElement2d,
    qualclass: i32,
    oldfront: i8,
    hashvalue: i32,
    cluster: Front3PointIndex,
}

impl FrontFace {
    fn new(f: FrontElement2d) -> Self {
        Self { f, qualclass: 1, oldfront: 0, hashvalue: 0, cluster: Front3PointIndex::INVALID }
    }

    /// The face (`Face`).
    pub fn face(&self) -> &FrontElement2d {
        &self.f
    }

    /// Quality class: 1 is best, grows with failed attempts (`QualClass`).
    pub fn qual_class(&self) -> i32 {
        self.qualclass
    }

    /// Is the face still in the front? (`Valid`)
    pub fn valid(&self) -> bool {
        !self.f.is_deleted()
    }

    /// The connected component of the front (`Cluster`).
    pub fn cluster(&self) -> Front3PointIndex {
        self.cluster
    }

    fn invalidate(&mut self) {
        self.f.delete();
        self.oldfront = 0;
        self.qualclass = 1000;
    }
}

/// `int(x)`: truncation; out-of-range values saturate (as on ARM64).
fn trunc(x: f64) -> i32 {
    x as i32
}

/// Spatial hash of the front faces (`GeomSearch3d`): a regular grid of
/// buckets over the bounding box of the front, sized by the mean face extent.
#[derive(Clone, Debug)]
pub struct GeomSearch3d {
    hashtable: Vec<Vec<i32>>,
    minext: Point3,
    maxext: Point3,
    maxextreal: Point3,
    elemsize: Vec3,
    size: [i32; 3],
    reset: bool,
    hashcount: i32,
}

impl Default for GeomSearch3d {
    fn default() -> Self {
        Self {
            hashtable: Vec::new(),
            minext: Point3::splat(0.0),
            maxext: Point3::splat(0.0),
            maxextreal: Point3::splat(0.0),
            elemsize: Vec3::splat(0.0),
            size: [0; 3],
            reset: true,
            hashcount: 1,
        }
    }
}

impl GeomSearch3d {
    /// Bounding box of the first three points of `elem` (`ElemMaxExt`).
    fn elem_max_ext(points: &[FrontPoint3], elem: &FrontElement2d) -> (Point3, Point3) {
        let p0 = points[fp(elem[0])].p;
        let (mut minp, mut maxp) = (p0, p0);
        for i in 2..=3 {
            let p = points[fp(elem.pnum(i))].p;
            for k in 0..3 {
                maxp[k] = max2(p[k], maxp[k]);
                minp[k] = min2(p[k], minp[k]);
            }
        }
        (minp, maxp)
    }

    /// (Re)builds the buckets for all `faces` (`Create`). The grid is laid
    /// out only on the first call.
    fn create(&mut self, points: &[FrontPoint3], faces: &[FrontFace]) {
        let n = (self.size[0] * self.size[1] * self.size[2]) as usize;
        if self.reset {
            const HASHELEMSIZEFACTOR: f64 = 4.0;
            self.reset = false;
            let (mn, mx) = Self::elem_max_ext(points, &faces[0].f);
            self.minext = mn;
            self.maxext = mx;
            let mut midext = Vec3::splat(0.0);
            for face in faces {
                let (minp, maxp) = Self::elem_max_ext(points, &face.f);
                for k in 0..3 {
                    self.minext[k] = min2(minp[k], self.minext[k]);
                    self.maxext[k] = max2(maxp[k], self.maxext[k]);
                }
                midext += maxp - minp;
            }
            self.maxextreal = self.maxext;
            self.maxext = self.maxext + 1e-4 * (self.maxext - self.minext);
            midext *= 1.0 / faces.len() as f64;
            let boxext = self.maxext - self.minext;

            let nfaces = faces.len() as i32;
            for k in 0..3 {
                self.size[k] = trunc(boxext[k] / midext[k] / HASHELEMSIZEFACTOR + 1.0).min(nfaces);
            }
            for k in 0..3 {
                self.elemsize[k] = boxext[k] / f64::from(self.size[k]);
            }
            let n = (self.size[0] * self.size[1] * self.size[2]) as usize;
            self.hashtable = vec![Vec::new(); n];
        } else {
            for b in &mut self.hashtable[..n] {
                b.clear();
            }
        }
        for (i, face) in faces.iter().enumerate() {
            self.add_elem(points, &face.f, i as i32 + 1);
        }
    }

    fn bucket_range(&self, minp: &Point3, maxp: &Point3) -> [(i32, i32); 3] {
        std::array::from_fn(|k| {
            (
                trunc((minp[k] - self.minext[k]) / self.elemsize[k] + 1.0),
                trunc((maxp[k] - self.minext[k]) / self.elemsize[k] + 1.0),
            )
        })
    }

    /// Adds face `elemnum` (1-based) to the buckets it touches (`AddElem`).
    ///
    /// # Panics
    ///
    /// If the face lies outside the grid (upstream throws "Illegal position
    /// in Geomsearch").
    fn add_elem(&mut self, points: &[FrontPoint3], elem: &FrontElement2d, elemnum: i32) {
        let (minp, maxp) = Self::elem_max_ext(points, elem);
        let r = self.bucket_range(&minp, &maxp);
        let s = self.size;
        for ix in r[0].0..=r[0].1 {
            for iy in r[1].0..=r[1].1 {
                for iz in r[2].0..=r[2].1 {
                    let ind = ix + (iy - 1) * s[0] + (iz - 1) * s[1] * s[0];
                    assert!(ind >= 1 && ind <= s[0] * s[1] * s[2], "Illegal position in Geomsearch: {ix},{iy},{iz}");
                    self.hashtable[(ind - 1) as usize].push(elemnum);
                }
            }
        }
    }

    /// The faces of the cluster of face `fstind` with a corner or the centroid
    /// within `xh` of `p0`, each once, appended in bucket order (`GetLocals`).
    fn get_locals(
        &mut self,
        points: &[FrontPoint3],
        faces: &mut [FrontFace],
        locfaces: &mut Vec<FrontElement2d>,
        findex: &mut Vec<i32>,
        fstind: i32,
        p0: &Point3,
        xh: f64,
    ) {
        self.hashcount += 1;
        let v = Vec3::splat(xh);
        let mut minp = *p0 - v;
        let mut maxp = *p0 + v;
        for k in 0..3 {
            minp[k] = max2(self.minext[k], minp[k]);
            maxp[k] = min2(self.maxextreal[k], maxp[k]);
        }
        let cluster = faces[(fstind - 1) as usize].cluster;
        let r = self.bucket_range(&minp, &maxp);
        let s = self.size;
        let xh2 = xh * xh;
        for ix in r[0].0..=r[0].1 {
            for iy in r[1].0..=r[1].1 {
                for iz in r[2].0..=r[2].1 {
                    let ind = ix + (iy - 1) * s[0] + (iz - 1) * s[1] * s[0];
                    for &i in &self.hashtable[(ind - 1) as usize] {
                        let face = &mut faces[(i - 1) as usize];
                        if face.cluster == cluster && face.valid() && face.hashvalue != self.hashcount && i != fstind {
                            let f = &face.f;
                            let (p1, p2, p3) = (points[fp(f[0])].p, points[fp(f[1])].p, points[fp(f[2])].p);
                            let midp = center3(&p1, &p2, &p3);
                            if dist2(&p1, p0) <= xh2
                                || dist2(&p2, p0) <= xh2
                                || dist2(&p3, p0) <= xh2
                                || dist2(&midp, p0) <= xh2
                            {
                                locfaces.push(*f);
                                findex.push(i);
                                face.hashvalue = self.hashcount;
                            }
                        }
                    }
                }
            }
        }
    }
}

#[inline]
fn fp(pi: Front3PointIndex) -> usize {
    pi.idx().expect("invalid front point")
}

/// Signed volume contribution of a front face (`1/6 (x1+x2+x3) * ...`).
fn face_volume(points: &[FrontPoint3], f: &FrontElement2d) -> f64 {
    let p1 = points[fp(f[0])].p;
    let p2 = points[fp(f[1])].p;
    let p3 = points[fp(f[2])].p;
    let mut v =
        1.0 / 6.0 * (p1[0] + p2[0] + p3[0]) * ((p2[1] - p1[1]) * (p3[2] - p1[2]) - (p2[2] - p1[2]) * (p3[1] - p1[1]));
    if f.np() == 4 {
        let p4 = points[fp(f[3])].p;
        v += 1.0 / 6.0
            * (p1[0] + p3[0] + p4[0])
            * ((p3[1] - p1[1]) * (p4[2] - p1[2]) - (p3[2] - p1[2]) * (p4[1] - p1[1]));
    }
    v
}

/// The advancing front (`AdFront3`).
#[derive(Clone, Debug)]
pub struct AdFront3 {
    points: Vec<FrontPoint3>,
    faces: Vec<FrontFace>,
    delpointl: Vec<Front3PointIndex>,
    connectedpairs: Option<Vec<Vec<Front3PointIndex>>>,
    nff: i32,
    nff4: i32,
    vol: f64,
    hashtable: GeomSearch3d,
    hashon: bool,
    hashcreated: bool,
    rebuildcounter: i32,
    lasti: i32,
    minval: i32,
    invpindex: Vec<LocalPointIndex>,
    pingroup: Vec<bool>,
    facetree: Option<BoxTree<3, i32>>,
}

impl Default for AdFront3 {
    fn default() -> Self {
        Self::new()
    }
}

impl AdFront3 {
    /// An empty front.
    pub fn new() -> Self {
        Self {
            points: Vec::new(),
            faces: Vec::new(),
            delpointl: Vec::new(),
            connectedpairs: None,
            nff: 0,
            nff4: 0,
            vol: 0.0,
            hashtable: GeomSearch3d::default(),
            hashon: true,
            hashcreated: false,
            rebuildcounter: -1,
            lasti: 0,
            minval: -1,
            invpindex: Vec::new(),
            pingroup: Vec::new(),
            facetree: None,
        }
    }

    /// Number of point slots (`GetNP`).
    pub fn np(&self) -> usize {
        self.points.len()
    }

    /// Coordinates of point `pi` (`GetPoint`).
    pub fn point(&self, pi: Front3PointIndex) -> &Point3 {
        &self.points[fp(pi)].p
    }

    /// The points.
    pub fn points(&self) -> &[FrontPoint3] {
        &self.points
    }

    /// Number of faces in the front (`GetNF`).
    pub fn nf(&self) -> i32 {
        self.nff
    }

    /// Face slot `i`, 1-based (`GetFace`).
    pub fn face(&self, i: i32) -> &FrontElement2d {
        &self.faces[(i - 1) as usize].f
    }

    /// The face slots, deleted ones included (`Faces`).
    pub fn faces(&self) -> &[FrontFace] {
        &self.faces
    }

    /// Is the front empty? (`Empty`)
    pub fn is_empty(&self) -> bool {
        self.nff == 0
    }

    /// Has the front no faces with `elnp` points (4: quads, else
    /// triangles)? (`Empty(elnp)`)
    pub fn is_empty_np(&self, elnp: usize) -> bool {
        if elnp == 4 {
            self.nff4 == 0
        } else {
            self.nff - self.nff4 == 0
        }
    }

    /// The mesh point of front point `pi` (`GetGlobalIndex`).
    pub fn global_index(&self, pi: Front3PointIndex) -> PointIndex {
        self.points[fp(pi)].globalindex
    }

    /// Volume enclosed by the front (`Volume`).
    pub fn volume(&self) -> f64 {
        self.vol
    }

    /// Adds a point, reusing the most recently freed slot (`AddPoint`).
    pub fn add_point(&mut self, p: Point3, globind: PointIndex) -> Front3PointIndex {
        if let Some(pi) = self.delpointl.pop() {
            self.points[fp(pi)] = FrontPoint3::new(p, globind);
            pi
        } else {
            self.points.push(FrontPoint3::new(p, globind));
            Front3PointIndex::from_usize(self.points.len() - 1)
        }
    }

    /// Adds a face; returns its number, 1-based (`AddFace`).
    pub fn add_face(&mut self, aface: FrontElement2d) -> i32 {
        self.nff += 1;
        for &pi in aface.pnums() {
            self.points[fp(pi)].nfacetopoint += 1;
        }
        self.vol += face_volume(&self.points, &aface);
        if aface.np() == 4 {
            self.nff4 += 1;
        }

        let mut minfn = 1000;
        for (i, &pi) in aface.pnums().iter().enumerate() {
            let fpn = self.points[fp(pi)].frontnr;
            if i == 0 || fpn < minfn {
                minfn = fpn;
            }
        }

        let mut cluster = Front3PointIndex::INVALID;
        for &pi in aface.pnums() {
            if self.points[fp(pi)].cluster.is_valid() {
                cluster = self.points[fp(pi)].cluster;
            }
        }
        for &pi in aface.pnums() {
            self.points[fp(pi)].cluster = cluster;
        }
        for &pi in aface.pnums() {
            self.points[fp(pi)].dec_front_nr(minfn + 1);
        }

        let mut ff = FrontFace::new(aface);
        ff.cluster = cluster;
        self.faces.push(ff);
        let nfn = self.faces.len() as i32;
        if self.hashon && self.hashcreated {
            self.hashtable.add_elem(&self.points, &aface, nfn);
        }
        nfn
    }

    /// Removes face `fi` (1-based); points without faces are freed
    /// (`DeleteFace`).
    pub fn delete_face(&mut self, fi: i32) {
        self.nff -= 1;
        let face = self.faces[(fi - 1) as usize].f;
        for &pi in face.pnums() {
            let p = &mut self.points[fp(pi)];
            p.remove_face();
            if !p.valid() {
                self.delpointl.push(pi);
            }
        }
        self.vol -= face_volume(&self.points, &face);
        if face.np() == 4 {
            self.nff4 -= 1;
        }
        self.faces[(fi - 1) as usize].invalidate();
    }

    /// Records that `pair` must be connected by an element edge (prism
    /// meshing) (`AddConnectedPair`). The table covers the points existing
    /// at the first call.
    pub fn add_connected_pair(&mut self, pair: [Front3PointIndex; 2]) {
        let np = self.points.len();
        let table = self.connectedpairs.get_or_insert_with(|| vec![Vec::new(); np]);
        table[fp(pair[0])].push(pair[1]);
        table[fp(pair[1])].push(pair[0]);
    }

    /// Raises the quality class of face `fi` (`IncrementClass`).
    pub fn increment_class(&mut self, fi: i32) {
        self.faces[(fi - 1) as usize].qualclass += 1;
    }

    /// Resets the quality class of face `fi` to 1 (`ResetClass`).
    pub fn reset_class(&mut self, fi: i32) {
        let f = &mut self.faces[(fi - 1) as usize];
        if f.qualclass > 1 {
            f.qualclass = 1;
            f.oldfront = 0;
        }
    }

    /// Marks the points of the initial faces as front generation 0
    /// (`SetStartFront`).
    pub fn set_start_front(&mut self, _baseelnp: usize) {
        for face in &self.faces {
            if face.valid() {
                for j in 0..3 {
                    self.points[fp(face.f[j])].dec_front_nr(0);
                }
            }
        }
    }

    /// Builds the face search tree (`CreateTrees`).
    pub fn create_trees(&mut self) {
        let mut pmin = Point3::default();
        let mut pmax = Point3::default();
        for (i, p) in self.points.iter().enumerate() {
            if i == 0 {
                pmin = p.p;
                pmax = p.p;
            } else {
                pmin.set_to_min(&p.p);
                pmax.set_to_max(&p.p);
            }
        }
        pmax = pmax + 0.5 * (pmax - pmin);
        pmin = pmin + 0.5 * (pmin - pmax);
        let mut tree = BoxTree::new(&pmin, &pmax);
        for i in 1..=self.nf() {
            let el = *self.face(i);
            let mut pmin = *self.point(el[0]);
            let mut pmax = pmin;
            for j in 1..3 {
                let p = self.point(el[j]);
                pmin.set_to_min(p);
                pmax.set_to_max(p);
            }
            pmax = pmax + 0.01 * (pmax - pmin);
            pmin = pmin + 0.01 * (pmin - pmax);
            tree.insert(&pmin, &pmax, i);
        }
        self.facetree = Some(tree);
    }

    /// Faces whose boxes meet `[pmin, pmax]`, from the tree of
    /// [`create_trees`](Self::create_trees) (`GetIntersectingFaces`).
    pub fn intersecting_faces(&self, pmin: &Point3, pmax: &Point3) -> Vec<i32> {
        self.facetree.as_ref().expect("create_trees not called").get_intersecting(pmin, pmax)
    }

    /// Bounding box of the first three points of face `i` (1-based)
    /// (`GetFaceBoundingBox`).
    pub fn face_bounding_box(&self, i: i32) -> Box3d {
        let f = &self.faces[(i - 1) as usize].f;
        let mut b = Box3d::from_point(&self.points[fp(f[0])].p);
        b.add_point(&self.points[fp(f[1])].p);
        b.add_point(&self.points[fp(f[2])].p);
        b
    }

    fn rebuild_internal_tables(&mut self) {
        let mut hi = 0;
        for i in 0..self.faces.len() {
            if self.faces[i].valid() {
                hi += 1;
                if hi < i + 1 {
                    self.faces[hi - 1] = self.faces[i];
                }
            }
        }
        self.faces.truncate(self.nff as usize);

        let np = self.points.len();
        for (i, p) in self.points.iter_mut().enumerate() {
            p.cluster = Front3PointIndex::from_usize(i);
        }

        loop {
            let mut change = false;
            for i in 0..self.faces.len() {
                let el = self.faces[i].f;
                let mut mini = self.points[fp(el[0])].cluster;
                let mut maxi = mini;
                for j in 2..=3 {
                    let ci = self.points[fp(el.pnum(j))].cluster;
                    if ci < mini {
                        mini = ci;
                    }
                    if ci > maxi {
                        maxi = ci;
                    }
                }
                if mini < maxi {
                    change = true;
                    for j in 1..=3 {
                        self.points[fp(el.pnum(j))].cluster = mini;
                    }
                }
            }
            if !change {
                break;
            }
        }

        for face in &mut self.faces {
            face.cluster = self.points[fp(face.f[0])].cluster;
        }

        let mut clvol = vec![0.0; np];
        for face in &self.faces {
            clvol[fp(face.cluster)] += face_volume(&self.points, &face.f);
        }

        if clvol.iter().any(|&v| v < 0.0) {
            for face in &mut self.faces {
                face.cluster = Front3PointIndex::from_nr0(0);
            }
            for p in &mut self.points {
                p.cluster = Front3PointIndex::from_nr0(0);
            }
        }

        if self.hashon {
            self.hashtable.create(&self.points, &self.faces);
        }
    }

    /// Picks the next face to mesh: the one with the smallest quality class
    /// plus front generations, scanning on from the last choice
    /// (`SelectBaseElement`). Rebuilds the internal tables every
    /// `nff / 10 + 1` calls.
    pub fn select_base_element(&mut self) -> i32 {
        if self.rebuildcounter <= 0 {
            self.rebuild_internal_tables();
            self.rebuildcounter = self.nff / 10 + 1;
            self.lasti = 0;
        }
        self.rebuildcounter -= 1;

        let value = |s: &Self, i: usize| {
            let f = &s.faces[i];
            f.qualclass + s.points[fp(f.f[0])].frontnr + s.points[fp(f.f[1])].frontnr + s.points[fp(f.f[2])].frontnr
        };

        let mut fstind = 0;
        let mut i = self.lasti as usize + 1;
        while i <= self.faces.len() && fstind == 0 {
            if self.faces[i - 1].valid() {
                let hi = value(self, i - 1);
                if hi <= self.minval {
                    self.minval = hi;
                    fstind = i as i32;
                    self.lasti = fstind;
                }
            }
            i += 1;
        }

        if fstind == 0 {
            self.minval = i32::MAX;
            for i in 1..=self.faces.len() {
                if self.faces[i - 1].valid() {
                    let hi = value(self, i - 1);
                    if hi <= self.minval {
                        self.minval = hi;
                        fstind = i as i32;
                        self.lasti = 0;
                    }
                }
            }
        }
        fstind
    }

    /// The local environment of face `fstind` (`GetLocals`): faces of its
    /// cluster near its first point (within `xh`), points renumbered
    /// locally; faces with centroids within `relh` first, `facesplit` of
    /// them. Connected pairs among the local points go to `getconnectedpairs`
    /// (sorted local numbers). Returns the face's quality class.
    #[allow(clippy::too_many_arguments)]
    pub fn get_locals(
        &mut self,
        fstind: i32,
        locpoints: &mut Vec<Point3>,
        locfaces: &mut Vec<LocalFace>,
        pindex: &mut Vec<Front3PointIndex>,
        findex: &mut Vec<i32>,
        getconnectedpairs: &mut ClosedHashTable<[i32; 2], i32>,
        xh: f32,
        relh: f32,
        facesplit: &mut usize,
    ) -> i32 {
        if self.hashon && self.faces.len() < 500 {
            self.hashon = false;
        }
        if self.hashon && !self.hashcreated {
            self.hashtable.create(&self.points, &self.faces);
            self.hashcreated = true;
        }

        let mut locfaces2: Vec<FrontElement2d> = Vec::new();
        let mut locfaces3: Vec<usize> = Vec::new();
        let mut findex2: Vec<i32> = Vec::new();

        let fsti = (fstind - 1) as usize;
        let cluster = self.faces[fsti].cluster;
        let pstind = self.faces[fsti].f[0];
        let p0 = self.points[fp(pstind)].p;

        locfaces2.push(self.faces[fsti].f);
        findex2.push(fstind);

        let xhd = f64::from(xh);
        if self.hashon {
            self.hashtable.get_locals(&self.points, &mut self.faces, &mut locfaces2, &mut findex2, fstind, &p0, xhd);
        } else {
            let v = Vec3::splat(xhd);
            let b1 = Box3d::from_points(&(p0 - v), &(p0 + v));
            for (i, face) in self.faces.iter().enumerate() {
                let i1 = i as i32 + 1;
                if face.cluster == cluster && face.valid() && i1 != fstind {
                    let f = &face.f;
                    let mut b2 = Box3d::from_point(&self.points[fp(f[0])].p);
                    b2.add_point(&self.points[fp(f[1])].p);
                    b2.add_point(&self.points[fp(f[2])].p);
                    if b1.intersects(&b2) {
                        locfaces2.push(*f);
                        findex2.push(i1);
                    }
                }
            }
        }

        let mut frontfaces: Vec<FrontElement2d> = Vec::new();
        let relh2 = f64::from(relh * relh);
        for (i, face) in locfaces2.iter().enumerate() {
            let p1 = self.points[fp(face[0])].p;
            let p2 = self.points[fp(face[1])].p;
            let p3 = self.points[fp(face[2])].p;
            let midp = center3(&p1, &p2, &p3);
            if dist2(&midp, &p0) <= relh2 || i == 0 {
                frontfaces.push(*face);
                findex.push(findex2[i]);
            } else {
                locfaces3.push(i);
            }
        }
        *facesplit = frontfaces.len();
        for &i in &locfaces3 {
            frontfaces.push(locfaces2[i]);
            findex.push(findex2[i]);
        }

        self.invpindex.resize(self.points.len(), LocalPointIndex::INVALID);
        for f in &frontfaces {
            for &pi in f.pnums() {
                self.invpindex[fp(pi)] = LocalPointIndex::INVALID;
            }
        }
        for f in &frontfaces {
            let mut locface = LocalFace::new(f.np());
            for (j, &pi) in f.pnums().iter().enumerate() {
                if !self.invpindex[fp(pi)].is_valid() {
                    pindex.push(pi);
                    locpoints.push(self.points[fp(pi)].p);
                    self.invpindex[fp(pi)] = LocalPointIndex::from_usize(pindex.len() - 1);
                }
                locface[j] = self.invpindex[fp(pi)];
            }
            locfaces.push(locface);
        }

        if let Some(table) = &self.connectedpairs {
            for (i, &pind) in pindex.iter().enumerate() {
                if let Some(row) = table.get(fp(pind)) {
                    for &oi in row {
                        let other = self.invpindex[fp(oi)];
                        if let Some(o) = other.idx().filter(|&o| o < pindex.len()) {
                            if pindex[o] == oi {
                                let (a, b) = (i as i32, other.nr0());
                                getconnectedpairs.set(if a < b { [a, b] } else { [b, a] }, 1);
                            }
                        }
                    }
                }
            }
        }

        self.faces[fsti].qualclass
    }

    /// The faces connected to face `fi` through shared edges, with all valid
    /// points renumbered locally (`GetGroup`).
    pub fn get_group(
        &mut self,
        fi: i32,
        grouppoints: &mut Vec<Point3>,
        groupelements: &mut Vec<LocalFace>,
        pindex: &mut Vec<Front3PointIndex>,
        findex: &mut Vec<i32>,
    ) {
        self.pingroup.clear();
        self.pingroup.resize(self.points.len(), false);
        for j in 0..3 {
            self.pingroup[fp(self.faces[(fi - 1) as usize].f[j])] = true;
        }
        loop {
            let mut changed = false;
            for f in &self.faces {
                if f.valid() {
                    let fused = (0..3).filter(|&j| self.pingroup[fp(f.f[j])]).count();
                    if fused >= 2 {
                        for j in 0..3 {
                            if !self.pingroup[fp(f.f[j])] {
                                self.pingroup[fp(f.f[j])] = true;
                                changed = true;
                            }
                        }
                    }
                }
            }
            if !changed {
                break;
            }
        }

        self.invpindex.resize(self.points.len(), LocalPointIndex::INVALID);
        for (i, p) in self.points.iter().enumerate() {
            if p.valid() {
                grouppoints.push(p.p);
                pindex.push(Front3PointIndex::from_usize(i));
                self.invpindex[i] = LocalPointIndex::from_usize(pindex.len() - 1);
            }
        }
        for (i, f) in self.faces.iter().enumerate() {
            if f.valid() {
                let fused = (0..3).filter(|&j| self.pingroup[fp(f.f[j])]).count();
                if fused >= 2 {
                    let mut ge = LocalFace::new(f.f.np());
                    for j in 0..f.f.np() {
                        ge[j] = self.invpindex[fp(f.f[j])];
                    }
                    groupelements.push(ge);
                    findex.push(i as i32 + 1);
                }
            }
        }
    }

    /// Ray-parity test: does a ray from `p` hit the triangle `p1 + u v1 + v
    /// v2` in direction `dir`? `ainv` keeps the previous inverse for singular
    /// systems, like upstream.
    fn ray_hits(
        p: &Point3,
        p1: &Point3,
        v1: &Vec3,
        v2: &Vec3,
        dir: &Vec3,
        a: &mut DenseMatrix,
        ainv: &mut DenseMatrix,
    ) -> bool {
        for i in 0..3 {
            *a.at_mut(i, 0) = v1[i];
            *a.at_mut(i, 1) = v2[i];
            *a.at_mut(i, 2) = -dir[i];
        }
        let b = [p[0] - p1[0], p[1] - p1[1], p[2] - p1[2]];
        calc_inverse(a, ainv);
        let mut u = [0.0; 3];
        ainv.mult(&b, &mut u);
        u[0] >= 0.0 && u[1] >= 0.0 && u[0] + u[1] <= 1.0 && u[2] > 0.0
    }

    /// Is a front point (other than the group's own) inside the closed group
    /// of faces? (`PointInsideGroup`)
    pub fn point_inside_group(&self, grouppindex: &[Front3PointIndex], groupfaces: &[LocalFace]) -> bool {
        let dir = Vec3::new(0.123871, 0.15432, -0.43989);
        let gp = |li: LocalPointIndex| grouppindex[li.idx().expect("invalid local point")];
        for (pi, point) in self.points.iter().enumerate() {
            let pi = Front3PointIndex::from_usize(pi);
            let p = point.p;
            if groupfaces.iter().any(|f| (0..3).any(|i| gp(f[i]) == pi)) {
                continue;
            }
            let mut a = DenseMatrix::square(3);
            let mut ainv = DenseMatrix::square(3);
            let mut count = 0;
            for f in groupfaces {
                let p1 = self.points[fp(gp(f[0]))].p;
                let v1 = self.points[fp(gp(f[1]))].p - p1;
                let v2 = self.points[fp(gp(f[2]))].p - p1;
                if Self::ray_hits(&p, &p1, &v1, &v2, &dir, &mut a, &mut ainv) {
                    count += 1;
                }
            }
            if count % 2 == 1 {
                return true;
            }
        }
        false
    }

    /// Is `p` inside the front? (ray parity, `Inside`)
    pub fn inside(&self, p: &Point3) -> bool {
        let n = Vec3::new(0.123871, 0.15432, -0.43989);
        let mut a = DenseMatrix::square(3);
        let mut ainv = DenseMatrix::square(3);
        let mut cnt = 0;
        for face in &self.faces {
            if face.valid() {
                let p1 = self.points[fp(face.f[0])].p;
                let v1 = self.points[fp(face.f[1])].p - p1;
                let v2 = self.points[fp(face.f[2])].p - p1;
                if Self::ray_hits(p, &p1, &v1, &v2, &n, &mut a, &mut ainv) {
                    cnt += 1;
                }
            }
        }
        cnt % 2 != 0
    }

    /// Are `lp1` and `lp2` on the same side of the front? Counts the faces
    /// the segment crosses, among `testfaces` or the faces from the tree
    /// (`SameSide`).
    pub fn same_side(&self, lp1: &Point3, lp2: &Point3, testfaces: Option<&[i32]>) -> bool {
        let mut pmin = *lp1;
        let mut pmax = *lp1;
        pmin.set_to_min(lp2);
        pmax.set_to_max(lp2);
        let aprif: Vec<i32> = match testfaces {
            Some(t) => t.to_vec(),
            None => self.intersecting_faces(&pmin, &pmax),
        };
        let mut cnt = 0;
        for &i in &aprif {
            let face = &self.faces[(i - 1) as usize];
            if face.valid() {
                let tri = [&self.points[fp(face.f[0])].p, &self.points[fp(face.f[1])].p, &self.points[fp(face.f[2])].p];
                if intersect_triangle_line(tri, [lp1, lp2]) {
                    cnt += 1;
                }
            }
        }
        (cnt + 1) % 2 != 0
    }
}
