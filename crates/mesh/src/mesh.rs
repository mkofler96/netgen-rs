//! The mesh container (`Mesh` in `meshclass.hpp` / `meshclass.cpp`): points,
//! elements of all dimensions, regions and identifications.
//!
//! Ported so far: storage, adding elements, region names, identifications,
//! point classification (`CalcSurfacesOfNode`), the per-face element lists
//! and the edge descriptor bookkeeping that `.vol` files need. Everything
//! that builds on topology, search trees, local mesh size or curved elements
//! comes with those modules.

use netgen_gprim::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};

use netgen_gprim::Point3;

use crate::element::{Element, Element0d, Element2d, MeshPoint, PointType, Segment};
use crate::identifications::Identifications;
use crate::index::{
    range, EdgeRegionIndex, ElementIndex, FaceRegionIndex, PointIndex, SegmentIndex, SurfaceElementIndex,
};
use crate::localh::LocalH;
use crate::region::{EdgeRegion, FaceRegion, VertexRegion, VolumeRegion, DEFAULT_NAME};

/// The geometry a mesh was made from (`Mesh::GEOM_TYPE`).
///
/// A newtype rather than an enum because files may carry any number.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Default)]
pub struct GeomType(pub i32);

impl GeomType {
    /// No geometry (`NO_GEOM`).
    pub const NO_GEOM: Self = Self(0);
    /// 2D spline geometry (`GEOM_2D`).
    pub const GEOM_2D: Self = Self(1);
    /// CSG geometry (`GEOM_CSG`).
    pub const CSG: Self = Self(10);
    /// STL geometry (`GEOM_STL`).
    pub const STL: Self = Self(11);
    /// OpenCascade geometry (`GEOM_OCC`).
    pub const OCC: Self = Self(12);
    /// ACIS geometry (`GEOM_ACIS`).
    pub const ACIS: Self = Self(13);
}

/// Edge and face numbering of the topology as stored in a `.vol` file
/// (`topology_edges` / `topology_faces`), 0-based points; `INVALID` in the
/// last slot of a triangle.
///
/// See [`crate::topology`] for how upstream maintains it.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct TopologyNumbering {
    /// Vertices of each edge.
    pub edges: Vec<[PointIndex; 2]>,
    /// Vertices of each face.
    pub faces: Vec<[PointIndex; 4]>,
}

/// A mesh (`Mesh`).
#[derive(Clone, Debug)]
pub struct Mesh {
    dimension: i32,
    /// The geometry the mesh was made from.
    pub geomtype: GeomType,
    pub(crate) points: Vec<MeshPoint>,
    /// Per point, the two points it was made between by refinement or
    /// second order (`mlbetweennodes`), invalid for others; sized by
    /// [`Mesh::set_np`] only, like upstream. The topology numbering keeps
    /// these parent pairs as edges.
    pub mlbetweennodes: Vec<[PointIndex; 2]>,
    /// The curved element coefficients (`GetCurvedElements`).
    pub curved: crate::curved::CurvedElements,
    pub(crate) segments: Vec<Segment>,
    pub(crate) surfelements: Vec<Element2d>,
    pub(crate) volelements: Vec<Element>,
    /// Point elements, e.g. geometry vertices.
    pub pointelements: Vec<Element0d>,
    /// Boundary segments of the surface mesh not yet covered by surface
    /// elements, from [`Mesh::find_open_segments`] (`opensegments`).
    pub opensegments: Vec<Segment>,
    /// The face of each open segment (`opensegment_faces`).
    pub opensegment_faces: Vec<i32>,
    volume_regions: Vec<VolumeRegion>,
    face_regions: Vec<FaceRegion>,
    edge_regions: Vec<EdgeRegion>,
    vertex_regions: Vec<VertexRegion>,
    pub(crate) ident: Identifications,
    pub(crate) lockedpoints: Vec<PointIndex>,
    segmentht: HashMap<[PointIndex; 2], SegmentIndex>,
    surfelementht: HashMap<[PointIndex; 3], SurfaceElementIndex>,
    /// sorted points of the triangles that occur twice
    pub(crate) illegal_trigs: Option<HashSet<[PointIndex; 3]>>,
    pub(crate) topology_numbering: TopologyNumbering,
    /// Which topology tables updates build (`MeshTopology`'s flags).
    pub(crate) topology_options: crate::meshtopology::TopologyOptions,
    /// mesh size trees; `lochfunc[layer - 1]` indexes into it, and layers
    /// may share a tree like upstream's `shared_ptr`s
    pub(crate) lochtrees: Vec<LocalH>,
    pub(crate) lochfunc: Vec<Option<usize>>,
    pub(crate) hglob: f64,
    pub(crate) hmin: f64,
    pub(crate) maxhdomain: Vec<f64>,
    pub(crate) openelements: Vec<Element2d>,
    pub(crate) boundaryedges: Option<HashMap<[PointIndex; 2], i32>>,
    /// Per-element data of hp- and p-refinement, empty until something is
    /// set (`hp_volinfo`, `hp_surfinfo`, `hp_seginfo`).
    pub(crate) hp_volinfo: Vec<crate::hpinfo::HpElementInfo>,
    pub(crate) hp_surfinfo: Vec<crate::hpinfo::HpElementInfo>,
    pub(crate) hp_seginfo: Vec<crate::hpinfo::HpElementInfo>,
    /// The number of vertices on each refinement level (`level_nv`).
    pub level_nv: Vec<usize>,
    /// The parent of each volume element made by bisection
    /// (`mlparentelement`).
    pub mlparentelement: Vec<crate::index::ElementIndex>,
    /// The parent of each surface element made by bisection
    /// (`mlparentsurfaceelement`).
    pub mlparentsurfaceelement: Vec<SurfaceElementIndex>,
}

impl Default for Mesh {
    fn default() -> Self {
        Self::new()
    }
}

fn sorted<const N: usize>(mut a: [PointIndex; N]) -> [PointIndex; N] {
    a.sort();
    a
}

fn at<T>(v: &[T], i: Option<usize>) -> Option<&T> {
    i.and_then(|i| v.get(i))
}

fn at_mut<T>(v: &mut [T], i: Option<usize>) -> Option<&mut T> {
    i.and_then(|i| v.get_mut(i))
}

impl Mesh {
    /// An empty 3D mesh without geometry.
    pub fn new() -> Self {
        Self {
            dimension: 3,
            geomtype: GeomType::NO_GEOM,
            points: Vec::new(),
            mlbetweennodes: Vec::new(),
            curved: crate::curved::CurvedElements::new(),
            segments: Vec::new(),
            surfelements: Vec::new(),
            volelements: Vec::new(),
            pointelements: Vec::new(),
            opensegments: Vec::new(),
            opensegment_faces: Vec::new(),
            volume_regions: Vec::new(),
            face_regions: Vec::new(),
            edge_regions: Vec::new(),
            vertex_regions: Vec::new(),
            ident: Identifications::new(),
            lockedpoints: Vec::new(),
            segmentht: HashMap::default(),
            surfelementht: HashMap::default(),
            illegal_trigs: None,
            topology_numbering: TopologyNumbering::default(),
            topology_options: crate::meshtopology::TopologyOptions::default(),
            lochtrees: Vec::new(),
            lochfunc: vec![None],
            hglob: 1e10,
            hmin: 0.0,
            maxhdomain: Vec::new(),
            openelements: Vec::new(),
            boundaryedges: None,
            hp_volinfo: Vec::new(),
            hp_surfinfo: Vec::new(),
            hp_seginfo: Vec::new(),
            level_nv: Vec::new(),
            mlparentelement: Vec::new(),
            mlparentsurfaceelement: Vec::new(),
        }
    }

    /// Removes points, elements, face and edge descriptors and
    /// identifications; keeps mesh sizes, domains and point elements
    /// (`DeleteMesh`).
    pub fn delete_mesh(&mut self) {
        self.points.clear();
        self.segments.clear();
        self.surfelements.clear();
        self.volelements.clear();
        self.hp_seginfo.clear();
        self.hp_surfinfo.clear();
        self.hp_volinfo.clear();
        self.lockedpoints.clear();
        self.boundaryedges = None;
        self.segmentht.clear();
        self.surfelementht.clear();
        self.openelements.clear();
        self.face_regions.clear();
        self.edge_regions.clear();
        self.ident = Identifications::new();
        self.topology_numbering = TopologyNumbering::default();
        self.curved = crate::curved::CurvedElements::new();
    }

    /// Spatial dimension: 3 for volume meshes, 2 for planar meshes
    /// (`GetDimension`).
    pub fn dimension(&self) -> i32 {
        self.dimension
    }

    /// Sets the dimension (`SetDimension`). Domain names of 2D and 1D meshes
    /// live in the face and edge descriptors, so leaving 3D drops the volume
    /// regions.
    pub fn set_dimension(&mut self, dim: i32) {
        if dim != 3 {
            self.volume_regions.clear();
        }
        self.dimension = dim;
    }

    pub(crate) fn set_dimension_raw(&mut self, dim: i32) {
        self.dimension = dim;
    }

    // ---- points ----

    /// The points (`Points`).
    pub fn points(&self) -> &[MeshPoint] {
        &self.points
    }

    /// The points, mutable.
    pub fn points_mut(&mut self) -> &mut [MeshPoint] {
        &mut self.points
    }

    /// Point `pi`, `None` if out of range.
    pub fn point(&self, pi: PointIndex) -> Option<&MeshPoint> {
        at(&self.points, pi.idx())
    }

    /// Point `pi`, mutable.
    pub fn point_mut(&mut self, pi: PointIndex) -> Option<&mut MeshPoint> {
        at_mut(&mut self.points, pi.idx())
    }

    /// Adds an inner point in layer 1 (`AddPoint(p)`).
    pub fn add_point(&mut self, p: Point3) -> PointIndex {
        self.add_point_with(p, 1, PointType::Inner)
    }

    /// Adds a point (`AddPoint(p, layer, type)`).
    pub fn add_point_with(&mut self, p: Point3, layer: i32, typ: PointType) -> PointIndex {
        let pi = PointIndex::from_usize(self.points.len());
        self.points.push(MeshPoint::new(p, layer, typ));
        pi
    }

    /// The number of vertices: one past the largest vertex (not edge
    /// midpoint) of any element (`ComputeNVertices` / `GetNV`).
    pub fn compute_nvertices(&self) -> usize {
        let mut nv: i64 = -1;
        let mut upd = |vs: &[PointIndex]| {
            for v in vs {
                nv = nv.max(i64::from(v.nr0()));
            }
        };
        for el in &self.volelements {
            upd(el.vertices());
        }
        for el in &self.surfelements {
            upd(el.vertices());
        }
        for seg in &self.segments {
            upd(seg.vertices());
        }
        (nv + 1) as usize
    }

    /// Resizes the point array to `np` (`SetNP`); new points are inner
    /// points in layer 1 at the origin, to be set.
    pub fn set_np(&mut self, np: usize) {
        self.points.resize(np, MeshPoint::new(Point3::default(), 1, PointType::Inner));
        self.mlbetweennodes.resize(np, [PointIndex::INVALID; 2]);
    }

    // ---- segments ----

    /// The segments (`LineSegments`).
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// The segment array, for raw replacement (`LineSegments() = ...`):
    /// no point types or hash tables are updated.
    pub fn segments_mut(&mut self) -> &mut Vec<Segment> {
        &mut self.segments
    }

    /// The surface element array, for direct manipulation like upstream's
    /// `SurfaceElements()`: no per-face lists or hp information are
    /// updated.
    pub fn surface_elements_raw_mut(&mut self) -> &mut Vec<Element2d> {
        &mut self.surfelements
    }

    /// The volume element array, for direct manipulation like upstream's
    /// `VolumeElements()`: no hp information is updated.
    pub fn volume_elements_raw_mut(&mut self) -> &mut Vec<Element> {
        &mut self.volelements
    }

    /// Segment `si`, `None` if out of range.
    pub fn segment(&self, si: SegmentIndex) -> Option<&Segment> {
        at(&self.segments, si.idx())
    }

    /// Segment `si`, mutable.
    pub fn segment_mut(&mut self, si: SegmentIndex) -> Option<&mut Segment> {
        at_mut(&mut self.segments, si.idx())
    }

    /// Adds a segment (`AddSegment`). If both end points exist, they become
    /// at most edge points.
    pub fn add_segment(&mut self, s: Segment) -> SegmentIndex {
        let maxn = s[0].nr1().max(s[1].nr1());
        if maxn <= self.points.len() as i32 {
            for pi in [s[0], s[1]] {
                if let Some(p) = self.point_mut(pi) {
                    if p.typ() > PointType::Edge {
                        p.set_typ(PointType::Edge);
                    }
                }
            }
        }
        let si = SegmentIndex::from_usize(self.segments.len());
        self.segments.push(s);
        si
    }

    // ---- surface elements ----

    /// The surface elements (`SurfaceElements`).
    pub fn surface_elements(&self) -> &[Element2d] {
        &self.surfelements
    }

    /// Surface element `sei`, `None` if out of range.
    pub fn surface_element(&self, sei: SurfaceElementIndex) -> Option<&Element2d> {
        at(&self.surfelements, sei.idx())
    }

    /// Surface element `sei`, mutable. Changing its face descriptor breaks
    /// the per-face lists until
    /// [`rebuild_surface_element_lists`](Self::rebuild_surface_element_lists).
    pub fn surface_element_mut(&mut self, sei: SurfaceElementIndex) -> Option<&mut Element2d> {
        at_mut(&mut self.surfelements, sei.idx())
    }

    /// Adds a surface element and links it into its face descriptor's list
    /// (`AddSurfaceElement`). If all its points exist, they become at most
    /// surface points.
    ///
    /// # Panics
    ///
    /// If the element's face descriptor does not exist (undefined behaviour
    /// upstream).
    pub fn add_surface_element(&mut self, mut el: Element2d) -> SurfaceElementIndex {
        let maxn = el.pnums().iter().copied().max().unwrap_or(PointIndex::INVALID);
        if maxn.nr0() < self.points.len() as i32 {
            for &pi in el.pnums() {
                if let Some(p) = at_mut(&mut self.points, pi.idx()) {
                    if p.typ() > PointType::Surface {
                        p.set_typ(PointType::Surface);
                    }
                }
            }
        }
        let si = SurfaceElementIndex::from_usize(self.surfelements.len());
        let fd = at_mut(&mut self.face_regions, el.index().idx()).unwrap_or_else(|| {
            panic!("add_surface_element: no face descriptor {:?}", el.index());
        });
        el.set_next_element(fd.firstelement);
        fd.firstelement = si;
        self.surfelements.push(el);
        si
    }

    /// Replaces surface element `sei` (`SetSurfaceElement`). The per-face
    /// lists are not updated; call
    /// [`rebuild_surface_element_lists`](Self::rebuild_surface_element_lists)
    /// afterwards, like upstream.
    ///
    /// # Panics
    ///
    /// If `sei` is out of range.
    pub fn set_surface_element(&mut self, sei: SurfaceElementIndex, el: Element2d) {
        let maxn = el.pnums().iter().copied().max().unwrap_or(PointIndex::INVALID).nr1();
        if maxn <= self.points.len() as i32 {
            for &pi in el.pnums() {
                if let Some(p) = at_mut(&mut self.points, pi.idx()) {
                    if p.typ() > PointType::Surface {
                        p.set_typ(PointType::Surface);
                    }
                }
            }
        }
        // like upstream, the element (including its list link) is copied as is
        self.surfelements[sei.idx().expect("invalid index")] = el;
    }

    /// Relinks the per-face lists of surface elements
    /// (`RebuildSurfaceElementLists`).
    pub fn rebuild_surface_element_lists(&mut self) {
        for fd in &mut self.face_regions {
            fd.firstelement = SurfaceElementIndex::INVALID;
        }
        for i in (0..self.surfelements.len()).rev() {
            let sei = SurfaceElementIndex::from_usize(i);
            let fdi = self.surfelements[i].index().idx().expect("surface element without face descriptor");
            let fd = &mut self.face_regions[fdi];
            self.surfelements[i].set_next_element(fd.firstelement);
            fd.firstelement = sei;
        }
    }

    /// The live surface elements of face descriptor `fi`, in list order;
    /// all elements for the invalid index (`GetSurfaceElementsOfFace`).
    pub fn surface_elements_of_face(&self, fi: FaceRegionIndex) -> Vec<SurfaceElementIndex> {
        if !fi.is_valid() {
            return range(self.surfelements.len()).collect();
        }
        let mut res = Vec::new();
        let mut si = self.face_regions[fi.idx().expect("invalid face descriptor")].firstelement;
        while si.is_valid() {
            let el = &self.surfelements[si.idx().expect("corrupt surface element list")];
            if el.index() == fi && el[0].is_valid() && !el.is_deleted() {
                res.push(si);
            }
            si = el.next_element();
        }
        res
    }

    /// Gives every connected part of a face but the first its own face
    /// descriptor, with copies of the edge descriptors of its boundary
    /// segments (`SplitSeparatedFaces`).
    pub fn split_separated_faces(&mut self) {
        let np = self.points.len();
        let mut usedp = vec![false; np];
        let test = |u: &[bool], pi: PointIndex| pi.idx().is_some_and(|i| i < u.len() && u[i]);
        let mut fdi = 1;
        while fdi <= self.face_regions.len() {
            let fi = FaceRegionIndex::from_nr1(fdi as i32);
            let els_of_face = self.surface_elements_of_face(fi);
            if els_of_face.is_empty() {
                fdi += 1;
                continue;
            }
            usedp.iter_mut().for_each(|u| *u = false);
            let first = &self.surfelements[els_of_face[0].idx().expect("element")];
            for j in 0..first.np() {
                usedp[first[j].idx().expect("point")] = true;
            }
            loop {
                let mut changed = false;
                for sei in &els_of_face {
                    let el = &self.surfelements[sei.idx().expect("element")];
                    let mut has = false;
                    let mut hasno = false;
                    for j in 0..el.np() {
                        if test(&usedp, el[j]) {
                            has = true;
                        } else {
                            hasno = true;
                        }
                    }
                    if has && hasno {
                        changed = true;
                    }
                    if has {
                        for j in 0..el.np() {
                            usedp[el[j].idx().expect("point")] = true;
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
            let mut nface = 0;
            for sei in &els_of_face {
                let i = sei.idx().expect("element");
                let el = &self.surfelements[i];
                let hasno = (0..el.np()).any(|j| !test(&usedp, el[j]));
                if hasno {
                    if nface == 0 {
                        let nfd = self.face_regions[fdi - 1].clone();
                        nface = self.add_face_descriptor(nfd).nr1();
                    }
                    self.surfelements[i].set_index(FaceRegionIndex::from_nr1(nface));
                }
            }
            if nface != 0 {
                self.face_regions[(nface - 1) as usize].firstelement = SurfaceElementIndex::INVALID;
                self.face_regions[fdi - 1].firstelement = SurfaceElementIndex::INVALID;
                for sei in &els_of_face {
                    let i = sei.idx().expect("element");
                    let ind = self.surfelements[i].index().idx().expect("face descriptor");
                    let first = self.face_regions[ind].firstelement;
                    self.surfelements[i].set_next_element(first);
                    self.face_regions[ind].firstelement = *sei;
                }
                let mut split_ed_cache: HashMap<(i32, i32), i32> = HashMap::default();
                for si in 0..self.segments.len() {
                    let seg = self.segments[si];
                    if test(&usedp, seg[0]) && test(&usedp, seg[1]) {
                        continue;
                    }
                    let seg_fdi = match self.edge_descriptor(seg.index()) {
                        Some(ed) if ed.index().is_valid() => ed.index().nr1(),
                        _ => -1,
                    };
                    if seg_fdi != fdi as i32 || !self.has_edge_descriptor(&seg) {
                        continue;
                    }
                    let key = (seg.index().nr1(), nface);
                    if let Some(&e) = split_ed_cache.get(&key) {
                        self.segments[si].set_index(EdgeRegionIndex::from_nr1(e));
                    } else {
                        let mut new_ed = self.edge_descriptor(seg.index()).expect("edge descriptor").clone();
                        new_ed.set_index(FaceRegionIndex::from_nr1(nface));
                        let new_edsi = self.add_edge_descriptor(new_ed);
                        split_ed_cache.insert(key, new_edsi.nr1());
                        self.segments[si].set_index(new_edsi);
                    }
                }
            }
            fdi += 1;
        }
    }

    /// Removes all surface elements (`ClearSurfaceElements`).
    pub fn clear_surface_elements(&mut self) {
        self.surfelements.clear();
        self.hp_surfinfo.clear();
        for fd in &mut self.face_regions {
            fd.firstelement = SurfaceElementIndex::INVALID;
        }
    }

    /// Appends a surface element to the element array without any
    /// bookkeeping: no point types, no face descriptor list
    /// (`SurfaceElements().Append`, as `DivideMesh` does).
    pub fn push_surface_element_raw(&mut self, el: Element2d) {
        self.surfelements.push(el);
    }

    // ---- volume elements ----

    /// Appends a volume element unchanged, flags included
    /// (`VolumeElements().Append`, as `DivideMesh` does).
    pub fn push_volume_element_raw(&mut self, el: Element) {
        self.volelements.push(el);
    }

    /// Removes all volume elements (`VolumeElements().DeleteAll()`).
    pub fn clear_volume_elements(&mut self) {
        self.volelements.clear();
        self.hp_volinfo.clear();
    }

    /// The volume elements (`VolumeElements`).
    pub fn volume_elements(&self) -> &[Element] {
        &self.volelements
    }

    /// Volume element `ei`, `None` if out of range.
    pub fn volume_element(&self, ei: ElementIndex) -> Option<&Element> {
        at(&self.volelements, ei.idx())
    }

    /// Volume element `ei`, mutable.
    pub fn volume_element_mut(&mut self, ei: ElementIndex) -> Option<&mut Element> {
        at_mut(&mut self.volelements, ei.idx())
    }

    /// Adds a volume element (`AddVolumeElement`), clearing its legality
    /// cache and its fixed and deleted flags.
    pub fn add_volume_element(&mut self, mut el: Element) -> ElementIndex {
        let ei = ElementIndex::from_usize(self.volelements.len());
        el.touch();
        el.flags.fixed = false;
        el.flags.deleted = false;
        self.volelements.push(el);
        ei
    }

    /// Replaces volume element `ei` (`SetVolumeElement`), clearing its
    /// legality cache and its fixed and deleted flags.
    ///
    /// # Panics
    ///
    /// If `ei` is out of range.
    pub fn set_volume_element(&mut self, ei: ElementIndex, mut el: Element) {
        el.touch();
        el.flags.fixed = false;
        el.flags.deleted = false;
        self.volelements[ei.idx().expect("invalid index")] = el;
    }

    // ---- locked points ----

    /// Locks a point: it becomes a fixed point in
    /// [`calc_surfaces_of_node`](Self::calc_surfaces_of_node)
    /// (`AddLockedPoint`).
    pub fn add_locked_point(&mut self, pi: PointIndex) {
        self.lockedpoints.push(pi);
    }

    /// Unlocks all points (`ClearLockedPoints`).
    pub fn clear_locked_points(&mut self) {
        self.lockedpoints.clear();
    }

    /// The locked points.
    pub fn locked_points(&self) -> &[PointIndex] {
        &self.lockedpoints
    }

    // ---- regions ----

    /// Domains (`Regions<3>`).
    pub fn volume_regions(&self) -> &[VolumeRegion] {
        &self.volume_regions
    }

    /// Domains, as a `Vec` to add or remove regions.
    pub fn volume_regions_mut(&mut self) -> &mut Vec<VolumeRegion> {
        &mut self.volume_regions
    }

    /// Face descriptors (`Regions<2>` / `FaceDescriptors`).
    pub fn face_descriptors(&self) -> &[FaceRegion] {
        &self.face_regions
    }

    /// Face descriptor `i` (`GetFaceDescriptor`), `None` if out of range.
    pub fn face_descriptor(&self, i: FaceRegionIndex) -> Option<&FaceRegion> {
        at(&self.face_regions, i.idx())
    }

    /// Face descriptor `i`, mutable.
    pub fn face_descriptor_mut(&mut self, i: FaceRegionIndex) -> Option<&mut FaceRegion> {
        at_mut(&mut self.face_regions, i.idx())
    }

    /// Adds a face descriptor (`AddFaceDescriptor`). Its element list starts
    /// empty.
    pub fn add_face_descriptor(&mut self, mut fd: FaceRegion) -> FaceRegionIndex {
        fd.firstelement = SurfaceElementIndex::INVALID;
        let i = FaceRegionIndex::from_usize(self.face_regions.len());
        self.face_regions.push(fd);
        i
    }

    /// Removes all face descriptors (`ClearFaceDescriptors` /
    /// `FreeFaceDescriptors`). The surface elements keep their indices.
    pub fn clear_face_descriptors(&mut self) {
        self.face_regions.clear();
    }

    /// Number of face descriptors (`GetNFD`).
    pub fn nfd(&self) -> usize {
        self.face_regions.len()
    }

    /// Does the element's face descriptor exist? (`HasFaceDescriptor`)
    pub fn has_face_descriptor(&self, el: &Element2d) -> bool {
        self.face_descriptor(el.index()).is_some()
    }

    /// Edge descriptors (`Regions<1>` / `EdgeDescriptors`).
    pub fn edge_descriptors(&self) -> &[EdgeRegion] {
        &self.edge_regions
    }

    /// Edge descriptors, as a `Vec` to add or remove descriptors.
    pub fn edge_descriptors_mut(&mut self) -> &mut Vec<EdgeRegion> {
        &mut self.edge_regions
    }

    /// Edge descriptor `i` (`GetEdgeDescriptor`), `None` if out of range.
    pub fn edge_descriptor(&self, i: EdgeRegionIndex) -> Option<&EdgeRegion> {
        at(&self.edge_regions, i.idx())
    }

    /// Edge descriptor `i`, mutable.
    pub fn edge_descriptor_mut(&mut self, i: EdgeRegionIndex) -> Option<&mut EdgeRegion> {
        at_mut(&mut self.edge_regions, i.idx())
    }

    /// Adds an edge descriptor (`AddEdgeDescriptor`).
    pub fn add_edge_descriptor(&mut self, ed: EdgeRegion) -> EdgeRegionIndex {
        let i = EdgeRegionIndex::from_usize(self.edge_regions.len());
        self.edge_regions.push(ed);
        i
    }

    /// Does the segment's edge descriptor exist? (`HasEdgeDescriptor`)
    pub fn has_edge_descriptor(&self, seg: &Segment) -> bool {
        self.edge_descriptor(seg.index()).is_some()
    }

    /// Edge descriptor `nr` (1-based), appending default descriptors up to
    /// it (`EnsureEdgeDescriptor`).
    ///
    /// # Panics
    ///
    /// If `nr < 1`.
    pub fn ensure_edge_descriptor(&mut self, nr: i32) -> &mut EdgeRegion {
        assert!(nr >= 1, "ensure_edge_descriptor: nr must be >= 1, got {nr}");
        while (self.edge_regions.len() as i32) < nr {
            self.edge_regions.push(EdgeRegion::default());
        }
        &mut self.edge_regions[(nr - 1) as usize]
    }

    /// Vertex regions (`Regions<0>`).
    pub fn vertex_regions(&self) -> &[VertexRegion] {
        &self.vertex_regions
    }

    /// Vertex regions, as a `Vec` to add or remove regions.
    pub fn vertex_regions_mut(&mut self) -> &mut Vec<VertexRegion> {
        &mut self.vertex_regions
    }

    /// Number of regions of entity dimension `dim` (3 domains, 2 faces,
    /// 1 edges, anything else vertices) (`GetNRegions`).
    pub fn n_regions(&self, dim: i32) -> usize {
        match dim {
            3 => self.volume_regions.len(),
            2 => self.face_regions.len(),
            1 => self.edge_regions.len(),
            _ => self.vertex_regions.len(),
        }
    }

    /// Name of region `nr` (1-based) of entity dimension `dim`, `"default"`
    /// if unnamed or out of range (`GetRegionName(dim, nr)`).
    pub fn region_name(&self, dim: i32, nr: i32) -> &str {
        let i = usize::try_from(nr - 1).ok();
        let name = match dim {
            3 => at(&self.volume_regions, i).map(|r| &r.name),
            2 => at(&self.face_regions, i).map(|r| &r.name),
            1 => at(&self.edge_regions, i).map(|r| &r.name),
            _ => at(&self.vertex_regions, i).map(|r| &r.name),
        };
        name.map_or(DEFAULT_NAME, |n| n.get())
    }

    /// Largest domain number of any face descriptor (`GetNDomains`).
    pub fn n_domains(&self) -> i32 {
        let mut ndom = 0;
        for fd in &self.face_regions {
            if fd.domain_in() > ndom {
                ndom = fd.domain_in();
            }
            if fd.domain_out() > ndom {
                ndom = fd.domain_out();
            }
        }
        ndom
    }

    // ---- names ----

    /// Names domain `domnr` (1-based) (`SetMaterial`): the volume region in
    /// 3D, the face descriptor in 2D, the edge descriptor in 1D. Missing
    /// regions are created; new volume regions get the name `"default"`
    /// *set*, like upstream.
    ///
    /// # Panics
    ///
    /// If `domnr < 1`.
    pub fn set_material(&mut self, domnr: i32, mat: &str) {
        assert!(domnr >= 1, "set_material: illegal domain number {domnr}");
        let k = (domnr - 1) as usize;
        match self.dimension {
            2 => {
                while self.face_regions.len() < domnr as usize {
                    let mut fd = FaceRegion::new(0, 0, 0, 0);
                    fd.set_bcproperty(self.face_regions.len() as i32 + 1);
                    self.add_face_descriptor(fd);
                }
                self.face_regions[k].name.set(Some(mat.to_owned()));
            }
            1 => {
                while self.edge_regions.len() < domnr as usize {
                    self.edge_regions.push(EdgeRegion::default());
                }
                self.edge_regions[k].name.set(Some(mat.to_owned()));
            }
            _ => {
                while self.volume_regions.len() < domnr as usize {
                    self.volume_regions.push(VolumeRegion::named(Some(DEFAULT_NAME.to_owned())));
                }
                self.volume_regions[k].name.set(Some(mat.to_owned()));
            }
        }
    }

    /// Name of domain `domnr` (1-based), `"default"` if out of range
    /// (`GetMaterial`).
    pub fn material(&self, domnr: i32) -> &str {
        let i = usize::try_from(domnr - 1).ok();
        let name = match self.dimension {
            2 => at(&self.face_regions, i).map(|r| &r.name),
            1 => at(&self.edge_regions, i).map(|r| &r.name),
            _ => at(&self.volume_regions, i).map(|r| &r.name),
        };
        name.map_or(DEFAULT_NAME, |n| n.get())
    }

    /// Domain names in the layout of files (`DomainNames`): the stored names
    /// of the volume regions in 3D (`None` where unset); in 2D and 1D the
    /// names of all face or edge descriptors, `"default"` where unset.
    pub fn domain_names(&self) -> Vec<Option<String>> {
        match self.dimension {
            3 => self.volume_regions.iter().map(|r| r.name.opt().map(str::to_owned)).collect(),
            2 => self.face_regions.iter().map(|r| Some(r.name.get().to_owned())).collect(),
            _ => self.edge_regions.iter().map(|r| Some(r.name.get().to_owned())).collect(),
        }
    }

    /// Names boundary `bcnr` (0-based) (`SetBCName`): face descriptor `bcnr`
    /// in 3D, edge descriptor in 2D, vertex region in 1D. Missing regions are
    /// created.
    ///
    /// # Panics
    ///
    /// If `bcnr < 0`.
    pub fn set_bc_name(&mut self, bcnr: i32, name: &str) {
        assert!(bcnr >= 0, "set_bc_name: illegal bc number {bcnr}");
        let k = bcnr as usize;
        match self.dimension {
            3 => {
                while self.face_regions.len() <= k {
                    let mut fd = FaceRegion::new(0, 0, 0, 0);
                    fd.set_bcproperty(self.face_regions.len() as i32 + 1);
                    self.add_face_descriptor(fd);
                }
                self.face_regions[k].name.set(Some(name.to_owned()));
            }
            2 => {
                while self.edge_regions.len() <= k {
                    self.edge_regions.push(EdgeRegion::default());
                }
                self.edge_regions[k].name.set(Some(name.to_owned()));
            }
            _ => {
                while self.vertex_regions.len() <= k {
                    self.vertex_regions.push(VertexRegion::named(Some(DEFAULT_NAME.to_owned())));
                }
                self.vertex_regions[k].name.set(Some(name.to_owned()));
            }
        }
    }

    /// Name of boundary `bcnr` (0-based), `"default"` if out of range
    /// (`GetBCName`).
    pub fn bc_name(&self, bcnr: i32) -> &str {
        let i = usize::try_from(bcnr).ok();
        let name = match self.dimension {
            3 => at(&self.face_regions, i).map(|r| &r.name),
            2 => at(&self.edge_regions, i).map(|r| &r.name),
            _ => at(&self.vertex_regions, i).map(|r| &r.name),
        };
        name.map_or(DEFAULT_NAME, |n| n.get())
    }

    /// Boundary names keyed by bc number, the layout of files
    /// (`BCNamesByNumber`).
    ///
    /// In 3D: entry `k` is the name of the first face descriptor with bc
    /// number `k + 1` (`"default"` if none), and the list is empty unless some
    /// face descriptor has a name other than `"default"`. In 2D and 1D: the
    /// names of all edge descriptors or vertex regions.
    pub fn bc_names_by_number(&self) -> Vec<String> {
        match self.dimension {
            3 => {
                let mut nbc = 0;
                let mut named = false;
                for fd in &self.face_regions {
                    nbc = nbc.max(fd.bcproperty());
                    if fd.name.get() != DEFAULT_NAME {
                        named = true;
                    }
                }
                if !named {
                    return Vec::new();
                }
                let nbc = nbc as usize;
                let mut names = vec![DEFAULT_NAME.to_owned(); nbc];
                let mut done = vec![false; nbc];
                for fd in &self.face_regions {
                    let bc = fd.bcproperty();
                    if bc >= 1 && !done[(bc - 1) as usize] {
                        names[(bc - 1) as usize] = fd.name.get().to_owned();
                        done[(bc - 1) as usize] = true;
                    }
                }
                names
            }
            2 => self.edge_regions.iter().map(|r| r.name.get().to_owned()).collect(),
            _ => self.vertex_regions.iter().map(|r| r.name.get().to_owned()).collect(),
        }
    }

    /// Names vertex `cd2nr` (1-based) of a 2D mesh (`SetCD2Name`); an empty
    /// name means `"default"`. Missing vertex regions are created named
    /// `"default"`.
    ///
    /// # Panics
    ///
    /// If the mesh is not 2D or `cd2nr < 1`.
    pub fn set_cd2_name(&mut self, cd2nr: i32, name: &str) {
        assert!(self.dimension == 2, "set_cd2_name names vertices of 2D meshes only");
        assert!(cd2nr >= 1, "set_cd2_name: cd2nr must be >= 1, got {cd2nr}");
        while (self.vertex_regions.len() as i32) < cd2nr {
            self.vertex_regions.push(VertexRegion::named(Some(DEFAULT_NAME.to_owned())));
        }
        let name = if name.is_empty() { DEFAULT_NAME } else { name };
        self.vertex_regions[(cd2nr - 1) as usize].name.set(Some(name.to_owned()));
    }

    /// Name of vertex `cd2nr` (0-based) of a 2D mesh, `"default"` otherwise
    /// (`GetCD2Name`).
    pub fn cd2_name(&self, cd2nr: i32) -> &str {
        if self.dimension == 2 {
            if let Some(r) = at(&self.vertex_regions, usize::try_from(cd2nr).ok()) {
                return r.name.get();
            }
        }
        DEFAULT_NAME
    }

    /// `cd2names` of files: edge names in 3D, vertex names in 2D, ignored
    /// otherwise (`SetCD2NameCompat`).
    pub(crate) fn set_cd2_name_compat(&mut self, cd2nr: i32, name: &str) {
        match self.dimension {
            3 => {
                let name = if name != DEFAULT_NAME && !name.is_empty() { name } else { DEFAULT_NAME };
                self.ensure_edge_descriptor(cd2nr).name.set(Some(name.to_owned()));
            }
            2 => self.set_cd2_name(cd2nr, name),
            _ => {}
        }
    }

    /// Replaces the vertex regions by `n` unnamed ones (`SetNCD3Names`).
    pub fn set_ncd3_names(&mut self, n: usize) {
        self.vertex_regions = vec![VertexRegion::default(); n];
    }

    /// Names vertex `cd3nr` (1-based) of a 3D mesh (`SetCD3Name`); the name
    /// `"default"` clears it. Missing vertex regions are created unnamed.
    ///
    /// # Panics
    ///
    /// If `cd3nr < 1`.
    pub fn set_cd3_name(&mut self, cd3nr: i32, name: &str) {
        assert!(cd3nr >= 1, "set_cd3_name: cd3nr must be >= 1, got {cd3nr}");
        while (self.vertex_regions.len() as i32) < cd3nr {
            self.vertex_regions.push(VertexRegion::default());
        }
        let r = &mut self.vertex_regions[(cd3nr - 1) as usize];
        r.name.set((name != DEFAULT_NAME).then(|| name.to_owned()));
    }

    /// Number of vertex names of a 3D mesh, 0 otherwise (`GetNCD3Names`).
    pub fn ncd3_names(&self) -> usize {
        if self.dimension == 3 {
            self.vertex_regions.len()
        } else {
            0
        }
    }

    /// Name of vertex `cd3nr` (0-based), `"default"` if out of range
    /// (`GetCD3Name`).
    pub fn cd3_name(&self, cd3nr: i32) -> &str {
        at(&self.vertex_regions, usize::try_from(cd3nr).ok()).map_or(DEFAULT_NAME, |r| r.name.get())
    }

    // ---- identifications ----

    /// Identified points (`GetIdentifications`).
    pub fn identifications(&self) -> &Identifications {
        &self.ident
    }

    /// Identified points, mutable.
    pub fn identifications_mut(&mut self) -> &mut Identifications {
        &mut self.ident
    }

    /// Drops the identifications between two inner points, keeping the
    /// others in table order (`Identifications::DeleteInnerPointIdentifications`).
    pub fn delete_inner_point_identifications(&mut self) {
        let entries: Vec<([PointIndex; 2], i32)> = self
            .ident
            .pair_numbers()
            .filter(|(p, _)| {
                let t = |pi: PointIndex| self.points[pi.idx().expect("invalid point")].typ();
                t(p[0]) != PointType::Inner || t(p[1]) != PointType::Inner
            })
            .collect();
        self.ident.delete_data();
        for (p, nr) in entries {
            self.ident.add(p[0], p[1], nr);
        }
    }

    // ---- derived data ----

    /// Classifies the points from the elements they belong to and rebuilds
    /// the segment and surface element lookup tables (`CalcSurfacesOfNode`).
    ///
    /// In 3D every point starts as inner point; points of surface elements
    /// become surface, edge or fixed points when they lie on one, two or
    /// three or more face descriptors (all fixed if there are no face
    /// descriptors). In any dimension segment end points become at least edge
    /// points, and locked points and point elements fixed points.
    ///
    /// # Panics
    ///
    /// If an element refers to a point that does not exist.
    pub fn calc_surfaces_of_node(&mut self) {
        let np = self.points.len();
        let pidx = |pi: PointIndex| pi.idx().filter(|&i| i < np).expect("element refers to a missing point");

        self.surfelementht.clear();
        self.segmentht.clear();

        if self.dimension == 3 {
            let mut surfacesonnode: Vec<Vec<i32>> = vec![Vec::new(); np];
            for sel in &self.surfelements {
                if sel.is_deleted() {
                    continue;
                }
                let si = sel.index().nr1();
                for &pi in sel.pnums() {
                    let row = &mut surfacesonnode[pidx(pi)];
                    if !row.contains(&si) {
                        row.push(si);
                    }
                }
            }

            for (i, sel) in self.surfelements.iter().enumerate() {
                if sel.is_deleted() {
                    continue;
                }
                self.surfelementht.insert(sorted([sel[0], sel[1], sel[2]]), SurfaceElementIndex::from_usize(i));
            }

            for p in &mut self.points {
                p.set_typ(PointType::Inner);
            }
            let nfd = self.face_regions.len();
            for sel in &self.surfelements {
                if sel.is_deleted() {
                    continue;
                }
                for &pi in sel.pnums() {
                    let i = pidx(pi);
                    if nfd == 0 {
                        self.points[i].set_typ(PointType::Fixed);
                    } else {
                        match surfacesonnode[i].len() {
                            0 => {}
                            1 => self.points[i].set_typ(PointType::Surface),
                            2 => self.points[i].set_typ(PointType::Edge),
                            _ => self.points[i].set_typ(PointType::Fixed),
                        }
                    }
                }
            }
        }

        for seg in &self.segments {
            for pi in [seg[0], seg[1]] {
                let p = &mut self.points[pidx(pi)];
                if p.typ() == PointType::Inner || p.typ() == PointType::Surface {
                    p.set_typ(PointType::Edge);
                }
            }
        }
        for &pi in &self.lockedpoints {
            self.points[pidx(pi)].set_typ(PointType::Fixed);
        }
        for pel in &self.pointelements {
            self.points[pidx(pel.pnum)].set_typ(PointType::Fixed);
        }

        for (i, seg) in self.segments.iter().enumerate() {
            self.segmentht.insert(sorted([seg[0], seg[1]]), SegmentIndex::from_usize(i));
        }
    }

    /// The segment between two points (either order), from the table built
    /// by [`calc_surfaces_of_node`](Self::calc_surfaces_of_node); the last
    /// one if there are several.
    pub fn segment_between(&self, p1: PointIndex, p2: PointIndex) -> Option<SegmentIndex> {
        self.segmentht.get(&sorted([p1, p2])).copied()
    }

    /// Marks every triangle whose points another live triangle shares as
    /// illegal; returns the number of duplicates (`FindIllegalTrigs`). The
    /// marks stay until the next call.
    pub fn find_illegal_trigs(&mut self) -> usize {
        let mut seen: HashMap<[PointIndex; 3], bool> = HashMap::default();
        let mut cnt = 0;
        for sel in &self.surfelements {
            if sel.is_deleted() {
                continue;
            }
            let k = sorted([sel[0], sel[1], sel[2]]);
            if let Some(dup) = seen.get_mut(&k) {
                *dup = true;
                cnt += 1;
            } else {
                seen.insert(k, false);
            }
        }
        self.illegal_trigs = Some(seen.into_iter().filter(|&(_, d)| d).map(|(k, _)| k).collect());
        cnt
    }

    /// Is the triangle not marked by [`find_illegal_trigs`](Self::find_illegal_trigs)?
    /// (`LegalTrig`)
    pub fn legal_trig(&self, el: &Element2d) -> bool {
        match &self.illegal_trigs {
            Some(t) => !t.contains(&sorted([el[0], el[1], el[2]])),
            None => true,
        }
    }

    /// The surface element with these first three points (any order), from
    /// the table built by
    /// [`calc_surfaces_of_node`](Self::calc_surfaces_of_node); the last one
    /// if there are several.
    pub fn surface_element_with(&self, p: [PointIndex; 3]) -> Option<SurfaceElementIndex> {
        self.surfelementht.get(&sorted(p)).copied()
    }

    /// Recomputes the face descriptor of every edge descriptor
    /// (`RebuildFDIndices`): the first face descriptor on one of the edge's
    /// surfaces whose domains are the edge's domains plus one, else the first
    /// one on one of its surfaces.
    pub fn rebuild_fd_indices(&mut self) {
        for ed in &mut self.edge_regions {
            ed.set_index(FaceRegionIndex::INVALID);
            let on_surface = |fd: &FaceRegion| fd.surfnr() == ed.surfnr(0) || fd.surfnr() == ed.surfnr(1);
            let found = self
                .face_regions
                .iter()
                .position(|fd| {
                    on_surface(fd) && fd.domain_in() == ed.domain_in() + 1 && fd.domain_out() == ed.domain_out() + 1
                })
                .or_else(|| self.face_regions.iter().position(on_surface));
            if let Some(k) = found {
                ed.set_index(FaceRegionIndex::from_usize(k));
            }
        }
    }

    /// Rebuilds the edge descriptors from the segment indices
    /// (`ReconstructEdgeDescriptors`): one descriptor per index up to the
    /// largest, filled from the first segment with that index and the
    /// optional per-segment surface and edge numbers. Names set before are
    /// kept.
    pub fn reconstruct_edge_descriptors(&mut self, seg_surfnrs: Option<&[(i32, i32)]>, seg_edgenrs: Option<&[i32]>) {
        let oldnames: Vec<String> = self.edge_regions.iter().map(|ed| ed.name.get().to_owned()).collect();
        self.edge_regions.clear();

        let maxindex = self.segments.iter().map(|s| s.index().nr1()).fold(0, i32::max);
        if maxindex < 1 {
            return;
        }
        let maxindex = maxindex as usize;
        self.edge_regions.resize(maxindex, EdgeRegion::default());
        let mut used = vec![false; maxindex];

        for (segi, seg) in self.segments.iter().enumerate() {
            let idx = seg.index().nr1();
            if idx < 1 || idx as usize > maxindex {
                continue;
            }
            let k = (idx - 1) as usize;
            if used[k] {
                continue;
            }
            used[k] = true;
            let (snr1, snr2) = seg_surfnrs.and_then(|s| s.get(segi)).copied().unwrap_or((-1, -1));
            let ednr = seg_edgenrs.and_then(|s| s.get(segi)).copied().unwrap_or(-1);
            let ed = &mut self.edge_regions[k];
            ed.set_edgenr(ednr);
            ed.set_surfnr(0, snr1);
            ed.set_surfnr(1, snr2);
            ed.set_sing_edge_left(0.0);
            ed.set_sing_edge_right(0.0);
            ed.set_tlosurface(-1);
            ed.set_domain_in(snr1);
            ed.set_domain_out(snr2);
        }

        for (ed, name) in self.edge_regions.iter_mut().zip(oldnames) {
            if name != DEFAULT_NAME {
                ed.name.set(Some(name));
            }
        }
        self.rebuild_fd_indices();
    }

    /// The current topology numbering (empty until the first
    /// [`update_topology`](Self::update_topology)).
    pub fn topology_numbering(&self) -> &TopologyNumbering {
        &self.topology_numbering
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::element::ElementType;

    fn p(i: i32) -> PointIndex {
        PointIndex::from_nr1(i)
    }

    #[test]
    fn face_lists_link_newest_first() {
        let mut m = Mesh::new();
        for k in 0..4 {
            m.add_point(Point3::new(k as f64, 0.0, 0.0));
        }
        let f1 = m.add_face_descriptor(FaceRegion::new(1, 1, 0, 0));
        let f2 = m.add_face_descriptor(FaceRegion::new(2, 1, 0, 0));
        for (i, f) in [f1, f2, f1].into_iter().enumerate() {
            let mut el = Element2d::trig([p(1), p(2), p(3 + (i as i32 % 2))]);
            el.set_index(f);
            m.add_surface_element(el);
        }
        let ids: Vec<i32> = m.surface_elements_of_face(f1).iter().map(|s| s.nr0()).collect();
        assert_eq!(ids, vec![2, 0]);
        m.rebuild_surface_element_lists();
        let ids: Vec<i32> = m.surface_elements_of_face(f1).iter().map(|s| s.nr0()).collect();
        assert_eq!(ids, vec![0, 2]);
    }

    #[test]
    fn point_classification() {
        let mut m = Mesh::new();
        for k in 0..5 {
            m.add_point(Point3::new(k as f64, 0.0, 0.0));
        }
        let f1 = m.add_face_descriptor(FaceRegion::new(1, 1, 0, 0));
        let f2 = m.add_face_descriptor(FaceRegion::new(2, 1, 0, 0));
        let mut a = Element2d::trig([p(1), p(2), p(3)]);
        a.set_index(f1);
        let mut b = Element2d::trig([p(2), p(3), p(4)]);
        b.set_index(f2);
        m.add_surface_element(a);
        m.add_surface_element(b);
        m.add_volume_element(Element::tet([p(1), p(2), p(3), p(5)]));
        m.calc_surfaces_of_node();
        let t: Vec<PointType> = m.points().iter().map(|p| p.typ()).collect();
        use PointType::*;
        assert_eq!(t, vec![Surface, Edge, Edge, Surface, Inner]);
        assert_eq!(m.surface_element_with([p(4), p(2), p(3)]), Some(SurfaceElementIndex::from_nr0(1)));
        assert_eq!(m.volume_elements()[0].typ(), ElementType::Tet);
    }

    #[test]
    fn materials_fill_gaps_with_named_default() {
        let mut m = Mesh::new();
        m.set_material(3, "steel");
        assert_eq!(m.domain_names(), vec![Some("default".into()), Some("default".into()), Some("steel".into())]);
        assert_eq!(m.material(3), "steel");
        assert_eq!(m.material(4), "default");
    }
}
