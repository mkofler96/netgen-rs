//! Mesh entities: element types and their reference topology, points,
//! volume and surface elements, segments and point elements
//! (`meshtype.hpp` / `meshtype.cpp`).
//!
//! Upstream stores elements in strided arrays and hands out `ElementRef` /
//! `Element2dRef` handles into them. Here an element is a plain value with
//! room for the largest element of its dimension (20 points for volume
//! elements, 8 for surface elements), stored in a `Vec`.

use std::fmt;

use netgen_gprim::{Point3, Vec3};

use crate::index::{
    EdgeRegionIndex, FaceRegionIndex, PointIndex, SurfaceElementIndex, VertexRegionIndex, VolumeRegionIndex,
};

/// Maximal number of points of a volume element (`ELEMENT_MAXPOINTS`).
pub const ELEMENT_MAXPOINTS: usize = 20;
/// Maximal number of points of a surface element (`ELEMENT2D_MAXPOINTS`).
pub const ELEMENT2D_MAXPOINTS: usize = 8;

/// Element type (`ELEMENT_TYPE`). The discriminants are upstream's values,
/// which also appear in archives.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
#[repr(u8)]
#[allow(missing_docs)]
pub enum ElementType {
    Segment = 1,
    Segment3 = 2,
    Trig = 10,
    Quad = 11,
    Trig6 = 12,
    Quad6 = 13,
    Quad8 = 14,
    Tet = 20,
    Tet10 = 21,
    Pyramid = 22,
    Prism = 23,
    Prism12 = 24,
    Hex = 25,
    Hex20 = 26,
    Prism15 = 27,
    Pyramid13 = 28,
    Hex7 = 29,
}

/// An edge of a reference element: two 0-based local vertex numbers
/// (`ELEMENT_EDGE`).
pub type ElementEdge = [i32; 2];
/// A face of a reference element: four 0-based local vertex numbers, `-1` in
/// the last slot of a triangle (`ELEMENT_FACE`).
pub type ElementFace = [i32; 4];

const SEGM_EDGES: [ElementEdge; 1] = [[0, 1]];
const TRIG_EDGES: [ElementEdge; 3] = [[2, 0], [1, 2], [0, 1]];
const QUAD_EDGES: [ElementEdge; 4] = [[0, 1], [2, 3], [3, 0], [1, 2]];
const TET_EDGES: [ElementEdge; 6] = [[3, 0], [3, 1], [3, 2], [0, 1], [0, 2], [1, 2]];
const PRISM_EDGES: [ElementEdge; 9] = [[2, 0], [0, 1], [2, 1], [5, 3], [3, 4], [5, 4], [2, 5], [0, 3], [1, 4]];
const PYRAMID_EDGES: [ElementEdge; 8] = [[0, 1], [1, 2], [0, 3], [3, 2], [0, 4], [1, 4], [2, 4], [3, 4]];
const HEX7_EDGES: [ElementEdge; 11] =
    [[0, 1], [2, 3], [3, 0], [1, 2], [4, 5], [6, 4], [5, 6], [0, 4], [1, 5], [2, 6], [3, 6]];
const HEX_EDGES: [ElementEdge; 12] =
    [[0, 1], [2, 3], [3, 0], [1, 2], [4, 5], [6, 7], [7, 4], [5, 6], [0, 4], [1, 5], [2, 6], [3, 7]];

const TRIG_FACES: [ElementFace; 1] = [[0, 1, 2, -1]];
const QUAD_FACES: [ElementFace; 1] = [[0, 1, 2, 3]];
const TET_FACES: [ElementFace; 4] = [[3, 1, 2, -1], [3, 2, 0, -1], [3, 0, 1, -1], [0, 2, 1, -1]];
const PRISM_FACES: [ElementFace; 5] = [[0, 2, 1, -1], [3, 4, 5, -1], [2, 0, 3, 5], [0, 1, 4, 3], [1, 2, 5, 4]];
const PYRAMID_FACES: [ElementFace; 5] = [[0, 1, 4, -1], [1, 2, 4, -1], [2, 3, 4, -1], [3, 0, 4, -1], [0, 3, 2, 1]];
const HEX7_FACES: [ElementFace; 6] =
    [[0, 3, 2, 1], [4, 5, 6, -1], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 6, -1], [3, 0, 4, 6]];
const HEX_FACES: [ElementFace; 6] =
    [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];

impl ElementType {
    /// All element types, in order of their discriminants.
    pub const ALL: [ElementType; 17] = {
        use ElementType::*;
        [
            Segment, Segment3, Trig, Quad, Trig6, Quad6, Quad8, Tet, Tet10, Pyramid, Prism, Prism12, Hex, Hex20,
            Prism15, Pyramid13, Hex7,
        ]
    };

    /// The type with upstream value `v`, if there is one.
    pub fn from_u8(v: u8) -> Option<Self> {
        Self::ALL.into_iter().find(|t| *t as u8 == v)
    }

    /// Number of points (`element_info::np`).
    pub const fn np(self) -> usize {
        use ElementType::*;
        match self {
            Segment => 2,
            Segment3 => 3,
            Trig => 3,
            Quad => 4,
            Trig6 => 6,
            Quad6 => 6,
            Quad8 => 8,
            Tet => 4,
            Pyramid => 5,
            Prism => 6,
            Hex7 => 7,
            Hex => 8,
            Tet10 => 10,
            Prism12 => 12,
            Pyramid13 => 13,
            Prism15 => 15,
            Hex20 => 20,
        }
    }

    /// Number of vertices (`element_info::nv`).
    pub const fn nv(self) -> usize {
        use ElementType::*;
        match self {
            Segment | Segment3 => 2,
            Trig | Trig6 => 3,
            Quad | Quad6 | Quad8 => 4,
            Tet | Tet10 => 4,
            Pyramid | Pyramid13 => 5,
            Prism | Prism12 | Prism15 => 6,
            Hex7 => 7,
            Hex | Hex20 => 8,
        }
    }

    /// Number of edges (`element_info::nedges`).
    pub const fn nedges(self) -> usize {
        self.edges().len()
    }

    /// Number of faces (`element_info::nfaces`): 1 for surface elements, 0
    /// for segments.
    pub const fn nfaces(self) -> usize {
        self.faces().len()
    }

    /// Dimension (`element_info::dim`).
    pub const fn dim(self) -> usize {
        use ElementType::*;
        match self {
            Segment | Segment3 => 1,
            Trig | Trig6 | Quad | Quad6 | Quad8 => 2,
            _ => 3,
        }
    }

    /// Edges of the reference element (`element_info::Edges`).
    pub const fn edges(self) -> &'static [ElementEdge] {
        use ElementType::*;
        match self {
            Segment | Segment3 => &SEGM_EDGES,
            Trig | Trig6 => &TRIG_EDGES,
            Quad | Quad6 | Quad8 => &QUAD_EDGES,
            Tet | Tet10 => &TET_EDGES,
            Pyramid | Pyramid13 => &PYRAMID_EDGES,
            Prism | Prism12 | Prism15 => &PRISM_EDGES,
            Hex7 => &HEX7_EDGES,
            Hex | Hex20 => &HEX_EDGES,
        }
    }

    /// Faces of the reference element (`element_info::Faces`).
    pub const fn faces(self) -> &'static [ElementFace] {
        use ElementType::*;
        match self {
            Segment | Segment3 => &[],
            Trig | Trig6 => &TRIG_FACES,
            Quad | Quad6 | Quad8 => &QUAD_FACES,
            Tet | Tet10 => &TET_FACES,
            Prism | Prism12 | Prism15 => &PRISM_FACES,
            Pyramid | Pyramid13 => &PYRAMID_FACES,
            Hex7 => &HEX7_FACES,
            Hex | Hex20 => &HEX_FACES,
        }
    }

    /// The surface element type with `np` points (`Element2dTypeFromNP`).
    /// Six points give `Trig6`; a `Quad6` is only made by type.
    pub const fn surface_from_np(np: usize) -> Option<Self> {
        use ElementType::*;
        match np {
            3 => Some(Trig),
            4 => Some(Quad),
            6 => Some(Trig6),
            8 => Some(Quad8),
            _ => None,
        }
    }

    /// The volume element type with `np` points (`Element3dTypeFromNP`).
    pub const fn volume_from_np(np: usize) -> Option<Self> {
        use ElementType::*;
        match np {
            4 => Some(Tet),
            5 => Some(Pyramid),
            6 => Some(Prism),
            7 => Some(Hex7),
            8 => Some(Hex),
            10 => Some(Tet10),
            12 => Some(Prism12),
            13 => Some(Pyramid13),
            15 => Some(Prism15),
            20 => Some(Hex20),
            _ => None,
        }
    }
}

/// An element type that does not fit where it was used, or a point count with
/// no element type.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ElementTypeError {
    /// No volume element has this many points.
    VolumeNp(usize),
    /// No surface element has this many points.
    SurfaceNp(usize),
    /// The type has the wrong dimension for the element.
    Dimension(ElementType),
}

impl fmt::Display for ElementTypeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::VolumeNp(np) => write!(f, "no volume element has {np} points"),
            Self::SurfaceNp(np) => write!(f, "no surface element has {np} points"),
            Self::Dimension(t) => write!(f, "element type {t:?} has the wrong dimension"),
        }
    }
}

impl std::error::Error for ElementTypeError {}

/// Classification of a mesh point (`POINTTYPE`). The order matters:
/// upstream compares types (`Type() > EDGEPOINT`).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
#[repr(u8)]
pub enum PointType {
    /// Geometry vertex, or otherwise fixed (`FIXEDPOINT`).
    Fixed = 1,
    /// On a geometry edge (`EDGEPOINT`).
    Edge = 2,
    /// On a geometry face (`SURFACEPOINT`).
    Surface = 3,
    /// In a volume (`INNERPOINT`).
    Inner = 4,
}

/// Parameter information of a point on a surface (`PointGeomInfo`).
#[derive(Clone, Copy, PartialEq, Debug, Default)]
pub struct PointGeomInfo {
    /// Triangle number, for STL meshing.
    pub trignum: i32,
    /// First surface parameter, for OCC meshing.
    pub u: f64,
    /// Second surface parameter, for OCC meshing.
    pub v: f64,
}

/// Parameter information of a point on an edge (`EdgePointGeomInfo`).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct EdgePointGeomInfo {
    /// Surface information.
    pub gi: PointGeomInfo,
    /// Parameter along the edge curve.
    pub dist: f64,
}

impl Default for EdgePointGeomInfo {
    /// `trignum = -1`, everything else zero, like upstream.
    fn default() -> Self {
        Self { gi: PointGeomInfo { trignum: -1, u: 0.0, v: 0.0 }, dist: 0.0 }
    }
}

/// A point of the mesh (`MeshPoint`).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct MeshPoint {
    p: Point3,
    singular: f64,
    layer: i32,
    typ: PointType,
}

impl MeshPoint {
    /// A point at `p` in `layer` of type `typ`, not singular.
    pub fn new(p: Point3, layer: i32, typ: PointType) -> Self {
        Self { p, singular: 0.0, layer, typ }
    }

    /// The coordinates.
    pub fn point(&self) -> &Point3 {
        &self.p
    }

    /// The coordinates, mutable: moves the point keeping its layer and
    /// singularity (upstream's `mesh[pi](j) = ...`).
    pub fn coords_mut(&mut self) -> &mut Point3 {
        &mut self.p
    }

    /// Moves the point (`SetPoint`).
    ///
    /// Quirk kept from upstream: this also resets the layer to 0 (not 1) and
    /// the singularity to 0.
    pub fn set_point(&mut self, p: Point3) {
        self.p = p;
        self.layer = 0;
        self.singular = 0.0;
    }

    /// Scales the coordinates by `factor`.
    pub fn scale(&mut self, factor: f64) {
        for i in 0..3 {
            self.p[i] *= factor;
        }
    }

    /// The layer, for overlapping meshes (`GetLayer`).
    pub fn layer(&self) -> i32 {
        self.layer
    }

    /// The point type (`Type`).
    pub fn typ(&self) -> PointType {
        self.typ
    }

    /// Sets the point type (`SetType`).
    pub fn set_typ(&mut self, typ: PointType) {
        self.typ = typ;
    }

    /// Singularity factor for hp-refinement (`Singularity()`).
    pub fn singularity(&self) -> f64 {
        self.singular
    }

    /// Sets the singularity factor (`Singularity(s)`).
    pub fn set_singularity(&mut self, s: f64) {
        self.singular = s;
    }

    /// Is the singularity factor non-zero? (`IsSingular`)
    pub fn is_singular(&self) -> bool {
        self.singular != 0.0
    }
}

impl std::ops::Index<usize> for MeshPoint {
    type Output = f64;
    fn index(&self, i: usize) -> &f64 {
        &self.p[i]
    }
}

/// Flags of a surface element (`Element2dHeader::flagstruct`).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct Element2dFlags {
    /// Bad element.
    pub badel: bool,
    /// Marked for strong refinement.
    pub strongrefflag: bool,
    /// Deleted, will be removed by `compress`.
    pub deleted: bool,
    /// Visible.
    pub visible: bool,
}

/// A surface element (`Element2d` / `Element2dRef`).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Element2d {
    typ: ElementType,
    pnums: [PointIndex; ELEMENT2D_MAXPOINTS],
    geominfo: [PointGeomInfo; ELEMENT2D_MAXPOINTS],
    index: FaceRegionIndex,
    newest_vertex: i8,
    refflag: bool,
    is_curved: bool,
    next: SurfaceElementIndex,
    /// Flags.
    pub flags: Element2dFlags,
}

impl Default for Element2d {
    /// A triangle with invalid points and face index (`Element2d()`).
    fn default() -> Self {
        Self {
            typ: ElementType::Trig,
            pnums: [PointIndex::INVALID; ELEMENT2D_MAXPOINTS],
            geominfo: [PointGeomInfo::default(); ELEMENT2D_MAXPOINTS],
            index: FaceRegionIndex::INVALID,
            newest_vertex: -1,
            refflag: true,
            is_curved: false,
            next: SurfaceElementIndex::INVALID,
            flags: Element2dFlags { badel: false, strongrefflag: false, deleted: false, visible: true },
        }
    }
}

impl Element2d {
    /// An element of type `typ` with invalid points (`Element2d(ELEMENT_TYPE)`).
    ///
    /// # Errors
    ///
    /// If `typ` is not a surface element type.
    pub fn new(typ: ElementType) -> Result<Self, ElementTypeError> {
        let mut el = Self::default();
        el.set_typ(typ)?;
        Ok(el)
    }

    /// The element with `np` points (`Element2d(int)`): 3, 4, 6 or 8.
    ///
    /// # Errors
    ///
    /// For other point counts (upstream makes an element of type 0).
    pub fn from_np(np: usize) -> Result<Self, ElementTypeError> {
        let typ = ElementType::surface_from_np(np).ok_or(ElementTypeError::SurfaceNp(np))?;
        Ok(Self { typ, is_curved: typ.np() >= 4, ..Self::default() })
    }

    /// A triangle (`Element2d(pi1, pi2, pi3)`).
    pub fn trig(p: [PointIndex; 3]) -> Self {
        let mut el = Self::default();
        el.pnums[..3].copy_from_slice(&p);
        el
    }

    /// A quadrilateral (`Element2d(pi1, pi2, pi3, pi4)`); it counts as curved.
    pub fn quad(p: [PointIndex; 4]) -> Self {
        let mut el = Self::default();
        el.pnums[..4].copy_from_slice(&p);
        el.typ = ElementType::Quad;
        el.is_curved = true;
        el
    }

    /// The element type.
    pub fn typ(&self) -> ElementType {
        self.typ
    }

    /// Changes the type (`SetType`); the element counts as curved if it has
    /// four or more points.
    ///
    /// # Errors
    ///
    /// If `typ` is not a surface element type.
    pub fn set_typ(&mut self, typ: ElementType) -> Result<(), ElementTypeError> {
        if typ.dim() != 2 {
            return Err(ElementTypeError::Dimension(typ));
        }
        self.typ = typ;
        self.is_curved = typ.np() >= 4;
        Ok(())
    }

    /// Number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.typ.np()
    }

    /// Number of vertices (`GetNV`).
    pub fn nv(&self) -> usize {
        self.typ.nv()
    }

    /// The points (`PNums`).
    pub fn pnums(&self) -> &[PointIndex] {
        &self.pnums[..self.np()]
    }

    /// The points, mutable.
    pub fn pnums_mut(&mut self) -> &mut [PointIndex] {
        let np = self.np();
        &mut self.pnums[..np]
    }

    /// The vertices (`Vertices`).
    pub fn vertices(&self) -> &[PointIndex] {
        &self.pnums[..self.nv()]
    }

    /// Parameter information of the points (`GeomInfo`).
    pub fn geominfo(&self) -> &[PointGeomInfo] {
        &self.geominfo[..self.np()]
    }

    /// Parameter information of the points, mutable.
    pub fn geominfo_mut(&mut self) -> &mut [PointGeomInfo] {
        let np = self.np();
        &mut self.geominfo[..np]
    }

    /// The face descriptor (`GetIndex`).
    pub fn index(&self) -> FaceRegionIndex {
        self.index
    }

    /// Sets the face descriptor (`SetIndex`).
    pub fn set_index(&mut self, index: FaceRegionIndex) {
        self.index = index;
    }

    /// Local number of the newest vertex after bisection, `-1` if none.
    pub fn newest_vertex(&self) -> i8 {
        self.newest_vertex
    }

    /// Sets the newest vertex.
    pub fn set_newest_vertex(&mut self, v: i8) {
        self.newest_vertex = v;
    }

    /// The next element of the same face descriptor (`NextElement`); see
    /// [`crate::Mesh::surface_elements_of_face`].
    pub fn next_element(&self) -> SurfaceElementIndex {
        self.next
    }

    pub(crate) fn set_next_element(&mut self, next: SurfaceElementIndex) {
        self.next = next;
    }

    /// Is the element marked for refinement? (`TestRefinementFlag`)
    pub fn refinement_flag(&self) -> bool {
        self.refflag
    }

    /// Marks the element for refinement (`SetRefinementFlag`).
    pub fn set_refinement_flag(&mut self, flag: bool) {
        self.refflag = flag;
    }

    /// Is the element curved (high order)? (`IsCurved`)
    pub fn is_curved(&self) -> bool {
        self.is_curved
    }

    /// Sets the curved flag (`SetCurved`).
    pub fn set_curved(&mut self, curved: bool) {
        self.is_curved = curved;
    }

    /// Is the element deleted? (`IsDeleted`)
    pub fn is_deleted(&self) -> bool {
        self.flags.deleted
    }

    /// Marks the element deleted (`Delete`).
    pub fn delete(&mut self) {
        self.flags.deleted = true;
    }

    /// Inverts the orientation (`Invert`). Only triangles, `Trig6` and quads
    /// are handled; other types are left as they are (upstream prints an
    /// error).
    pub fn invert(&mut self) {
        let p = &mut self.pnums;
        match self.typ {
            ElementType::Trig => p.swap(1, 2),
            ElementType::Trig6 => {
                p.swap(1, 2);
                p.swap(4, 5);
            }
            ElementType::Quad => {
                p.swap(0, 3);
                p.swap(1, 2);
            }
            _ => {}
        }
    }

    /// Rotates the points so the smallest point number comes first
    /// (`NormalizeNumbering`).
    ///
    /// For elements with more than three points this rotates *all* points,
    /// including the edge midpoints of second order elements, like upstream.
    pub fn normalize_numbering(&mut self) {
        let np = self.np();
        let p = &mut self.pnums;
        if np == 3 {
            if p[0] < p[1] && p[0] < p[2] {
                return;
            }
            if p[1] < p[2] {
                let pi1 = p[1];
                p[1] = p[2];
                p[2] = p[0];
                p[0] = pi1;
            } else {
                let pi1 = p[2];
                p[2] = p[1];
                p[1] = p[0];
                p[0] = pi1;
            }
        } else {
            let mut mini = 0;
            for i in 1..np {
                if p[i] < p[mini] {
                    mini = i;
                }
            }
            p[..np].rotate_left(mini);
        }
    }
}

/// Flags of a volume element (`ElementHeader::flagstruct`).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct ElementFlags {
    /// Marked for refinement.
    pub marked: bool,
    /// Angles worse than the limit.
    pub badel: bool,
    /// For refinement à la Bey.
    pub reverse: bool,
    /// Illegal, will be split or swapped.
    pub illegal: bool,
    /// Is `illegal` valid?
    pub illegal_valid: bool,
    /// Marked for strong refinement.
    pub strongrefflag: bool,
    /// Deleted, will be removed by `compress`.
    pub deleted: bool,
    /// Not to be changed by optimization.
    pub fixed: bool,
}

/// A volume element (`Element` / `ElementRef`).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Element {
    typ: ElementType,
    pnums: [PointIndex; ELEMENT_MAXPOINTS],
    index: VolumeRegionIndex,
    newest_vertex: i8,
    is_curved: bool,
    refflag: bool,
    /// Flags.
    pub flags: ElementFlags,
}

impl Element {
    /// An element of type `typ` with invalid points and domain
    /// (`Element(ELEMENT_TYPE)`). Anything but a plain tet counts as curved.
    ///
    /// # Errors
    ///
    /// If `typ` is not a volume element type.
    pub fn new(typ: ElementType) -> Result<Self, ElementTypeError> {
        if typ.dim() != 3 {
            return Err(ElementTypeError::Dimension(typ));
        }
        Ok(Self {
            typ,
            pnums: [PointIndex::INVALID; ELEMENT_MAXPOINTS],
            index: VolumeRegionIndex::INVALID,
            newest_vertex: -1,
            is_curved: typ != ElementType::Tet,
            refflag: true,
            flags: ElementFlags { marked: true, ..ElementFlags::default() },
        })
    }

    /// The element with `np` points (`Element(int)`).
    ///
    /// # Errors
    ///
    /// If no volume element has `np` points.
    pub fn from_np(np: usize) -> Result<Self, ElementTypeError> {
        Self::new(ElementType::volume_from_np(np).ok_or(ElementTypeError::VolumeNp(np))?)
    }

    /// A tet with points `p`.
    pub fn tet(p: [PointIndex; 4]) -> Self {
        let mut el = Self::new(ElementType::Tet).unwrap_or_else(|_| unreachable!());
        el.pnums[..4].copy_from_slice(&p);
        el
    }

    /// The element type.
    pub fn typ(&self) -> ElementType {
        self.typ
    }

    /// Changes the type (`SetType`); the element counts as curved if it has
    /// more than four points.
    ///
    /// # Errors
    ///
    /// If `typ` is not a volume element type.
    pub fn set_typ(&mut self, typ: ElementType) -> Result<(), ElementTypeError> {
        if typ.dim() != 3 {
            return Err(ElementTypeError::Dimension(typ));
        }
        self.typ = typ;
        self.is_curved = typ.np() > 4;
        Ok(())
    }

    /// Changes the type to the one with `np` points (`SetNP`). Unlike
    /// [`set_typ`](Self::set_typ) this leaves the curved flag alone.
    ///
    /// # Errors
    ///
    /// If no volume element has `np` points; the element is then unchanged.
    pub fn set_np(&mut self, np: usize) -> Result<(), ElementTypeError> {
        self.typ = ElementType::volume_from_np(np).ok_or(ElementTypeError::VolumeNp(np))?;
        Ok(())
    }

    /// Number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.typ.np()
    }

    /// Number of vertices (`GetNV`).
    pub fn nv(&self) -> usize {
        self.typ.nv()
    }

    /// Number of faces (`GetNFaces`).
    pub fn nfaces(&self) -> usize {
        self.typ.nfaces()
    }

    /// The points (`PNums`).
    pub fn pnums(&self) -> &[PointIndex] {
        &self.pnums[..self.np()]
    }

    /// The points, mutable.
    pub fn pnums_mut(&mut self) -> &mut [PointIndex] {
        let np = self.np();
        &mut self.pnums[..np]
    }

    /// The vertices (`Vertices`).
    pub fn vertices(&self) -> &[PointIndex] {
        &self.pnums[..self.nv()]
    }

    /// The domain (`GetIndex`).
    pub fn index(&self) -> VolumeRegionIndex {
        self.index
    }

    /// Sets the domain (`SetIndex`).
    pub fn set_index(&mut self, index: VolumeRegionIndex) {
        self.index = index;
    }

    /// Local number of the newest vertex after bisection, `-1` if none.
    pub fn newest_vertex(&self) -> i8 {
        self.newest_vertex
    }

    /// Sets the newest vertex.
    pub fn set_newest_vertex(&mut self, v: i8) {
        self.newest_vertex = v;
    }

    /// Is the element marked for refinement? (`TestRefinementFlag`)
    pub fn refinement_flag(&self) -> bool {
        self.refflag
    }

    /// Marks the element for refinement (`SetRefinementFlag`).
    pub fn set_refinement_flag(&mut self, flag: bool) {
        self.refflag = flag;
    }

    /// Is the element curved (high order)? (`IsCurved`)
    pub fn is_curved(&self) -> bool {
        self.is_curved
    }

    /// Sets the curved flag (`SetCurved`).
    pub fn set_curved(&mut self, curved: bool) {
        self.is_curved = curved;
    }

    /// Is the element deleted? (`IsDeleted`)
    pub fn is_deleted(&self) -> bool {
        self.flags.deleted
    }

    /// Marks the element deleted (`Delete`).
    pub fn delete(&mut self) {
        self.flags.deleted = true;
    }

    /// Invalidates the cached legality (`Touch`).
    pub fn touch(&mut self) {
        self.flags.illegal_valid = false;
    }

    /// The cached legality, `None` if not valid (`Illegal` /
    /// `IllegalValid`).
    pub fn illegal(&self) -> Option<bool> {
        self.flags.illegal_valid.then_some(self.flags.illegal)
    }

    /// Caches the legality (`SetIllegal`).
    pub fn set_illegal(&mut self, illegal: bool) {
        self.flags.illegal = illegal;
        self.flags.illegal_valid = true;
    }

    /// Inverts the orientation (`Invert`) of tets, pyramids and prisms;
    /// other point counts are left as they are, like upstream.
    pub fn invert(&mut self) {
        let p = &mut self.pnums;
        match self.typ.np() {
            4 => p.swap(2, 3),
            5 => {
                p.swap(0, 3);
                p.swap(1, 2);
            }
            6 => {
                p.swap(0, 3);
                p.swap(1, 4);
                p.swap(2, 5);
            }
            _ => {}
        }
    }

    /// Face `i` (1-based, outward by upstream's convention) as a surface
    /// element (`GetFace`). Tets, `Tet10`, pyramids, prisms, `Hex7` and
    /// hexes; for other types `face` is left as it is, like upstream.
    pub fn get_face(&self, i: usize, face: &mut Element2d) {
        const TET: [[usize; 4]; 4] = [[3, 2, 3, 4], [3, 3, 1, 4], [3, 1, 2, 4], [3, 2, 1, 3]];
        const TET10: [[usize; 7]; 4] =
            [[3, 2, 3, 4, 10, 9, 8], [3, 3, 1, 4, 7, 10, 6], [3, 1, 2, 4, 9, 7, 5], [3, 2, 1, 3, 6, 8, 5]];
        const PYRAMID: [[usize; 5]; 5] =
            [[4, 1, 4, 3, 2], [3, 1, 2, 5, 0], [3, 2, 3, 5, 0], [3, 3, 4, 5, 0], [3, 4, 1, 5, 0]];
        const PRISM: [[usize; 5]; 5] =
            [[3, 1, 3, 2, 0], [3, 4, 5, 6, 0], [4, 1, 2, 5, 4], [4, 2, 3, 6, 5], [4, 3, 1, 4, 6]];
        const HEX7: [[usize; 5]; 6] =
            [[4, 4, 3, 2, 1], [4, 3, 7, 6, 2], [3, 7, 5, 6, 0], [4, 7, 4, 1, 5], [4, 1, 2, 6, 5], [3, 3, 4, 7, 0]];
        const HEX: [[usize; 5]; 6] =
            [[4, 4, 3, 2, 1], [4, 3, 7, 6, 2], [4, 7, 8, 5, 6], [4, 8, 4, 1, 5], [4, 1, 2, 6, 5], [4, 3, 4, 8, 7]];
        let set = |face: &mut Element2d, t: ElementType, idx: &[usize]| {
            face.set_typ(t).unwrap_or_else(|_| unreachable!());
            for j in 0..t.np() {
                face[j] = self.pnums[idx[j] - 1];
            }
        };
        use ElementType as T;
        match self.np() {
            4 => set(face, T::Trig, &TET[i - 1][1..]),
            10 => set(face, T::Trig6, &TET10[i - 1][1..]),
            5 => set(face, if i == 1 { T::Quad } else { T::Trig }, &PYRAMID[i - 1][1..]),
            6 => set(face, if i >= 3 { T::Quad } else { T::Trig }, &PRISM[i - 1][1..]),
            7 => set(face, if i == 3 || i == 6 { T::Trig } else { T::Quad }, &HEX7[i - 1][1..]),
            8 => set(face, T::Quad, &HEX[i - 1][1..]),
            _ => {}
        }
    }

    /// Volume of the tet spanned by the first four points (`Volume`), whatever
    /// the element type, with upstream's sign convention.
    pub fn volume(&self, points: &[MeshPoint]) -> f64 {
        let p = |i: usize| points[self.pnums[i].idx().expect("invalid point")].point();
        let v1: Vec3 = *p(1) - *p(0);
        let v2: Vec3 = *p(2) - *p(0);
        let v3: Vec3 = *p(3) - *p(0);
        -(v1.cross(&v2) * v3) / 6.0
    }
}

/// An edge segment (`Segment`).
///
/// [`index`](Self::index) is the edge descriptor, used for boundary
/// conditions; the geometry edge number lives in the descriptor.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Segment {
    pnums: [PointIndex; 3],
    epgeominfo: [EdgePointGeomInfo; 2],
    index: EdgeRegionIndex,
}

impl Default for Segment {
    /// All points and the index invalid.
    fn default() -> Self {
        Self {
            pnums: [PointIndex::INVALID; 3],
            epgeominfo: [EdgePointGeomInfo::default(); 2],
            index: EdgeRegionIndex::INVALID,
        }
    }
}

impl Segment {
    /// The segment from `p0` to `p1`.
    pub fn new(p0: PointIndex, p1: PointIndex) -> Self {
        let mut s = Self::default();
        s.pnums[0] = p0;
        s.pnums[1] = p1;
        s
    }

    /// Number of points: 3 if the midpoint is set, else 2 (`GetNP`).
    pub fn np(&self) -> usize {
        if self.pnums[2].is_valid() {
            3
        } else {
            2
        }
    }

    /// `Segment3` if the midpoint is set, else `Segment` (`GetType`).
    pub fn typ(&self) -> ElementType {
        if self.pnums[2].is_valid() {
            ElementType::Segment3
        } else {
            ElementType::Segment
        }
    }

    /// The points (`PNums`).
    pub fn pnums(&self) -> &[PointIndex] {
        &self.pnums[..self.np()]
    }

    /// The two end points (`Vertices`).
    pub fn vertices(&self) -> &[PointIndex] {
        &self.pnums[..2]
    }

    /// Surface information of end point `i` (`GeomInfo`).
    pub fn geominfo(&self, i: usize) -> &PointGeomInfo {
        &self.epgeominfo[i].gi
    }

    /// Surface information of end point `i`, mutable.
    pub fn geominfo_mut(&mut self, i: usize) -> &mut PointGeomInfo {
        &mut self.epgeominfo[i].gi
    }

    /// Edge information of end point `i` (`EPGeomInfo`).
    pub fn epgeominfo(&self, i: usize) -> &EdgePointGeomInfo {
        &self.epgeominfo[i]
    }

    /// Edge information of end point `i`, mutable.
    pub fn epgeominfo_mut(&mut self, i: usize) -> &mut EdgePointGeomInfo {
        &mut self.epgeominfo[i]
    }

    /// The edge descriptor (`GetIndex`).
    pub fn index(&self) -> EdgeRegionIndex {
        self.index
    }

    /// Sets the edge descriptor (`SetIndex`).
    pub fn set_index(&mut self, index: EdgeRegionIndex) {
        self.index = index;
    }
}

impl std::ops::Index<usize> for Segment {
    type Output = PointIndex;
    fn index(&self, i: usize) -> &PointIndex {
        &self.pnums[i]
    }
}

impl std::ops::IndexMut<usize> for Segment {
    fn index_mut(&mut self, i: usize) -> &mut PointIndex {
        &mut self.pnums[i]
    }
}

macro_rules! index_pnums {
    ($t:ty) => {
        impl std::ops::Index<usize> for $t {
            type Output = PointIndex;
            fn index(&self, i: usize) -> &PointIndex {
                &self.pnums[i]
            }
        }

        impl std::ops::IndexMut<usize> for $t {
            fn index_mut(&mut self, i: usize) -> &mut PointIndex {
                &mut self.pnums[i]
            }
        }
    };
}
index_pnums!(Element);
index_pnums!(Element2d);

/// A point element, e.g. a geometry vertex (`Element0d`).
#[derive(Clone, PartialEq, Debug, Default)]
pub struct Element0d {
    /// The point.
    pub pnum: PointIndex,
    /// Name (not stored in `.vol` files).
    pub name: String,
    /// The vertex region.
    pub index: VertexRegionIndex,
}

impl Element0d {
    /// The point element at `pnum` in region `index`.
    pub fn new(pnum: PointIndex, index: VertexRegionIndex) -> Self {
        Self { pnum, name: String::new(), index }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_info_tables() {
        for t in ElementType::ALL {
            assert_eq!(ElementType::from_u8(t as u8), Some(t));
            for e in t.edges() {
                assert!((e[0] as usize) < t.nv() && (e[1] as usize) < t.nv());
            }
        }
        assert_eq!(ElementType::Hex7.nedges(), 11);
        assert_eq!(ElementType::Prism.nfaces(), 5);
        assert_eq!(ElementType::Trig.nfaces(), 1);
        assert_eq!(ElementType::Segment3.nfaces(), 0);
        for np in 0..30 {
            if let Some(t) = ElementType::volume_from_np(np) {
                assert_eq!(t.np(), np);
            }
            if let Some(t) = ElementType::surface_from_np(np) {
                assert_eq!(t.np(), np);
            }
        }
    }

    #[test]
    fn normalize_numbering_rotates() {
        let p = |i| PointIndex::from_nr1(i);
        let mut el = Element2d::trig([p(5), p(2), p(7)]);
        el.normalize_numbering();
        assert_eq!(el.pnums(), &[p(2), p(7), p(5)]);
        let mut q = Element2d::quad([p(5), p(6), p(1), p(3)]);
        q.normalize_numbering();
        assert_eq!(q.pnums(), &[p(1), p(3), p(5), p(6)]);
    }

    #[test]
    fn defaults_match_upstream() {
        let el = Element::new(ElementType::Pyramid).unwrap();
        assert!(el.is_curved() && el.flags.marked && el.refinement_flag());
        assert!(!Element::new(ElementType::Tet).unwrap().is_curved());
        assert!(Element::new(ElementType::Trig).is_err());
        assert!(Element2d::from_np(4).unwrap().is_curved());
        assert!(Element2d::from_np(5).is_err());
        assert_eq!(Segment::default().epgeominfo(0).gi.trignum, -1);
    }
}
