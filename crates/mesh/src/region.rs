//! Regions: the geometric entities mesh elements belong to (`Region<D>` in
//! `meshtype.hpp`). Volume regions are domains (materials), face regions
//! are face descriptors, edge regions are edge descriptors.

use netgen_gprim::Vector;

use crate::index::{FaceRegionIndex, SurfaceElementIndex};

/// The name reported for a region without one (`RegionBase::default_name`).
pub const DEFAULT_NAME: &str = "default";

/// The name shared by regions of all dimensions (`RegionBase`).
///
/// "Not set" and "set to `default`" are different states upstream: only the
/// former is skipped when files list region names.
#[derive(Clone, PartialEq, Eq, Debug, Default)]
pub struct RegionName(Option<String>);

impl RegionName {
    /// The name, `"default"` if not set (`GetName`).
    pub fn get(&self) -> &str {
        self.0.as_deref().unwrap_or(DEFAULT_NAME)
    }

    /// Is a name set? (`HasName`)
    pub fn is_set(&self) -> bool {
        self.0.is_some()
    }

    /// Sets or clears the name (`SetName`).
    pub fn set(&mut self, name: Option<String>) {
        self.0 = name;
    }

    /// The name as stored, `None` if not set (`OptName`).
    pub fn opt(&self) -> Option<&str> {
        self.0.as_deref()
    }
}

/// A domain (`Region<3>`).
#[derive(Clone, PartialEq, Debug, Default)]
pub struct VolumeRegion {
    /// Name, the material.
    pub name: RegionName,
}

impl VolumeRegion {
    /// A region with name `name`.
    pub fn named(name: Option<String>) -> Self {
        Self { name: RegionName(name) }
    }
}

/// A vertex region (`Region<0>`).
#[derive(Clone, PartialEq, Debug, Default)]
pub struct VertexRegion {
    /// Name.
    pub name: RegionName,
}

impl VertexRegion {
    /// A region with name `name`.
    pub fn named(name: Option<String>) -> Self {
        Self { name: RegionName(name) }
    }
}

/// A face descriptor (`Region<2>`, alias `FaceDescriptor`).
///
/// Domain numbers are 1-based with 0 for "outside"; the name is the boundary
/// condition name.
#[derive(Clone, PartialEq, Debug)]
pub struct FaceRegion {
    /// Name, the boundary condition name (`GetBCName`).
    pub name: RegionName,
    surfnr: i32,
    domin: i32,
    domout: i32,
    tlosurf: i32,
    bcprop: i32,
    surfcolour: Vector<4>,
    pub(crate) firstelement: SurfaceElementIndex,
    domin_singular: f64,
    domout_singular: f64,
}

impl Default for FaceRegion {
    /// All numbers 0 except `tlosurf = -1`, green and opaque (`Region()`).
    fn default() -> Self {
        Self {
            name: RegionName::default(),
            surfnr: 0,
            domin: 0,
            domout: 0,
            tlosurf: -1,
            bcprop: 0,
            surfcolour: Vector([0.0, 1.0, 0.0, 1.0]),
            firstelement: SurfaceElementIndex::INVALID,
            domin_singular: 0.0,
            domout_singular: 0.0,
        }
    }
}

impl FaceRegion {
    /// A face descriptor on surface `surfnr` between domains `domin` and
    /// `domout`; the bc number defaults to `surfnr` (`Region(surfnr, domin,
    /// domout, tlosurf)`).
    pub fn new(surfnr: i32, domin: i32, domout: i32, tlosurf: i32) -> Self {
        Self { surfnr, domin, domout, tlosurf, bcprop: surfnr, ..Self::default() }
    }

    /// The geometry surface, 0 if not available (`SurfNr`).
    pub fn surfnr(&self) -> i32 {
        self.surfnr
    }
    /// Domain inside (`DomainIn`).
    pub fn domain_in(&self) -> i32 {
        self.domin
    }
    /// Domain outside (`DomainOut`).
    pub fn domain_out(&self) -> i32 {
        self.domout
    }
    /// Top level object number of the surface (`TLOSurface`).
    pub fn tlosurface(&self) -> i32 {
        self.tlosurf
    }
    /// Boundary condition number (`BCProperty`).
    pub fn bcproperty(&self) -> i32 {
        self.bcprop
    }
    /// Surface colour RGBA (`SurfColour`).
    pub fn surfcolour(&self) -> Vector<4> {
        self.surfcolour
    }
    /// Singularity of the inner domain at this face (`DomainInSingular`).
    pub fn domain_in_singular(&self) -> f64 {
        self.domin_singular
    }
    /// Singularity of the outer domain at this face (`DomainOutSingular`).
    pub fn domain_out_singular(&self) -> f64 {
        self.domout_singular
    }
    /// First surface element of the per-face list (`FirstElement`).
    pub fn first_element(&self) -> SurfaceElementIndex {
        self.firstelement
    }

    /// Sets the surface (`SetSurfNr`).
    pub fn set_surfnr(&mut self, v: i32) {
        self.surfnr = v;
    }
    /// Sets the inner domain (`SetDomainIn`).
    pub fn set_domain_in(&mut self, v: i32) {
        self.domin = v;
    }
    /// Sets the outer domain (`SetDomainOut`).
    pub fn set_domain_out(&mut self, v: i32) {
        self.domout = v;
    }
    /// Sets the boundary condition number (`SetBCProperty`).
    pub fn set_bcproperty(&mut self, v: i32) {
        self.bcprop = v;
    }
    /// Sets the surface colour (`SetSurfColour`).
    pub fn set_surfcolour(&mut self, c: Vector<4>) {
        self.surfcolour = c;
    }
    /// Sets the inner singularity (`SetDomainInSingular`).
    pub fn set_domain_in_singular(&mut self, v: f64) {
        self.domin_singular = v;
    }
    /// Sets the outer singularity (`SetDomainOutSingular`).
    pub fn set_domain_out_singular(&mut self, v: f64) {
        self.domout_singular = v;
    }
}

/// An edge descriptor (`Region<1>`, alias `EdgeDescriptor`).
#[derive(Clone, PartialEq, Debug)]
pub struct EdgeRegion {
    /// Name.
    pub name: RegionName,
    edgenr: i32,
    surfnr: [i32; 2],
    singedge_left: f64,
    singedge_right: f64,
    tlosurf: i32,
    domin: i32,
    domout: i32,
    index: FaceRegionIndex,
}

impl Default for EdgeRegion {
    /// All numbers `-1`, no singularity.
    fn default() -> Self {
        Self::new(-1, -1, -1, -1, -1, -1)
    }
}

impl EdgeRegion {
    /// An edge descriptor (`Region(edgenr, surfnr1, surfnr2, domin, domout,
    /// tlosurf)`).
    pub fn new(edgenr: i32, surfnr1: i32, surfnr2: i32, domin: i32, domout: i32, tlosurf: i32) -> Self {
        Self {
            name: RegionName::default(),
            edgenr,
            surfnr: [surfnr1, surfnr2],
            singedge_left: 0.0,
            singedge_right: 0.0,
            tlosurf,
            domin,
            domout,
            index: FaceRegionIndex::INVALID,
        }
    }

    /// The geometry edge (`EdgeNr`).
    pub fn edgenr(&self) -> i32 {
        self.edgenr
    }
    /// Adjacent surface `i` (0 or 1) (`SurfNr`).
    pub fn surfnr(&self, i: usize) -> i32 {
        self.surfnr[i]
    }
    /// Singularity on the left (`SingEdgeLeft`).
    pub fn sing_edge_left(&self) -> f64 {
        self.singedge_left
    }
    /// Singularity on the right (`SingEdgeRight`).
    pub fn sing_edge_right(&self) -> f64 {
        self.singedge_right
    }
    /// Legacy CSG top level object (`TLOSurface`).
    pub fn tlosurface(&self) -> i32 {
        self.tlosurf
    }
    /// Legacy inner domain (`DomainIn`).
    pub fn domain_in(&self) -> i32 {
        self.domin
    }
    /// Legacy outer domain (`DomainOut`).
    pub fn domain_out(&self) -> i32 {
        self.domout
    }
    /// The face descriptor this edge belongs to, recomputed by
    /// [`crate::Mesh::rebuild_fd_indices`] and not stored in files
    /// (`GetIndex`).
    pub fn index(&self) -> FaceRegionIndex {
        self.index
    }

    /// Sets the geometry edge (`SetEdgeNr`).
    pub fn set_edgenr(&mut self, v: i32) {
        self.edgenr = v;
    }
    /// Sets adjacent surface `i` (`SetSurfNr`).
    pub fn set_surfnr(&mut self, i: usize, v: i32) {
        self.surfnr[i] = v;
    }
    /// Sets the left singularity (`SetSingEdgeLeft`).
    pub fn set_sing_edge_left(&mut self, v: f64) {
        self.singedge_left = v;
    }
    /// Sets the right singularity (`SetSingEdgeRight`).
    pub fn set_sing_edge_right(&mut self, v: f64) {
        self.singedge_right = v;
    }
    /// Sets the top level object (`SetTLOSurface`).
    pub fn set_tlosurface(&mut self, v: i32) {
        self.tlosurf = v;
    }
    /// Sets the inner domain (`SetDomainIn`).
    pub fn set_domain_in(&mut self, v: i32) {
        self.domin = v;
    }
    /// Sets the outer domain (`SetDomainOut`).
    pub fn set_domain_out(&mut self, v: i32) {
        self.domout = v;
    }
    /// Sets the face descriptor (`SetIndex`).
    pub fn set_index(&mut self, i: FaceRegionIndex) {
        self.index = i;
    }
}
