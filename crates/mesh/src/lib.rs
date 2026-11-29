//! Mesh data structures of netgen and its `.vol` file format: a port of the
//! data side of `libsrc/meshing`.
//!
//! | Module | Upstream |
//! |---|---|
//! | [`index`] | `PointIndex`, `ElIndex<D>`, `RegionIndex<D>` (`meshtype.hpp`) |
//! | [`element`] | `ELEMENT_TYPE` and `element_info`, `MeshPoint`, `Element`, `Element2d`, `Segment`, `Element0d` |
//! | [`region`] | `Region<D>`: face and edge descriptors, domains, vertex regions |
//! | [`identifications`] | `Identifications` |
//! | [`mesh`] | `Mesh` (storage, names, `CalcSurfacesOfNode`, edge descriptor bookkeeping) |
//! | [`vol`] | `Mesh::Save` / `Mesh::Load` (`.vol` text format) |
//! | [`hashtable`] | ngcore's `ClosedHashTable` |
//!
//! ## Fidelity
//!
//! `.vol` output is byte-identical to upstream's, and reading reproduces
//! upstream's mesh state (including its quirks, which are documented where
//! they occur). `tests/golden.rs` checks both against files written by the
//! C++ build.
//!
//! ## Not ported (yet)
//!
//! Everything that needs topology, search trees, local mesh size, curved
//! elements, geometry or MPI: `MeshTopology`, `CurvedElements`,
//! `AnisotropicClusters`, `LocalH`, element search trees, shape functions and
//! quality measures, compression, refinement, archives (`DoArchive`) and the
//! compressed and binary file variants.

mod cpp_io;
pub mod element;
pub mod hashtable;
pub mod identifications;
pub mod index;
pub mod mesh;
pub mod region;
pub mod vol;

pub use cpp_io::ParseError;
pub use element::{
    EdgePointGeomInfo, Element, Element0d, Element2d, ElementType, MeshPoint, PointGeomInfo, PointType, Segment,
};
pub use identifications::{IdType, Identifications};
pub use index::{
    EdgeRegionIndex, ElementIndex, FaceRegionIndex, PointElementIndex, PointIndex, SegmentIndex, SurfaceElementIndex,
    VertexRegionIndex, VolumeRegionIndex,
};
pub use mesh::{GeomType, Mesh, TopologyNumbering};
pub use region::{EdgeRegion, FaceRegion, VertexRegion, VolumeRegion};
pub use vol::VolError;
