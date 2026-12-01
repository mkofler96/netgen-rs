//! Mesh data structures of netgen and its `.vol` file format: a port of the
//! data side of `libsrc/meshing`.
//!
//! | Module | Upstream |
//! |---|---|
//! | [`index`] | `PointIndex`, `ElIndex<D>`, `RegionIndex<D>` (`meshtype.hpp`) |
//! | [`element`] | `ELEMENT_TYPE` and `element_info`, `MeshPoint`, `Element`, `Element2d`, `Segment`, `Element0d` |
//! | [`region`] | `Region<D>`: face and edge descriptors, domains, vertex regions |
//! | [`identifications`] | `Identifications` |
//! | [`mesh`] | `Mesh` (storage, names, `CalcSurfacesOfNode`, edge descriptor bookkeeping, mesh size functions) |
//! | [`localh`] | `LocalH`, `GradingBox`: the mesh size octree |
//! | [`vol`] | `Mesh::Save` / `Mesh::Load` (`.vol` text format) |
//! | [`volbin`] | `Mesh::DoArchive` (`.vol.bin` binary archives) |
//! | [`hashtable`] | ngcore's `ClosedHashTable` |
//! | [`cpp_io`] | C++ iostream number formatting and `>>` parsing, for byte-identical text formats |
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
//! Everything that needs topology, search trees, curved
//! elements, geometry or MPI: `MeshTopology`, `CurvedElements`,
//! `AnisotropicClusters`, `LocalH::FindInnerBoxes`, element search trees, shape functions and
//! quality measures, compression, refinement, and archives of geometries.

pub mod clusters;
pub mod cpp_io;
pub mod curved;
pub mod element;
pub mod hashtable;
pub mod hpinfo;
pub mod identifications;
pub mod index;
mod jacobian;
pub mod localh;
pub mod mesh;
mod mesh_size;
pub mod meshtopology;
mod open_elements;
pub mod region;
pub mod topology;
pub mod vol;
pub mod volbin;

pub use cpp_io::ParseError;
pub use element::{
    EdgePointGeomInfo, Element, Element0d, Element2d, ElementType, MeshPoint, PointGeomInfo, PointType, Segment,
};
pub use identifications::{IdType, Identifications};
pub use index::{
    EdgeRegionIndex, ElementIndex, FaceRegionIndex, PointElementIndex, PointIndex, SegmentIndex, SurfaceElementIndex,
    VertexRegionIndex, VolumeRegionIndex,
};
pub use jacobian::{jacobian_badness_2d, jacobian_badness_dir_deriv_2d};
pub use localh::{Front2Inside, Front3Inside, LocalH};
pub use mesh::{GeomType, Mesh, TopologyNumbering};
pub use mesh_size::RestrictH;
pub use region::{EdgeRegion, FaceRegion, VertexRegion, VolumeRegion};
pub use vol::VolError;
pub use volbin::{ArchiveFormat, VolBinError};
