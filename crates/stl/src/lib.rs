//! STL geometries (`libsrc/stlgeom`): triangulated surfaces read from STL
//! files, analysed into edges (by the angle between neighbouring
//! triangles), faces and charts (patches flat enough to mesh in a plane),
//! then meshed: the edges are divided by the mesh size, each face is meshed
//! by the advancing front in the charts' planes, the surface mesh is
//! optimized on the triangulation, and the volume is meshed.
//!
//! Numbering follows upstream: points, triangles, edges, lines, charts and
//! faces are 1-based `i32` ids. The STL doctor's batch functions are in
//! [`doctor`], its interactive edge editing in `doctor_edit.rs`; the
//! visualization is not ported.

mod chart;
pub mod doctor;
mod doctor_edit;
mod edges;
mod geom;
mod line;
mod meshsize;
mod surface;
mod tool;
mod topology;

pub use geom::StlGeometry;
pub use geom::StlStatus;
pub use line::{StlEdge, StlLine, ED_CANDIDATE, ED_CONFIRMED, ED_EXCLUDED, ED_UNDEFINED};
pub use surface::{generate_mesh, stl_meshing, stl_surface_meshing, stl_surface_optimization, StlMeshingResult};
pub use tool::{StlChart, StlParameters};
pub use topology::{LoadError, ReadTriangle, StlTopEdge, StlTriangle};
