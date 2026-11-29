//! The geometry interface of the meshers (`NetgenGeometry` /
//! `GeometryFace` in `basegeom.hpp`): what surface meshing asks of the
//! geometry kernel. A kernel (OpenCascade upstream, solidcore here later)
//! implements it per face, numbered from 1 like upstream's `surfind`.

use netgen_gprim::{Point3, Vec3};
use netgen_mesh::PointGeomInfo;

/// Surface queries of a geometry (`NetgenGeometry`'s face functions).
pub trait SurfaceGeometry {
    /// The unit normal of face `surfind` at `p` (`GetNormal`); upstream
    /// returns the zero vector for unknown faces.
    fn normal(&self, surfind: i32, p: &Point3, gi: Option<&PointGeomInfo>) -> Vec3;

    /// Projects `p` onto face `surfind`, starting from the parameters in
    /// `gi` and updating both (`ProjectPointGI`); `false` if that failed.
    fn project_point_gi(&self, surfind: i32, p: &mut Point3, gi: &mut PointGeomInfo) -> bool;

    /// Projects `p` onto face `surfind` without a start value
    /// (`ProjectPoint`), returning its parameters.
    fn project_point(&self, surfind: i32, p: &mut Point3) -> PointGeomInfo;
}
