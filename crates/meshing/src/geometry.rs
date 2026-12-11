//! The geometry interface of the meshers (`NetgenGeometry` /
//! `GeometryFace` in `basegeom.hpp`): what surface meshing asks of the
//! geometry kernel. A kernel (OpenCascade upstream, solidcore here later)
//! implements it per face, numbered from 1 like upstream's `surfind`.

use netgen_gprim::{Point3, Vec3};
use netgen_mesh::{EdgePointGeomInfo, PointGeomInfo};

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

    /// Maximal angle between neighbouring element normals the surface
    /// optimizer may create; 0 for no limit (`BentEdgeAngle`).
    fn bent_edge_angle(&self, _mp: &crate::params::MeshingParameters) -> f64 {
        0.0
    }

    /// The point at `secpoint` between `p1` and `p2` on face `surfi`
    /// (`PointBetween`). The default is `GeometryFace::PointBetween`
    /// without periodic alignment: interpolate point and parameters, then
    /// project.
    fn point_between(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        surfi: i32,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        let mut newp = *p1 + secpoint * (*p2 - *p1);
        let mut newgi = PointGeomInfo {
            trignum: gi1.trignum,
            u: gi1.u + secpoint * (gi2.u - gi1.u),
            v: gi1.v + secpoint * (gi2.v - gi1.v),
        };
        if !self.project_point_gi(surfi, &mut newp, &mut newgi) {
            newgi = self.project_point(surfi, &mut newp);
        }
        (newp, newgi)
    }
}

/// What refinement, second order and curving ask of a geometry
/// (`NetgenGeometry`'s edge functions and its faces' `UpdateGeomInfo` and
/// `AlignGeomInfo`).
pub trait RefinementGeometry: SurfaceGeometry {
    /// The point at `secpoint` between `p1` and `p2` on geometry edge
    /// `edgenr` (1-based; others are straight), the intersection of
    /// surfaces `surfi1` and `surfi2` for CSG (`PointBetweenEdge`).
    #[allow(clippy::too_many_arguments)]
    fn point_between_edge(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        surfi1: i32,
        surfi2: i32,
        edgenr: i32,
        ap1: &EdgePointGeomInfo,
        ap2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo);

    /// Recomputes the parameters of `p` on face `surfnr` if the geometry has
    /// that face (`GetFace(surfnr-1).UpdateGeomInfo`).
    fn update_geom_info(&self, _surfnr: i32, _p: &Point3, _gi: &mut PointGeomInfo) {}

    /// The tangent of geometry edge `edgenr` (or of the intersection of
    /// surfaces `surfi1` and `surfi2`) at `p` (`GetTangent`).
    ///
    /// # Panics
    ///
    /// Like upstream's base geometry, which throws.
    fn tangent(&self, _p: &Point3, _surfi1: i32, _surfi2: i32, _egi: &EdgePointGeomInfo, _edgenr: i32) -> Vec3 {
        panic!("Base geometry get tangent called")
    }

    /// Projects `p` onto geometry edge `edgenr` (or the intersection of
    /// the two surfaces), updating `gi` (`ProjectPointEdge`).
    fn project_point_edge(
        &self,
        _surfi1: i32,
        _surfi2: i32,
        _p: &mut Point3,
        _gi: Option<&mut EdgePointGeomInfo>,
        _edgenr: i32,
    ) {
    }

    /// After bisection: recomputes the parameters of `p` on face `surfnr`
    /// if the geometry has that face and its point at `gi` is farther than
    /// 1e-8 times the face size from `p`; `true` if `gi` was updated.
    fn bisect_update_geom_info(&self, _surfnr: i32, _p: &Point3, _gi: &mut PointGeomInfo) -> bool {
        false
    }

    /// Makes the parameters of two points on face `surfnr` consistent
    /// across periodic seams, if the geometry has that face
    /// (`GetFace(surfnr-1).AlignGeomInfo`).
    fn align_geom_info(&self, _surfnr: i32, _gi1: &mut PointGeomInfo, _gi2: &mut PointGeomInfo) {}
}
