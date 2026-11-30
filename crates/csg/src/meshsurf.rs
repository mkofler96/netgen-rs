//! Surface meshing of CSG surfaces (`meshsurf.hpp` / `meshsurf.cpp`): the
//! chart is the surface's tangential plane. Also the projections the
//! surface optimizer asks of the geometry (`CSGeometry::ProjectPoint`,
//! `GetNormal`, `PointBetween`, `PointBetweenEdge`).

use netgen_gprim::{Point2, Point3, Vec3};
use netgen_mesh::element::{EdgePointGeomInfo, PointGeomInfo};
use netgen_meshing::adfront2::MultiPointGeomInfo;
use netgen_meshing::geometry::{RefinementGeometry, SurfaceGeometry};
use netgen_meshing::meshing2::{ChartError, Meshing2Chart};
use netgen_meshing::params::MeshingParameters;

use crate::csgeom::CsGeometry;
use crate::surface::{project_to_edge, Surface, TangentPlane};

/// The chart of `Meshing2Surfaces`.
pub struct CsgSurfaceChart<'a> {
    surface: &'a dyn Surface,
    tp: TangentPlane,
    mparam: &'a MeshingParameters,
}

impl<'a> CsgSurfaceChart<'a> {
    /// `Meshing2Surfaces (geo, surf, mp, boundingbox)`
    pub fn new(surface: &'a dyn Surface, mparam: &'a MeshingParameters) -> Self {
        Self { surface, tp: TangentPlane::default(), mparam }
    }
}

impl Meshing2Chart for CsgSurfaceChart<'_> {
    fn define_transformation(
        &mut self,
        p1: Point3,
        p2: Point3,
        _gi1: &PointGeomInfo,
        _gi2: &PointGeomInfo,
    ) -> Result<(), ChartError> {
        self.surface.define_tangential_plane(&mut self.tp, &p1, &p2);
        Ok(())
    }

    fn transform_to_plain(&self, locpoint: &Point3, _geominfo: &MultiPointGeomInfo, h: f64) -> (Point2, i32) {
        self.surface.to_plane(&self.tp, locpoint, h)
    }

    fn transform_from_plain(&self, plainpoint: &Point2, gi: &mut PointGeomInfo, h: f64) -> Point3 {
        let p = self.surface.from_plane(&self.tp, plainpoint, h);
        gi.trignum = 1;
        p
    }

    fn calc_local_h(&self, p: &Point3, gh: f64) -> f64 {
        self.surface.loc_h(p, 3.0, 1.0, self.mparam, gh)
    }
}

impl SurfaceGeometry for CsGeometry {
    fn normal(&self, surfind: i32, p: &Point3, _gi: Option<&PointGeomInfo>) -> Vec3 {
        let mut hn = self.surface(surfind as usize).calc_gradient(p);
        hn.normalize();
        hn
    }

    fn project_point_gi(&self, surfind: i32, p: &mut Point3, _gi: &mut PointGeomInfo) -> bool {
        self.surface(surfind as usize).project(p);
        true
    }

    fn project_point(&self, surfind: i32, p: &mut Point3) -> PointGeomInfo {
        self.surface(surfind as usize).project(p);
        PointGeomInfo::default()
    }

    fn point_between(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        surfi: i32,
        _gi1: &PointGeomInfo,
        _gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        let mut hnewp = *p1 + secpoint * (*p2 - *p1);
        // upstream only sets trignum of the caller's fresh geominfo
        let mut newgi = PointGeomInfo::default();
        if surfi != -1 {
            self.surface(surfi as usize).project(&mut hnewp);
            newgi.trignum = 1;
        }
        (hnewp, newgi)
    }
}

impl RefinementGeometry for CsGeometry {
    /// `CSGeometry::PointBetweenEdge`: projected onto the intersection of
    /// the two surfaces, or onto the one surface. The geometry info stays
    /// the caller's fresh one.
    fn point_between_edge(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        surfi1: i32,
        surfi2: i32,
        _edgenr: i32,
        _ap1: &EdgePointGeomInfo,
        _ap2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo) {
        let mut hnewp = *p1 + secpoint * (*p2 - *p1);
        if surfi1 != -1 && surfi2 != -1 && surfi1 != surfi2 {
            project_to_edge(self.surface(surfi1 as usize), self.surface(surfi2 as usize), &mut hnewp);
        } else if surfi1 != -1 {
            self.surface(surfi1 as usize).project(&mut hnewp);
        }
        (hnewp, EdgePointGeomInfo::default())
    }

    /// `CSGeometry::GetTangent`: along the intersection of the two
    /// surfaces.
    fn tangent(&self, p: &Point3, surfi1: i32, surfi2: i32, _egi: &EdgePointGeomInfo, _edgenr: i32) -> Vec3 {
        let n1 = self.surface(surfi1 as usize).normal_vector(p);
        let n2 = self.surface(surfi2 as usize).normal_vector(p);
        let mut tau = n1.cross(&n2);
        tau.normalize();
        tau
    }

    /// `CSGeometry::ProjectPointEdge`: onto the intersection of the two
    /// surfaces.
    fn project_point_edge(
        &self,
        surfi1: i32,
        surfi2: i32,
        p: &mut Point3,
        _gi: Option<&mut EdgePointGeomInfo>,
        _edgenr: i32,
    ) {
        project_to_edge(self.surface(surfi1 as usize), self.surface(surfi2 as usize), p);
    }
}
