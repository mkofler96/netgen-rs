//! 2D spline geometries (`libsrc/geom2d`): `SplineGeometry2d`, its `.in2d`
//! file formats, and meshing by `MeshFromSpline2D`.
//!
//! A geometry is a set of curves (lines, rational quadratic splines,
//! circular arcs, polygons, B-splines), each with the domain numbers on its
//! left and right side, a boundary condition number and mesh size hints.
//! Domains have materials, maximal mesh sizes and may be meshed with quads
//! or as tensor-product grids.
//!
//! Not ported: `csg2d` (2D constructive solid geometry, partly ported for
//! boundary layers in `netgen-meshing`), the Python interface and archives.

pub mod csg2d;
mod genmesh2d;
mod istream;
mod load;

use netgen_gprim::spline::{GeomPoint2, SplineSeg};
use netgen_gprim::{Point2, Point3, Vec3};
use netgen_mesh::{EdgePointGeomInfo, PointGeomInfo};
use netgen_meshing::geometry::{RefinementGeometry, SurfaceGeometry};

pub use genmesh2d::{mesh_from_spline_2d, mesh_from_spline_2d_with, MeshFromSpline2dError};
pub use load::LoadError;

/// A curve of the geometry with its domains and hints (`SplineSegExt`).
#[derive(Clone, Debug)]
pub struct SplineSegExt {
    /// The curve.
    pub seg: SplineSeg,
    /// Domain on the left (0: outside).
    pub leftdom: i32,
    /// Domain on the right (0: outside).
    pub rightdom: i32,
    /// Refinement factor along the curve.
    pub reffak: f64,
    /// Maximal mesh size along the curve.
    pub hmax: f64,
    /// Boundary condition number.
    pub bc: i32,
    /// Copy the edge mesh of this curve (1-based, -1: mesh it), for
    /// periodic boundaries.
    pub copyfrom: i32,
    /// hp-refinement towards the left side.
    pub hpref_left: f64,
    /// hp-refinement towards the right side.
    pub hpref_right: f64,
    /// Mesh layer (from the adjacent domains).
    pub layer: i32,
}

impl SplineSegExt {
    /// `seg` between no domains with no hints; upstream leaves all but the
    /// layer uninitialized.
    pub fn new(seg: SplineSeg) -> Self {
        Self {
            seg,
            leftdom: 0,
            rightdom: 0,
            reffak: 1.0,
            hmax: 1e99,
            bc: 1,
            copyfrom: -1,
            hpref_left: 0.0,
            hpref_right: 0.0,
            layer: 1,
        }
    }

    /// `CalcCurvature`.
    pub fn curvature(&self, t: f64) -> f64 {
        self.seg.curvature(t)
    }

    /// The length of the polygon through 101 points (`Length`): upstream's
    /// `SplineSegExt` does not forward `Length` to its curve, so lines are
    /// measured this way too.
    pub fn length(&self) -> f64 {
        let n = 100;
        let dt = 1.0 / f64::from(n);
        let mut pold = self.seg.point(0.0);
        let mut l = 0.0;
        for i in 1..=n {
            let p = self.seg.point(f64::from(i) * dt);
            l += netgen_gprim::dist(&p, &pold);
            pold = p;
        }
        l
    }
}

/// A 2D spline geometry (`SplineGeometry2d`).
#[derive(Clone, Debug, Default)]
pub struct SplineGeometry2d {
    /// The points the curves were defined by.
    pub geompoints: Vec<GeomPoint2>,
    /// The curves.
    pub splines: Vec<SplineSegExt>,
    /// Domain materials (`None`: no name).
    pub materials: Vec<Option<String>>,
    /// Domain maximal mesh sizes.
    pub maxh: Vec<f64>,
    /// Domains meshed with quads.
    pub quadmeshing: Vec<bool>,
    /// Domains meshed as tensor-product grids.
    pub tensormeshing: Vec<bool>,
    /// Domain mesh layers.
    pub layer: Vec<i32>,
    /// Boundary condition names (`None`: "default").
    pub bcnames: Vec<Option<String>>,
    /// Grading towards the curves (`elto0`).
    pub elto0: f64,
    /// Points with a restricted mesh size (`restricted_h` of
    /// `NetgenGeometry`).
    pub restricted_h: Vec<(Point3, f64)>,
}

impl SplineGeometry2d {
    /// An empty geometry.
    pub fn new() -> Self {
        Self { elto0: 1.0, ..Self::default() }
    }

    /// Curve `i` (0-based) (`GetSpline`).
    pub fn spline(&self, i: usize) -> &SplineSegExt {
        &self.splines[i]
    }

    /// The bounding box of 20 points per curve (`GetBoundingBox`).
    pub fn bounding_box(&self) -> (Point2, Point2) {
        if self.splines.is_empty() {
            return (Point2::default(), Point2::default());
        }
        let mut pmin = Point2::default();
        let mut pmax = Point2::default();
        for (i, s) in self.splines.iter().enumerate() {
            let points = s.seg.points(20);
            if i == 0 {
                pmin = points[0];
                pmax = points[0];
            }
            for p in &points {
                pmin.set_to_min(p);
                pmax.set_to_max(p);
            }
        }
        (pmin, pmax)
    }

    /// The material of domain `domnr` (`GetMaterial`).
    pub fn material(&self, domnr: i32) -> Option<&str> {
        if domnr >= 1 && self.materials.len() >= domnr as usize {
            self.materials[domnr as usize - 1].as_deref()
        } else {
            None
        }
    }

    /// Sets the material of domain `domnr` (`SetMaterial`).
    ///
    /// # Panics
    ///
    /// If `domnr < 1`.
    pub fn set_material(&mut self, domnr: i32, material: &str) {
        assert!(domnr >= 1, "material index out of range");
        if domnr as usize > self.materials.len() {
            self.materials.resize(domnr as usize, None);
        }
        self.materials[domnr as usize - 1] = Some(material.to_owned());
    }

    /// The maximal mesh size of domain `domnr`, -1 if none is set
    /// (`GetDomainMaxh`).
    pub fn domain_maxh(&self, domnr: i32) -> f64 {
        if domnr > 0 && self.maxh.len() >= domnr as usize {
            self.maxh[domnr as usize - 1]
        } else {
            -1.0
        }
    }

    /// Sets the maximal mesh size of domain `domnr` (`SetDomainMaxh`).
    ///
    /// # Panics
    ///
    /// If `domnr < 1`.
    pub fn set_domain_maxh(&mut self, domnr: i32, h: f64) {
        assert!(domnr >= 1, "material index out of range");
        if domnr as usize > self.maxh.len() {
            self.maxh.resize(domnr as usize, 1e99);
        }
        self.maxh[domnr as usize - 1] = h;
    }

    /// Whether domain `domnr` is meshed with quads (`GetDomainQuadMeshing`).
    pub fn domain_quad_meshing(&self, domnr: i32) -> bool {
        if self.quadmeshing.is_empty() {
            false
        } else {
            self.quadmeshing[domnr as usize - 1]
        }
    }

    /// Whether domain `domnr` is a tensor-product grid
    /// (`GetDomainTensorMeshing`).
    pub fn domain_tensor_meshing(&self, domnr: i32) -> bool {
        domnr >= 1 && self.tensormeshing.len() >= domnr as usize && self.tensormeshing[domnr as usize - 1]
    }

    /// The mesh layer of domain `domnr` (`GetDomainLayer`).
    pub fn domain_layer(&self, domnr: i32) -> i32 {
        if self.layer.is_empty() {
            1
        } else {
            self.layer[domnr as usize - 1]
        }
    }

    /// The name of boundary condition `bcnr` (`GetBCName`).
    pub fn bc_name(&self, bcnr: i32) -> &str {
        if bcnr >= 1 && self.bcnames.len() >= bcnr as usize {
            if let Some(n) = &self.bcnames[bcnr as usize - 1] {
                return n;
            }
        }
        "default"
    }

    /// Names boundary condition `bcnr` (`SetBCName`).
    ///
    /// # Panics
    ///
    /// If `bcnr < 1`.
    pub fn set_bc_name(&mut self, bcnr: i32, name: &str) {
        assert!(bcnr >= 1, "Illegal nr in SetBCName");
        if bcnr as usize > self.bcnames.len() {
            self.bcnames.resize(bcnr as usize, Some("default".to_owned()));
        }
        self.bcnames[bcnr as usize - 1] = Some(name.to_owned());
    }
}

impl SurfaceGeometry for SplineGeometry2d {
    fn normal(&self, _surfind: i32, _p: &Point3, _gi: Option<&PointGeomInfo>) -> Vec3 {
        Vec3::from([0.0, 0.0, 1.0])
    }

    fn project_point_gi(&self, _surfind: i32, p: &mut Point3, _gi: &mut PointGeomInfo) -> bool {
        p[2] = 0.0;
        true
    }

    /// `NetgenGeometry::ProjectPoint`: the geometry has no faces, so the
    /// point stays.
    fn project_point(&self, _surfind: i32, _p: &mut Point3) -> PointGeomInfo {
        PointGeomInfo::default()
    }

    fn point_between(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        _surfi: i32,
        _gi1: &PointGeomInfo,
        _gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        (*p1 + secpoint * (*p2 - *p1), PointGeomInfo { trignum: 1, ..PointGeomInfo::default() })
    }
}

impl RefinementGeometry for SplineGeometry2d {
    /// `PointBetweenEdge`: by the curve parameters `dist` of the end points,
    /// or, if both are 0 (meshes not made here), by projecting them onto
    /// lines and rational splines.
    fn point_between_edge(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        _surfi1: i32,
        _surfi2: i32,
        edgenr: i32,
        ap1: &EdgePointGeomInfo,
        ap2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo) {
        if edgenr < 1 || edgenr as usize > self.splines.len() {
            let gi =
                EdgePointGeomInfo { dist: ap1.dist + secpoint * (ap2.dist - ap1.dist), ..EdgePointGeomInfo::default() };
            return (*p1 + secpoint * (*p2 - *p1), gi);
        }
        let spline = &self.splines[edgenr as usize - 1].seg;
        let (t1, t2) = if ap1.dist == 0.0 && ap2.dist == 0.0 {
            let proj = |p: &Point3| spline.project(Point2::from([p[0], p[1]])).map_or(0.0, |(_, t)| t);
            (proj(p1), proj(p2))
        } else {
            (ap1.dist, ap2.dist)
        };
        let newdist = (1.0 - secpoint) * t1 + secpoint * t2;
        let p2d = spline.point(newdist);
        (Point3::from([p2d[0], p2d[1], 0.0]), EdgePointGeomInfo { dist: newdist, ..EdgePointGeomInfo::default() })
    }

    /// `SplineGeometry2d::GetTangent`: the curve's tangent at the
    /// parameter `dist`.
    ///
    /// # Panics
    ///
    /// For edges not from the geometry (upstream's base geometry throws).
    fn tangent(&self, _p: &Point3, _surfi1: i32, _surfi2: i32, egi: &EdgePointGeomInfo, edgenr: i32) -> Vec3 {
        assert!(edgenr >= 1 && edgenr as usize <= self.splines.len(), "Base geometry get tangent called");
        let t = self.splines[edgenr as usize - 1].seg.tangent(egi.dist);
        Vec3::new(t[0], t[1], 0.0)
    }

    /// `SplineGeometry2d::ProjectPointEdge`: onto lines and rational
    /// splines (other curves give the origin, like upstream), setting
    /// `dist`.
    fn project_point_edge(
        &self,
        _surfi1: i32,
        _surfi2: i32,
        p: &mut Point3,
        gi: Option<&mut EdgePointGeomInfo>,
        edgenr: i32,
    ) {
        let Some(gi) = gi else { return };
        if edgenr < 1 || edgenr as usize > self.splines.len() {
            return;
        }
        let spline = &self.splines[edgenr as usize - 1].seg;
        let (pp, t) = spline.project(Point2::from([p[0], p[1]])).unwrap_or((Point2::from([0.0, 0.0]), 0.0));
        p[0] = pp[0];
        p[1] = pp[1];
        gi.dist = t;
    }
}
