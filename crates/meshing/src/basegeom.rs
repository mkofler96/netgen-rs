//! The geometry interface and the generic meshing pipeline of
//! `basegeom.hpp` / `basegeom.cpp`: a geometry is a set of vertices, edges,
//! faces and solids, and `NetgenGeometry::GenerateMesh` meshes it step by
//! step: mesh size analysis, edge division, surface meshing face by face,
//! surface optimization, volume meshing and optimization.
//!
//! A geometry kernel (OpenCascade upstream, solidcore here later)
//! implements [`GeometryVertex`], [`GeometryEdge`] and [`GeometryFace`].
//!
//! Faces identified by a transformation (periodic boundaries and close
//! surfaces, [`crate::identify`]) are meshed once and mapped; faces
//! connecting close surfaces get quads. Not ported yet: mesh size files.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::{max2, min2, BBox, Box3d, Inverse, Point3, Vec3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::{
    EdgePointGeomInfo, EdgeRegion, Element0d, Element2d, FaceRegion, FaceRegionIndex, GeomType, Mesh, PointGeomInfo,
    PointIndex, PointType, Segment, SurfaceElementIndex, VertexRegionIndex,
};

use crate::geometry::SurfaceGeometry;
use crate::identify::{GeometryIdentifications, PointTree, ShapeIdentification};
use crate::improve2::optimize_surface;
use crate::meshfunc::{mesh_volume, optimize_volume};
use crate::meshing2::{Meshing2, Meshing2Result};
use crate::meshing3::Meshing3Result;
use crate::params::MeshingParameters;
use crate::surfacechart::{ParametricSurface, ProjectType, SurfaceChart};

/// Properties of a shape (`ShapeProperties`).
#[derive(Clone, Debug, PartialEq)]
pub struct ShapeProperties {
    /// Name.
    pub name: Option<String>,
    /// Colour (RGBA).
    pub col: Option<[f64; 4]>,
    /// Maximal mesh size.
    pub maxh: f64,
    /// Number of hp refinement levels.
    pub hpref: f64,
    /// Mesh layer.
    pub layer: i32,
    /// Prescribed edge division parameters (edges only).
    pub partition: Option<Vec<f64>>,
}

impl Default for ShapeProperties {
    fn default() -> Self {
        Self { name: None, col: None, maxh: 1e99, hpref: 0.0, layer: 1, partition: None }
    }
}

impl ShapeProperties {
    /// The name, `"default"` if unset (`GetName`).
    pub fn get_name(&self) -> &str {
        self.name.as_deref().unwrap_or("default")
    }
}

/// A geometry vertex (`GeometryVertex`).
pub trait GeometryVertex {
    /// The position (`GetPoint`).
    fn point(&self) -> Point3;
    /// Properties.
    fn properties(&self) -> &ShapeProperties;
    /// Properties, mutable (upstream's `GetProperties` on a shape).
    fn properties_mut(&mut self) -> &mut ShapeProperties;
}

/// A geometry edge, parametrized over `[0, 1]` (`GeometryEdge`).
pub trait GeometryEdge {
    /// Index of the start vertex in the geometry.
    fn start_vertex(&self) -> usize;
    /// Index of the end vertex in the geometry.
    fn end_vertex(&self) -> usize;
    /// Length (`GetLength`).
    fn length(&self) -> f64;
    /// A central point (`GetCenter`).
    fn center(&self) -> Point3;
    /// The point at parameter `t` (`GetPoint`).
    fn point(&self, t: f64) -> Point3;
    /// The parameter step from `t` keeping the chordal deviation below
    /// `sag` times the radius of curvature (`CalcStep`).
    fn calc_step(&self, t: f64, sag: f64) -> f64;
    /// Projects `p` onto the edge, setting the parameter in `gi`
    /// (`ProjectPoint`).
    fn project_point(&self, p: &mut Point3, gi: Option<&mut EdgePointGeomInfo>);
    /// The derivative at `t` (`GetTangent`).
    fn tangent(&self, t: f64) -> Vec3;
    /// Properties.
    fn properties(&self) -> &ShapeProperties;
    /// Properties, mutable (upstream's `GetProperties` on a shape).
    fn properties_mut(&mut self) -> &mut ShapeProperties;
    /// Domain on the left (2D geometries), -1 otherwise.
    fn domin(&self) -> i32 {
        -1
    }
    /// Domain on the right (2D geometries), -1 otherwise.
    fn domout(&self) -> i32 {
        -1
    }
    /// Is the edge shorter than `tol`? (`IsDegenerated`)
    fn is_degenerated(&self, tol: f64) -> bool {
        self.length() < tol
    }
    /// Is the edge collapsed to a point, like a pole edge
    /// (`BRep_Tool::Degenerated`)? Used by the OCC mesh-size analysis; never by
    /// default.
    fn degenerated(&self) -> bool {
        false
    }
    /// The curvature at `t` (`BRepLProp_CLProps::Curvature`), 0 where the
    /// tangent is undefined; for the OCC mesh-size analysis. 0 (straight) by
    /// default.
    fn curvature(&self, _t: f64) -> f64 {
        0.0
    }
    /// For a closed edge, puts the closing vertex (parameter 0 or 1) on the
    /// side of the other point (`GeometryEdge::AlignGeomInfo`).
    fn align_edge_geom_info(&self, gi1: &mut EdgePointGeomInfo, gi2: &mut EdgePointGeomInfo) {
        if self.start_vertex() != self.end_vertex() {
            return;
        }
        let eps = 1e-10;
        let v1 = gi1.dist < eps || gi1.dist > 1.0 - eps;
        let v2 = gi2.dist < eps || gi2.dist > 1.0 - eps;
        if v1 && v2 {
            gi1.dist = 0.0;
            gi2.dist = 1.0;
        } else if v1 {
            gi1.dist = if gi2.dist < 0.5 { 0.0 } else { 1.0 };
        } else if v2 {
            gi2.dist = if gi1.dist < 0.5 { 0.0 } else { 1.0 };
        }
    }
    /// The point at `secpoint` between two edge points
    /// (`GeometryEdge::PointBetween`): Newton steps from the interpolated
    /// parameter towards the interpolated point, kept within the two
    /// parameters, else a projection.
    fn point_between_edge(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        gi1: &EdgePointGeomInfo,
        gi2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo) {
        let (mut g1, mut g2) = (*gi1, *gi2);
        self.align_edge_geom_info(&mut g1, &mut g2);
        let mut newp = *p1 + secpoint * (*p2 - *p1);
        let mut newgi = *gi1;
        let t0 = g1.dist + secpoint * (g2.dist - g1.dist);
        let tmin = if g2.dist < g1.dist { g2.dist } else { g1.dist };
        let tmax = if g1.dist < g2.dist { g2.dist } else { g1.dist };
        let tol = 1e-8 * (tmax - tmin);
        let clamp = |t: f64| {
            if t < tmin {
                tmin
            } else if tmax < t {
                tmax
            } else {
                t
            }
        };
        let mut t = t0;
        let (mut converged, mut out) = (false, false);
        let mut it = 0;
        while it < 20 && !converged {
            it += 1;
            let d = self.tangent(t);
            let dd = d.length2();
            if dd == 0.0 {
                break;
            }
            let dt = (self.point(t) - newp) * d / dd;
            t -= dt;
            if !t.is_finite() {
                break;
            }
            if !(t >= tmin - tol && t <= tmax + tol) {
                if out {
                    break;
                }
                out = true;
                t = clamp(t);
                continue;
            }
            out = false;
            converged = dt.abs() < 1e-12;
        }
        if !converged {
            self.project_point(&mut newp, Some(&mut newgi));
            return (newp, newgi);
        }
        let t = clamp(t);
        newgi.dist = t;
        (self.point(t), newgi)
    }
}

/// A coarse triangulation of a face in its parameters, as OpenCascade's
/// `BRepMesh_IncrementalMesh` leaves it on the face (`Poly_Triangulation`
/// with its `UVNodes`); the OCC mesh-size analysis samples the face's
/// curvature on it.
#[derive(Clone, Debug, Default)]
pub struct UvTriangulation {
    /// Parameters of the nodes.
    pub uv: Vec<[f64; 2]>,
    /// Node indices of the triangles; a triangle across a seam has its
    /// parameters on one side.
    pub trigs: Vec<[usize; 3]>,
}

/// A geometry face (`GeometryFace`).
pub trait GeometryFace {
    /// Indices of its edges in the geometry (`edges`).
    fn edges(&self) -> &[usize];
    /// A central point (`GetCenter`).
    fn center(&self) -> Point3;
    /// Number of boundary loops (`GetNBoundaries`).
    fn n_boundaries(&self) -> usize;
    /// The boundary as oriented mesh segments with the face parameters of
    /// their end points (`GetBoundary`); the face lies on the left with
    /// respect to its normal.
    fn boundary(&self, mesh: &Mesh) -> Vec<Segment>;
    /// [`GeometryFace::boundary`], with the mesh's segments on edge number
    /// `e` (in mesh order) from `segments_of_edge(e)` instead of a scan of
    /// all segments.
    fn boundary_with(&self, mesh: &Mesh, segments_of_edge: &dyn Fn(i32) -> Vec<Segment>) -> Vec<Segment> {
        let _ = segments_of_edge;
        self.boundary(mesh)
    }
    /// Projects `p` onto the face (`Project`).
    fn project(&self, p: &mut Point3) -> PointGeomInfo;
    /// Projects `p` starting from the parameters in `gi` (`ProjectPointGI`).
    fn project_point_gi(&self, p: &mut Point3, gi: &mut PointGeomInfo) -> bool;
    /// The point at the parameters of `gi` (`GetPoint`).
    fn point(&self, gi: &PointGeomInfo) -> Point3;
    /// Bounding box (`GetBoundingBox`).
    fn bounding_box(&self) -> BBox<3>;
    /// Maximal curvature at `gi` (`GetCurvature`).
    fn curvature(&self, gi: &PointGeomInfo) -> f64;
    /// Restricts the mesh size by the face's curvature (`RestrictH`).
    fn restrict_h(&self, mesh: &mut Mesh, mp: &MeshingParameters);
    /// Unit normal (`GetNormal`).
    fn normal(&self, p: &Point3, gi: Option<&PointGeomInfo>) -> Vec3;
    /// Properties.
    fn properties(&self) -> &ShapeProperties;
    /// Properties, mutable (upstream's `GetProperties` on a shape).
    fn properties_mut(&mut self) -> &mut ShapeProperties;
    /// Domain on the normal's back side (0-based, -1 for none).
    fn domin(&self) -> i32;
    /// Domain on the normal's side (0-based, -1 for none).
    fn domout(&self) -> i32;

    /// The face as a parametrized surface, for meshing in its parameters
    /// (OCC-style face meshing); `None` for the generic tangent-plane
    /// meshing only.
    fn parametric(&self) -> Option<&dyn ParametricSurface> {
        None
    }

    /// The face's surface area, for capping its meshing at twice that
    /// (`BRepGProp::SurfaceProperties` before `Meshing2::SetMaxArea`):
    /// a face whose front cannot close then gives up instead of meshing on.
    /// `None` (no cap) by default.
    fn area(&self) -> Option<f64> {
        None
    }

    /// The face's coarse triangulation in its parameters, for the OCC
    /// mesh-size analysis; `None` (no curvature restriction) by default.
    fn uv_triangulation(&self) -> Option<&UvTriangulation> {
        None
    }

    /// The larger absolute principal curvature at (u, v), `None` where it
    /// is undefined (`BRepLProp_SLProps::IsCurvatureDefined`); for the OCC
    /// mesh-size analysis. [`GeometryFace::curvature`] by default.
    fn curvature_uv(&self, u: f64, v: f64) -> Option<f64> {
        Some(self.curvature(&PointGeomInfo { trignum: 0, u, v }))
    }

    /// Aligns the parameters of two points across a seam or pole
    /// (`AlignGeomInfo`); nothing by default.
    fn align_geom_info(&self, _gi1: &mut PointGeomInfo, _gi2: &mut PointGeomInfo) {}

    /// The point at `secpoint` between two face points (`PointBetween`).
    fn point_between(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        let mut newp = *p1 + secpoint * (*p2 - *p1);
        let (mut g1, mut g2) = (*gi1, *gi2);
        self.align_geom_info(&mut g1, &mut g2);
        let mut newgi = PointGeomInfo {
            trignum: gi1.trignum,
            u: g1.u + secpoint * (g2.u - g1.u),
            v: g1.v + secpoint * (g2.v - g1.v),
        };
        if !self.project_point_gi(&mut newp, &mut newgi) {
            newgi = self.project(&mut newp);
        }
        (newp, newgi)
    }
}

/// Restricts the mesh size in the parameter triangle `gi0 gi1 gi2` of
/// `face` to its curvature, refining recursively (`RestrictHTrig`); a
/// helper for [`GeometryFace::restrict_h`] implementations.
#[allow(clippy::too_many_arguments)]
pub fn restrict_h_trig(
    face: &dyn GeometryFace,
    mesh: &mut Mesh,
    gi0: &PointGeomInfo,
    gi1: &PointGeomInfo,
    gi2: &PointGeomInfo,
    mp: &MeshingParameters,
    depth: i32,
    h: f64,
) {
    let mut h = h;
    let p0 = face.point(gi0);
    let p1 = face.point(gi1);
    let p2 = face.point(gi2);
    let mut longest = (p0 - p1).length();
    let mut cutedge = 2;
    let len = (p0 - p2).length();
    if len > longest {
        longest = len;
        cutedge = 1;
    }
    let len = (p1 - p2).length();
    if len > longest {
        longest = len;
        cutedge = 0;
    }
    let gi_mid = PointGeomInfo { trignum: 0, u: (gi0.u + gi1.u + gi2.u) / 3.0, v: (gi0.v + gi1.v + gi2.v) / 3.0 };

    if depth % 3 == 0 {
        let mut curvature: f64 = 0.0;
        for c in [face.curvature(&gi_mid), face.curvature(gi0), face.curvature(gi1), face.curvature(gi2)] {
            if curvature < c {
                curvature = c;
            }
        }
        if curvature < 1e-3 {
            return;
        }
        let kappa = curvature * mp.curvaturesafety;
        h = if mp.maxh * kappa < 1.0 { mp.maxh } else { 1.0 / kappa };
        if h < 1e-4 * longest {
            return;
        }
    }

    if h < longest && depth < 10 {
        let mid = |a: &PointGeomInfo, b: &PointGeomInfo| PointGeomInfo {
            trignum: 0,
            u: 0.5 * (a.u + b.u),
            v: 0.5 * (a.v + b.v),
        };
        match cutedge {
            0 => {
                let gi_m = mid(gi1, gi2);
                restrict_h_trig(face, mesh, &gi_m, gi2, gi0, mp, depth + 1, h);
                restrict_h_trig(face, mesh, &gi_m, gi0, gi1, mp, depth + 1, h);
            }
            1 => {
                let gi_m = mid(gi0, gi2);
                restrict_h_trig(face, mesh, &gi_m, gi1, gi2, mp, depth + 1, h);
                restrict_h_trig(face, mesh, &gi_m, gi0, gi1, mp, depth + 1, h);
            }
            _ => {
                let gi_m = mid(gi0, gi1);
                restrict_h_trig(face, mesh, &gi_m, gi1, gi2, mp, depth + 1, h);
                restrict_h_trig(face, mesh, &gi_m, gi2, gi0, mp, depth + 1, h);
            }
        }
    } else {
        let pmid = face.point(&gi_mid);
        for p in [p0, p1, p2, pmid] {
            mesh.restrict_local_h(p, h, 1);
        }
    }
}

/// Divides an edge by the mesh size (`GeometryEdge::Divide`): returns the
/// inner points and the parameters including 0 and 1.
pub fn divide_edge(edge: &dyn GeometryEdge, mp: &MeshingParameters, mesh: &Mesh) -> (Vec<Point3>, Vec<f64>) {
    if let Some(partition) = &edge.properties().partition {
        let mut params = vec![0.0; partition.len() + 2];
        let mut points = Vec::with_capacity(partition.len());
        params[partition.len() + 1] = 1.0;
        for (i, &t) in partition.iter().enumerate() {
            params[i + 1] = t;
            points.push(edge.point(t));
        }
        return (points, params);
    }

    let layer = edge.properties().layer.max(0) as usize;
    let safety = 0.5 * (1.0 - mp.grading);
    let mut lam = 0.0;
    let mut p = edge.point(0.0);
    let mut old_p = p;
    let mut hvalue: Vec<f64> = vec![0.0];
    let mut fine_params: Vec<f64> = Vec::new();
    while lam < 1.0 && hvalue.len() < 20000 {
        fine_params.push(lam);
        let h = mesh.get_h(old_p, layer);
        let tanlen = edge.tangent(lam).length();
        let mut step = if tanlen > 0.0 { safety * h / tanlen } else { 1.0 - lam };
        lam = min2(lam + step, 1.0);
        p = edge.point(lam);
        let mut cnt = 0;
        while (p - old_p).length() > h && lam > *fine_params.last().unwrap_or_else(|| unreachable!()) && cnt < 30 {
            step *= 0.5;
            lam = min2(fine_params.last().unwrap_or_else(|| unreachable!()) + step, 1.0);
            p = edge.point(lam);
            cnt += 1;
        }
        let last = *hvalue.last().unwrap_or_else(|| unreachable!());
        hvalue.push(last + 1.0 / h * (p - old_p).length());
        old_p = p;
    }
    fine_params.push(1.0);

    let htotal = *hvalue.last().unwrap_or_else(|| unreachable!());
    let nsubedges = max2(1.0, (htotal + 0.5).floor()) as usize;
    let mut points = vec![Point3::default(); nsubedges - 1];
    let mut params = vec![0.0; nsubedges + 1];
    let mut i1 = 0;
    for i in 1..nsubedges {
        let h_target = i as f64 * htotal / nsubedges as f64;
        while i1 < hvalue.len() && hvalue[i1] < h_target {
            i1 += 1;
        }
        if i1 == hvalue.len() {
            points.truncate(i - 1);
            params.truncate(i + 1);
            break;
        }
        let lam0 = fine_params[i1 - 1];
        let lam1 = fine_params[i1];
        let h0 = hvalue[i1 - 1];
        let h1 = hvalue[i1];
        let fac = (h_target - h0) / (h1 - h0);
        params[i] = lam0 + fac * (lam1 - lam0);
        points[i - 1] = edge.point(params[i]);
    }
    params[0] = 0.0;
    params[nsubedges] = 1.0;
    if params[nsubedges] <= params[nsubedges - 1] {
        points.truncate(nsubedges - 2);
        params.truncate(nsubedges);
        params[nsubedges - 1] = 1.0;
    }
    (points, params)
}

/// How faces are meshed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FaceMeshing {
    /// `NetgenGeometry::MeshFace`: local tangent planes.
    #[default]
    Generic,
    /// `OCCGeometry::MeshFace`: faces with a [`GeometryFace::parametric`]
    /// surface in their parameters (in tangent planes if that fails), with
    /// bent edges split; `OCCGeometry::BentEdgeAngle` for the surface
    /// optimizer; and `OCCSetLocalMeshSize` for the mesh size.
    Occ,
}

/// A geometry (`NetgenGeometry`).
pub struct NetgenGeometry {
    /// Vertices.
    pub vertices: Vec<Box<dyn GeometryVertex>>,
    /// Edges.
    pub edges: Vec<Box<dyn GeometryEdge>>,
    /// Faces.
    pub faces: Vec<Box<dyn GeometryFace>>,
    /// Solids (their properties).
    pub solids: Vec<ShapeProperties>,
    /// Bounding box.
    pub bounding_box: BBox<3>,
    /// How faces are meshed.
    pub face_meshing: FaceMeshing,
    /// The shapes' identifications (periodic faces), with their primaries;
    /// see [`NetgenGeometry::identify_faces`].
    pub identifications: GeometryIdentifications,
    /// The spatial dimension (`dimension`): 3 for solids, 2 for planar
    /// geometries whose faces are the domains (with 2D boundary layers),
    /// 1 for edges only.
    pub dimension: i32,
    /// The geometry type the mesh gets (`GetGeomType`): with
    /// [`GeomType::OCC`] its surface elements are saved with parameters and
    /// close surfaces are filled with prisms (`FillCloseSurface`).
    pub geomtype: GeomType,
}

impl SurfaceGeometry for NetgenGeometry {
    fn bent_edge_angle(&self, mp: &MeshingParameters) -> f64 {
        match self.face_meshing {
            FaceMeshing::Generic => 0.0,
            FaceMeshing::Occ => {
                if mp.curvaturesafety <= 0.0 {
                    return 0.0;
                }
                let third = std::f64::consts::PI / 3.0;
                let a = if 1.0 / mp.curvaturesafety > third { 1.0 / mp.curvaturesafety } else { third };
                if a < 0.5 * std::f64::consts::PI {
                    a
                } else {
                    0.5 * std::f64::consts::PI
                }
            }
        }
    }
    fn normal(&self, surfind: i32, p: &Point3, gi: Option<&PointGeomInfo>) -> Vec3 {
        match self.face(surfind) {
            Some(f) => f.normal(p, gi),
            None => Vec3::splat(0.0),
        }
    }
    fn project_point_gi(&self, surfind: i32, p: &mut Point3, gi: &mut PointGeomInfo) -> bool {
        self.face(surfind).is_some_and(|f| f.project_point_gi(p, gi))
    }
    fn project_point(&self, surfind: i32, p: &mut Point3) -> PointGeomInfo {
        match self.face(surfind) {
            Some(f) => f.project(p),
            None => PointGeomInfo::default(),
        }
    }
    fn point_between(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        surfi: i32,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        match self.face(surfi) {
            Some(f) => f.point_between(p1, p2, secpoint, gi1, gi2),
            None => (*p1 + secpoint * (*p2 - *p1), PointGeomInfo::default()),
        }
    }
}

/// `Line` of `Analyse`'s close-edge detection.
#[derive(Clone, Copy)]
pub(crate) struct Line {
    pub(crate) p0: Point3,
    pub(crate) p1: Point3,
}

impl Line {
    fn length(&self) -> f64 {
        (self.p1 - self.p0).length()
    }
    pub(crate) fn dist(&self, other: &Line) -> f64 {
        let n: Vec3 = self.p1 - self.p0;
        let q: Vec3 = other.p1 - other.p0;
        let nq = n * q;
        let p = self.p0 + 0.5 * n;
        let lambda = (p - other.p0) * n / (nq + 1e-10);
        if (0.0..=1.0).contains(&lambda) {
            return ((p - other.p0) - lambda * q).length();
        }
        1e99
    }
}

/// The mesh's segments by edge number and by point, for the faces of one
/// surface meshing run: each face scanning all segments costs quadratic
/// time. Rebuilt when the segments may have changed their numbers or
/// points (a different count, or [`SegmentTables::invalidate`] after
/// `compress`).
#[derive(Default)]
pub struct SegmentTables {
    built: bool,
    nseg: usize,
    by_edge: HashMap<i32, Vec<usize>>,
    by_point: Vec<Vec<usize>>,
}

impl SegmentTables {
    /// Builds the tables again if they may be stale.
    pub fn refresh(&mut self, mesh: &Mesh) {
        if self.built && self.nseg == mesh.segments().len() {
            return;
        }
        self.by_edge.clear();
        self.by_point.clear();
        self.by_point.resize(mesh.points().len(), Vec::new());
        for (i, s) in mesh.segments().iter().enumerate() {
            if let Some(ed) = mesh.edge_descriptor(s.index()) {
                self.by_edge.entry(ed.edgenr()).or_default().push(i);
            }
            for j in 0..2 {
                if let Some(row) = s[j].idx().and_then(|p| self.by_point.get_mut(p)) {
                    row.push(i);
                }
            }
        }
        self.nseg = mesh.segments().len();
        self.built = true;
    }
    /// Marks the tables stale (after the points were renumbered).
    pub fn invalidate(&mut self) {
        self.built = false;
    }
    /// The segments on edge number `e`, in mesh order.
    fn of_edge(&self, mesh: &Mesh, e: i32) -> Vec<Segment> {
        self.by_edge.get(&e).map_or_else(Vec::new, |row| row.iter().map(|&i| mesh.segments()[i]).collect())
    }
    /// The numbers of the segments at point `p`.
    fn at_point(&self, p: usize) -> &[usize] {
        self.by_point.get(p).map_or(&[], Vec::as_slice)
    }
}

impl NetgenGeometry {
    /// Face `surfind` (1-based), if it exists.
    fn face(&self, surfind: i32) -> Option<&dyn GeometryFace> {
        if surfind > 0 && surfind as usize <= self.faces.len() {
            Some(self.faces[surfind as usize - 1].as_ref())
        } else {
            None
        }
    }

    /// The vertices on face `face` that are not on its boundary
    /// (`GetFaceVertices`); none for the base class.
    pub fn face_vertices(&self, _face: usize) -> Vec<usize> {
        Vec::new()
    }

    /// Sets up the mesh size (`Analyse`): global and minimal size, the size
    /// tree over the bounding box, restricted along the edges and by the
    /// faces' curvature, and near close edges.
    ///
    /// With [`FaceMeshing::Occ`] it is `OCCGeometry::Analyse` instead
    /// ([`NetgenGeometry::occ_set_local_mesh_size`]).
    pub fn analyse(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
        if self.face_meshing == FaceMeshing::Occ {
            self.occ_set_local_mesh_size(mesh, mp);
            for mspnt in &mp.meshsize_points {
                mesh.restrict_local_h(mspnt.pnt, mspnt.h, mspnt.layer);
            }
            return;
        }
        mesh.set_global_h(mp.maxh);
        mesh.set_minimal_h(mp.minh);
        let bb = &self.bounding_box;
        mesh.set_local_h_box(*bb.pmin(), *bb.pmax(), mp.grading, 1);

        let mincurvelength = 1e-3 * bb.diam();
        if mp.uselocalh {
            let eps = 1e-10 * bb.diam();
            for edge in &self.edges {
                let length = edge.length();
                if length < mincurvelength {
                    continue;
                }
                const NPTS: i32 = 20;
                for i in 0..=NPTS {
                    mesh.restrict_local_h(edge.point(f64::from(i) / f64::from(NPTS)), length / mp.segmentsperedge, 1);
                }
                let mut t = 0.0;
                let mut p_old = edge.point(t);
                while t < 1.0 - eps {
                    t += edge.calc_step(t, 1.0 / mp.curvaturesafety);
                    if t < 1.0 {
                        let p = edge.point(t);
                        let dist = (p - p_old).length();
                        mesh.restrict_local_h(p, dist, 1);
                        p_old = p;
                    }
                }
            }
            for face in &self.faces {
                face.restrict_h(mesh, mp);
            }

            if let Some(closeedgefac) = mp.closeedgefac {
                const SECTIONS: i32 = 100;
                let mut lines: Vec<Line> = Vec::new();
                let mut searchtree: BoxTree<3, usize> = BoxTree::new(bb.pmin(), bb.pmax());
                for edge in &self.edges {
                    if edge.length() < eps {
                        continue;
                    }
                    let mut p_old = edge.point(0.0);
                    let mut t_old = edge.tangent(0.0);
                    t_old.normalize();
                    for i in 1..=SECTIONS {
                        let t = f64::from(i) / f64::from(SECTIONS);
                        let p_new = edge.point(t);
                        let mut t_new = edge.tangent(t);
                        t_new.normalize();
                        let cosalpha = (t_old * t_new).abs();
                        if i == SECTIONS || cosalpha < 0.984_807_753_012_208_1 {
                            lines.push(Line { p0: p_old, p1: p_new });
                            let mut b = Box3d::from_point(&p_old);
                            b.add_point(&p_new);
                            searchtree.insert(&b.pmin(), &b.pmax(), lines.len() - 1);
                            p_old = p_new;
                            t_old = t_new;
                        }
                    }
                }
                for i in 0..lines.len() {
                    let line = lines[i];
                    if line.length() < eps {
                        continue;
                    }
                    let mut b = BBox::<3>::from_point(line.p0);
                    b.add(&line.p1);
                    b.increase(line.length());
                    let mut mindist = 1e99;
                    for num in searchtree.get_intersecting(b.pmin(), b.pmax()) {
                        if i == num {
                            continue;
                        }
                        let other = &lines[num];
                        if (line.p0 - other.p0).length2() < eps
                            || (line.p0 - other.p1).length2() < eps
                            || (line.p1 - other.p0).length2() < eps
                            || (line.p1 - other.p1).length2() < eps
                        {
                            continue;
                        }
                        mindist = min2(mindist, line.dist(other));
                    }
                    if mindist == 1e99 {
                        continue;
                    }
                    mindist /= closeedgefac + 1e-10;
                    if mindist < 1e-3 * bb.diam() {
                        mindist = 1e-3 * bb.diam();
                    }
                    mesh.restrict_local_h_line(line.p0, line.p1, mindist, 1);
                }
            }
        }
        for mspnt in &mp.meshsize_points {
            mesh.restrict_local_h(mspnt.pnt, mspnt.h, mspnt.layer);
        }
    }

    /// Meshes the vertices and edges (`FindEdges`): a fixed point per
    /// vertex, then every edge divided by the mesh size into segments with
    /// their edge parameters.
    pub fn find_edges(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
        let ids = &self.identifications;
        let mut tree = PointTree::new(self.bounding_box);
        let mut vert2meshpt = vec![PointIndex::INVALID; self.vertices.len()];
        for (nr, vert) in self.vertices.iter().enumerate() {
            let props = vert.properties();
            let pi = mesh.add_point_with(vert.point(), props.layer, PointType::Inner);
            vert2meshpt[nr] = pi;
            let p = mesh.point_mut(pi).unwrap_or_else(|| unreachable!());
            p.set_singularity(props.hpref);
            p.set_typ(PointType::Fixed);
            let mut el = Element0d::new(pi, VertexRegionIndex::from_nr1(pi.nr1()));
            el.name = props.get_name().to_owned();
            mesh.set_cd3_name(pi.nr1(), &el.name);
            mesh.pointelements.push(el);
        }
        for v in 0..self.vertices.len() {
            for ident in ids.vertices.of(v) {
                mesh.identifications_mut().add_named(
                    vert2meshpt[ident.from],
                    vert2meshpt[ident.to],
                    &ident.name,
                    ident.typ,
                );
            }
        }

        let mut edge_first_face = vec![-1i32; self.edges.len()];
        for (k, face) in self.faces.iter().enumerate() {
            for &e in face.edges() {
                if edge_first_face[e] < 0 {
                    edge_first_face[e] = k as i32 + 1;
                }
            }
        }

        let mut all_pnums: Vec<Vec<PointIndex>> = vec![Vec::new(); self.edges.len()];
        for (edgenr, edge) in self.edges.iter().enumerate() {
            let startp = vert2meshpt[edge.start_vertex()];
            let endp = vert2meshpt[edge.end_vertex()];
            if edge.is_degenerated(1e-10) {
                continue;
            }
            let (edge_points, params) = if ids.edges.primary(edgenr) == edgenr {
                // start and end vertex identified as close surfaces: one
                // segment
                let (v0, v1) = (edge.start_vertex(), edge.end_vertex());
                let is_identified_edge = ids.vertices.of(v0).iter().any(|ident| {
                    let other = if ident.from == v0 { ident.to } else { ident.from };
                    other == v1 && ident.typ == IdType::CLOSESURFACES
                });
                if is_identified_edge {
                    (Vec::new(), vec![0.0, 1.0])
                } else {
                    divide_edge(edge.as_ref(), mp, mesh)
                }
            } else {
                // the primary's points, mapped and projected
                let pnums_primary = &all_pnums[ids.edges.primary(edgenr)];
                let trafo = ids.edges.primary_to_me(edgenr);
                let np = pnums_primary.len();
                let mut edge_points = Vec::with_capacity(np - 2);
                let mut edge_params = Vec::with_capacity(np - 2);
                for &pi in &pnums_primary[1..np - 1] {
                    let mut p = *mesh.points()[pi.idx().expect("invalid point")].point();
                    if let Some(t) = &trafo {
                        p = t.apply(&p);
                    }
                    let mut gi = EdgePointGeomInfo::default();
                    edge.project_point(&mut p, Some(&mut gi));
                    edge_points.push(p);
                    edge_params.push(gi.dist);
                }
                let mut params = vec![0.0; edge_params.len() + 2];
                params[1..edge_params.len() + 1].copy_from_slice(&edge_params);
                let n = params.len();
                if edge_params.len() > 1 {
                    // closed edges: the inner points give the orientation
                    if edge_params[1] < edge_params[0] {
                        params[0] = 1.0;
                        params[n - 1] = 0.0;
                    } else {
                        params[n - 1] = 1.0;
                        params[0] = 0.0;
                    }
                } else {
                    for i in [0, np - 1] {
                        let mut p = *mesh.points()[pnums_primary[i].idx().expect("invalid point")].point();
                        if let Some(t) = &trafo {
                            p = t.apply(&p);
                        }
                        let mut gi = EdgePointGeomInfo::default();
                        edge.project_point(&mut p, Some(&mut gi));
                        params[i] = gi.dist;
                    }
                }
                (edge_points, params)
            };
            let is_reversed = params[params.len() - 1] < params[0];
            let mut pnums = Vec::with_capacity(edge_points.len() + 2);
            pnums.push(if is_reversed { endp } else { startp });
            for p in &edge_points {
                let pi = mesh.add_point_with(*p, edge.properties().layer, PointType::Inner);
                if !ids.edges.of(edgenr).is_empty() {
                    tree.insert(*mesh.points()[pi.idx().expect("invalid point")].point(), pi, edgenr as i32);
                }
                pnums.push(pi);
            }
            pnums.push(if is_reversed { startp } else { endp });

            let props = edge.properties();
            let mut ed = EdgeRegion::default();
            ed.set_edgenr(edgenr as i32 + 1);
            ed.name.set(Some(props.get_name().to_owned()));
            ed.set_sing_edge_left(props.hpref);
            ed.set_sing_edge_right(props.hpref);
            let fdi = if edge_first_face[edgenr] > 0 { edge_first_face[edgenr] } else { edgenr as i32 + 1 };
            ed.set_surfnr(0, edge.domin() + 1);
            ed.set_surfnr(1, edge.domout() + 1);
            ed.set_domain_in(edge.domin() + 1);
            ed.set_domain_out(edge.domout() + 1);
            ed.set_index(FaceRegionIndex::from_nr1(fdi));
            let edsi = mesh.add_edge_descriptor(ed);
            for i in 0..pnums.len() - 1 {
                let mut seg = Segment::new(pnums[i], pnums[i + 1]);
                seg.set_index(edsi);
                seg.epgeominfo_mut(0).dist = params[i];
                seg.epgeominfo_mut(1).dist = params[i + 1];
                mesh.add_segment(seg);
            }
            let name = props.get_name();
            let name = if name.is_empty() { "default" } else { name };
            mesh.edge_descriptor_mut(edsi).unwrap_or_else(|| unreachable!()).name.set(Some(name.to_owned()));
            all_pnums[edgenr] = pnums;
        }

        // identify the points on identified edges (the vertices already are)
        for e in 0..self.edges.len() {
            for ident in ids.edges.of(e) {
                if ident.from != e {
                    continue;
                }
                let pnums = &all_pnums[e];
                if pnums.len() < 2 {
                    continue;
                }
                for &pi in &pnums[1..pnums.len() - 1] {
                    let p = *mesh.points()[pi.idx().expect("invalid point")].point();
                    let p_other = match &ident.trafo {
                        Some(t) => t.apply(&p),
                        None => {
                            let mut q = p;
                            self.edges[ident.to].project_point(&mut q, None);
                            q
                        }
                    };
                    let pi_other = tree.find(p_other, ident.to as i32);
                    mesh.identifications_mut().add_named(pi, pi_other, &ident.name, ident.typ);
                }
            }
        }
        mesh.calc_surfaces_of_node();
    }

    /// Meshes face `k` (0-based) from its boundary (`MeshFace`); returns
    /// whether that failed.
    pub fn mesh_face(
        &self,
        mesh: &mut Mesh,
        mp: &MeshingParameters,
        k: usize,
        glob2loc: &mut [i32],
        segtab: &mut SegmentTables,
    ) -> bool {
        let face = self.faces[k].as_ref();
        let mut bb = face.bounding_box();
        bb.increase(bb.diam() / 10.0);
        let mut meshing = Meshing2::new(self, mp, &Box3d::from_points(bb.pmin(), bb.pmax()));
        glob2loc.fill(0);
        let mut cntp = 0;
        segtab.refresh(mesh);
        let segments = face.boundary_with(mesh, &|e| segtab.of_edge(mesh, e));
        for seg in &segments {
            for j in 0..2 {
                let pi = seg[j];
                let g = pi.idx().expect("invalid point");
                if glob2loc[g] == 0 {
                    meshing.add_point(*mesh.points()[g].point(), pi, None, true);
                    cntp += 1;
                    glob2loc[g] = cntp;
                }
            }
        }
        for v in self.face_vertices(k) {
            let pi = PointIndex::from_usize(v);
            if glob2loc[v] == 0 {
                let mut p = *mesh.points()[v].point();
                let gi = face.project(&mut p);
                let mut mgi = crate::adfront2::MultiPointGeomInfo::default();
                mgi.add(&gi);
                meshing.add_point(*mesh.points()[v].point(), pi, Some(&mgi), true);
                cntp += 1;
                glob2loc[v] = cntp;
            }
        }
        for seg in &segments {
            let gi = |j: usize| PointGeomInfo { trignum: k as i32 + 1, u: seg.geominfo(j).u, v: seg.geominfo(j).v };
            meshing.add_boundary_element(seg[0], seg[1], &gi(0), &gi(1));
        }
        let noldsurfels = mesh.surface_elements().len();
        let layer = face.properties().layer.max(0) as usize;
        let res = meshing.generate_mesh(mesh, mp, mp.maxh, k as i32 + 1, layer);
        for i in noldsurfels..mesh.surface_elements().len() {
            let el = mesh.surface_element_mut(SurfaceElementIndex::from_usize(i)).unwrap_or_else(|| unreachable!());
            el.set_index(FaceRegionIndex::from_usize(k));
        }
        res != Meshing2Result::Ok
    }

    /// Meshes face `k` (0-based) in its parameters or tangent planes
    /// (`OCCMeshFace`); returns whether that failed. A parameter-space mesh
    /// with folded triangles fails too; with `delete_on_failure` the
    /// elements of a failed attempt are removed again (with `Compress`).
    ///
    /// # Panics
    ///
    /// If the face has no [`GeometryFace::parametric`] surface.
    pub fn mesh_face_occ(
        &self,
        mesh: &mut Mesh,
        mp: &MeshingParameters,
        k: usize,
        glob2loc: &mut [i32],
        projecttype: ProjectType,
        delete_on_failure: bool,
        segtab: &mut SegmentTables,
    ) -> bool {
        let face = self.faces[k].as_ref();
        let surf = face.parametric().expect("OCC face meshing needs a parametric face");
        let oldnf = mesh.surface_elements().len();
        let bb = &self.bounding_box;
        let chart = SurfaceChart::new(surf, projecttype);
        let mut meshing = Meshing2::with_chart(Box::new(chart), mp, &Box3d::from_points(bb.pmin(), bb.pmax()));
        segtab.refresh(mesh);
        let segments = face.boundary_with(mesh, &|e| segtab.of_edge(mesh, e));
        let k1 = k as i32 + 1;
        let segment_gi =
            |seg: &Segment, j: usize| PointGeomInfo { trignum: k1, u: seg.geominfo(j).u, v: seg.geominfo(j).v };

        match projecttype {
            ProjectType::PlaneSpace => {
                let mut cntp = 0;
                glob2loc.fill(0);
                for seg in &segments {
                    for j in 0..2 {
                        let g = seg[j].idx().expect("invalid point");
                        if glob2loc[g] == 0 {
                            meshing.add_point(*mesh.points()[g].point(), seg[j], None, true);
                            cntp += 1;
                            glob2loc[g] = cntp;
                        }
                    }
                }
                for v in self.face_vertices(k) {
                    if glob2loc[v] == 0 {
                        let mut p = *mesh.points()[v].point();
                        let gi = face.project(&mut p);
                        let mut mgi = crate::adfront2::MultiPointGeomInfo::default();
                        mgi.add(&gi);
                        meshing.add_point(*mesh.points()[v].point(), PointIndex::from_usize(v), Some(&mgi), true);
                        cntp += 1;
                        glob2loc[v] = cntp;
                    }
                }
                for seg in &segments {
                    meshing.add_boundary_element(seg[0], seg[1], &segment_gi(seg, 0), &segment_gi(seg, 1));
                }
            }
            ProjectType::ParameterSpace => {
                glob2loc.fill(0);
                let mut uv_box = BBox::<2>::empty();
                for seg in &segments {
                    for i in 0..2 {
                        uv_box.add(&netgen_gprim::Point2::new(seg.geominfo(i).u, seg.geominfo(i).v));
                    }
                }
                let mut uv_tree: BoxTree<2, i32> = BoxTree::new(uv_box.pmin(), uv_box.pmax());
                let mut tol = 1e99;
                for seg in &segments {
                    let p1 = netgen_gprim::Point2::new(seg.geominfo(0).u, seg.geominfo(0).v);
                    let p2 = netgen_gprim::Point2::new(seg.geominfo(1).u, seg.geominfo(1).v);
                    tol = min2(tol, netgen_gprim::dist(&p1, &p2));
                }
                if debug_faces() {
                    eprintln!(
                        "face {}: {} segments, uv box {:?}..{:?}, min uv segment {:e}, surface uv {:?}",
                        k + 1,
                        segments.len(),
                        uv_box.pmin(),
                        uv_box.pmax(),
                        tol,
                        surf.uv_bounds()
                    );
                }
                uv_tree.set_tolerance(0.9 * tol);
                // front points that start a different number of lines than
                // end there: the loop is open in the parameters (a pole or
                // apex without a degenerate edge, as upstream skips them), the
                // front could never close: plane space instead
                let mut degree: std::collections::HashMap<i32, i32> = std::collections::HashMap::new();
                for seg in &segments {
                    let gi = [segment_gi(seg, 0), segment_gi(seg, 1)];
                    let mut locpnum = [crate::index::Front2PointIndex::INVALID; 2];
                    for j in 0..2 {
                        let uv = netgen_gprim::Point2::new(gi[j].u, gi[j].v);
                        let mut found = false;
                        for fp in uv_tree.get_intersecting(&uv, &uv) {
                            let f = crate::index::Front2PointIndex::from_nr1(fp);
                            if meshing.global_index(f) == seg[j] {
                                locpnum[j] = f;
                                found = true;
                            }
                        }
                        if !found {
                            let g = seg[j].idx().expect("invalid point");
                            locpnum[j] = meshing.add_point(*mesh.points()[g].point(), seg[j], None, true);
                            glob2loc[g] = locpnum[j].nr1();
                            uv_tree.insert(&uv, &uv, locpnum[j].nr1());
                        }
                    }
                    meshing.add_boundary_element_front(locpnum[0], locpnum[1], &gi[0], &gi[1]);
                    *degree.entry(locpnum[0].nr1()).or_default() += 1;
                    *degree.entry(locpnum[1].nr1()).or_default() -= 1;
                }
                if degree.values().any(|&d| d != 0) {
                    if debug_faces() {
                        eprintln!("face {}: boundary open in parameter space", k + 1);
                    }
                    return true;
                }
                for v in self.face_vertices(k) {
                    if glob2loc[v] == 0 {
                        let mut p = *mesh.points()[v].point();
                        let gi = face.project(&mut p);
                        let mut mgi = crate::adfront2::MultiPointGeomInfo::default();
                        mgi.add(&gi);
                        let f =
                            meshing.add_point(*mesh.points()[v].point(), PointIndex::from_usize(v), Some(&mgi), true);
                        glob2loc[v] = f.nr1();
                        let uv = netgen_gprim::Point2::new(gi.u, gi.v);
                        uv_tree.insert(&uv, &uv, glob2loc[v]);
                    }
                }
            }
        }

        let props = face.properties();
        let maxh = min2(mp.maxh, props.maxh);
        let noldsurfel = mesh.surface_elements().len();
        let layer = props.layer.max(0) as usize;
        if let Some(area) = face.area() {
            meshing.set_max_area(2.0 * area);
        }
        meshing.limit_front_growth(true);
        let mp_without_overlap = MeshingParameters { checkoverlap: false, ..mp.clone() };
        let res = meshing.generate_mesh(mesh, &mp_without_overlap, maxh, k1, layer);
        let mut meshing_failed = res != Meshing2Result::Ok;
        if debug_faces() {
            eprintln!("face {}: {projecttype:?} meshing {res:?}", k + 1);
        }
        if !meshing_failed && projecttype == ProjectType::ParameterSpace {
            let (mut npos, mut nneg) = (0, 0);
            for sei in noldsurfel..mesh.surface_elements().len() {
                let el = mesh.surface_elements()[sei];
                if el.np() != 3 {
                    continue;
                }
                let p = |i: usize| *mesh.points()[el[i].idx().expect("invalid point")].point();
                let (p0, p1, p2) = (p(0), p(1), p(2));
                let n = (p1 - p0).cross(&(p2 - p0));
                // slivers (a few degrees thin, as at an apex) have no reliable
                // orientation: degenerate, not flipped
                let lmax2 = (p1 - p0).length2().max((p2 - p0).length2()).max((p2 - p1).length2());
                if n.length() < 0.05 * lmax2 {
                    continue;
                }
                // the normal at the first corner where the surface is regular
                // (not at a pole or apex, where it is undefined)
                let regular = |gi: &PointGeomInfo| {
                    let (_, du, dv) = surf.d1(gi.u, gi.v);
                    let (a, b) = (du.length(), dv.length());
                    a.min(b) >= 1e-6 * a.max(b)
                };
                let gis = el.geominfo();
                let gi = (0..3).map(|i| &gis[i]).find(|gi| regular(gi)).unwrap_or(&gis[0]);
                let ns = face.normal(&netgen_gprim::point::center3(&p0, &p1, &p2), Some(gi));
                let c = n * ns / (n.length() * ns.length() + 1e-300);
                if c > 0.5 {
                    npos += 1;
                }
                if c < -0.5 {
                    nneg += 1;
                }
            }
            if npos > 0 && nneg > 0 {
                meshing_failed = true;
            }
            if debug_faces() {
                eprintln!(
                    "face {}: parameter space {} triangles, {npos} along the normal, {nneg} against",
                    k + 1,
                    mesh.surface_elements().len() - noldsurfel
                );
            }
        }

        if meshing_failed && delete_on_failure {
            for sei in noldsurfel..mesh.surface_elements().len() {
                mesh.surface_element_mut(SurfaceElementIndex::from_usize(sei))
                    .unwrap_or_else(|| unreachable!())
                    .delete();
            }
            mesh.compress();
            segtab.invalidate();
        }
        for sei in oldnf..mesh.surface_elements().len() {
            let el = mesh.surface_element_mut(SurfaceElementIndex::from_usize(sei)).unwrap_or_else(|| unreachable!());
            el.set_index(FaceRegionIndex::from_nr1(k1));
        }
        if !meshing_failed {
            self.split_bent_edges(mesh, mp, noldsurfel, segtab);
        }
        // upstream's FindIllegalTrigs here, after every face, rebuilds a
        // table only surface optimization reads: mesh_surface builds it
        // once after the last face
        meshing_failed
    }

    /// Meshes face `k` by frontal Delaunay in its parameters
    /// ([`crate::frontal2d`], modern mode); `false`, with nothing added, if
    /// the face has no parameters, its boundary is no set of closed loops
    /// in them, or the triangles fold over in space (then the advancing
    /// front meshes it).
    fn mesh_face_frontal(&self, mesh: &mut Mesh, mp: &MeshingParameters, k: usize, segtab: &mut SegmentTables) -> bool {
        use crate::frontal2d::{mesh_frontal, FrontalInput, Metric};
        let face = self.faces[k].as_ref();
        let Some(surf) = face.parametric() else {
            return false;
        };
        segtab.refresh(mesh);
        let segments = face.boundary_with(mesh, &|e| segtab.of_edge(mesh, e));
        if segments.is_empty() {
            return false;
        }
        let k1 = k as i32 + 1;
        // the boundary points: a mesh point at one place in the parameters
        // (a point on a seam is at two)
        let uv_of = |seg: &Segment, j: usize| [seg.geominfo(j).u, seg.geominfo(j).v];
        let mut tol = f64::INFINITY;
        for seg in &segments {
            let (a, b) = (uv_of(seg, 0), uv_of(seg, 1));
            tol = tol.min(((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt());
        }
        tol *= 0.5;
        let mut uv: Vec<[f64; 2]> = Vec::new();
        let mut global: Vec<PointIndex> = Vec::new();
        let mut by_global: HashMap<PointIndex, Vec<u32>> = HashMap::new();
        let mut segs: Vec<[u32; 2]> = Vec::with_capacity(segments.len());
        for seg in &segments {
            let mut ends = [0u32; 2];
            for j in 0..2 {
                let p = uv_of(seg, j);
                let row = by_global.entry(seg[j]).or_default();
                let found = row.iter().copied().find(|&l| {
                    let q = uv[l as usize];
                    ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt() < tol
                });
                ends[j] = found.unwrap_or_else(|| {
                    uv.push(p);
                    global.push(seg[j]);
                    let l = (uv.len() - 1) as u32;
                    row.push(l);
                    l
                });
            }
            if ends[0] == ends[1] {
                return false;
            }
            segs.push(ends);
        }
        let props = face.properties();
        let maxh = min2(mp.maxh, props.maxh);
        let layer = props.layer.max(0) as usize;
        let Some(on_pole) = close_at_poles(surf, mesh, &mut uv, &mut global, &mut segs, maxh, layer) else {
            if debug_faces() {
                eprintln!("face {k1}: frontal Delaunay: boundary not closed in the parameters");
            }
            return false;
        };
        let nb = uv.len();
        let result = {
            let mesh_ref: &Mesh = mesh;
            let metric = |q: [f64; 2]| {
                let (p, du, dv) = surf.d1(q[0], q[1]);
                let h = min2(maxh, mesh_ref.get_h(p, layer));
                Metric::of_surface([du[0], du[1], du[2]], [dv[0], dv[1], dv[2]], h)
            };
            mesh_frontal(&FrontalInput { uv, segments: segs, metric: &metric })
        };
        let fm = match result {
            Ok(fm) => fm,
            Err(e) => {
                if debug_faces() {
                    eprintln!("face {k1}: frontal Delaunay: {}", e.0);
                }
                return false;
            }
        };
        // the triangles on the pole lines collapse in space
        let mut fm = fm;
        fm.triangles.retain(|t| t.iter().filter(|&&i| on_pole.get(i as usize) == Some(&true)).count() < 2);
        let pts: Vec<Point3> = fm
            .uv
            .iter()
            .enumerate()
            .map(|(i, q)| {
                if i < nb {
                    *mesh.points()[global[i].idx().expect("invalid point")].point()
                } else {
                    surf.value(q[0], q[1])
                }
            })
            .collect();
        // the triangles must not fold over in space
        let (mut npos, mut nneg) = (0, 0);
        for t in &fm.triangles {
            let [p0, p1, p2] = t.map(|i| pts[i as usize]);
            let n = (p1 - p0).cross(&(p2 - p0));
            let lmax2 = (p1 - p0).length2().max((p2 - p0).length2()).max((p2 - p1).length2());
            if n.length() < 0.05 * lmax2 {
                continue;
            }
            let c = netgen_gprim::point::center3(&p0, &p1, &p2);
            let q = t.map(|i| fm.uv[i as usize]);
            let gi = PointGeomInfo {
                trignum: k1,
                u: (q[0][0] + q[1][0] + q[2][0]) / 3.0,
                v: (q[0][1] + q[1][1] + q[2][1]) / 3.0,
            };
            let ns = face.normal(&c, Some(&gi));
            let cos = n * ns / (n.length() * ns.length() + 1e-300);
            if cos > 0.5 {
                npos += 1;
            }
            if cos < -0.5 {
                nneg += 1;
            }
        }
        if npos > 0 && nneg > 0 {
            if debug_faces() {
                eprintln!("face {k1}: frontal Delaunay folds over ({npos} along the normal, {nneg} against)");
            }
            return false;
        }
        // nor turn by more than a right angle from one to the next: on a
        // narrow face whose normal turns half round, triangles that each
        // follow the normal can still fold onto each other
        {
            let normal = |t: &[u32; 3]| {
                let [p0, p1, p2] = t.map(|i| pts[i as usize]);
                let n = (p1 - p0).cross(&(p2 - p0));
                let lmax2 = (p1 - p0).length2().max((p2 - p0).length2()).max((p2 - p1).length2());
                (n.length() >= 0.05 * lmax2).then(|| n * (1.0 / n.length()))
            };
            let mut by_edge: HashMap<[u32; 2], usize> = HashMap::new();
            for (ti, t) in fm.triangles.iter().enumerate() {
                for j in 0..3 {
                    let (a, b) = (t[j], t[(j + 1) % 3]);
                    let key = if a < b { [a, b] } else { [b, a] };
                    if let Some(other) = by_edge.insert(key, ti) {
                        if let (Some(n1), Some(n2)) = (normal(t), normal(&fm.triangles[other])) {
                            if n1 * n2 < 0.0 {
                                if debug_faces() {
                                    eprintln!("face {k1}: frontal Delaunay folds at an edge");
                                }
                                return false;
                            }
                        }
                    }
                }
            }
        }
        // a point at two places in the parameters (a seam or pole) must not
        // be twice in a triangle
        if fm.triangles.iter().any(|t| {
            let g = t.map(|i| if (i as usize) < nb { global[i as usize] } else { PointIndex::INVALID });
            (g[0] == g[1] && g[0].is_valid()) || (g[1] == g[2] && g[1].is_valid()) || (g[0] == g[2] && g[0].is_valid())
        }) {
            if debug_faces() {
                eprintln!("face {k1}: frontal Delaunay joins a point with itself");
            }
            return false;
        }
        if debug_faces() {
            let mut amin = 180.0f64;
            let mut bad_inner = 0;
            for t in &fm.triangles {
                let p = t.map(|i| pts[i as usize]);
                let mut tmin = 180.0f64;
                for i in 0..3 {
                    let (u, v) = (p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]);
                    tmin = tmin.min(((u * v) / (u.length() * v.length())).clamp(-1.0, 1.0).acos().to_degrees());
                }
                amin = amin.min(tmin);
                if tmin < 10.0 && t.iter().any(|&i| i as usize >= nb) {
                    bad_inner += 1;
                }
            }
            eprintln!("face {k1}: frontal Delaunay, smallest angle {amin:.2}, {bad_inner} bad with new points, {} boundary points", nb);
        }
        let noldsurfel = mesh.surface_elements().len();
        let mut index: Vec<PointIndex> = global;
        for p in &pts[nb..] {
            index.push(mesh.add_point_with(*p, layer as i32, PointType::Inner));
        }
        for t in &fm.triangles {
            let mut el = Element2d::trig(t.map(|i| index[i as usize]));
            el.set_index(FaceRegionIndex::from_nr1(k1));
            for j in 0..3 {
                let q = fm.uv[t[j] as usize];
                el.geominfo_mut()[j] = PointGeomInfo { trignum: k1, u: q[0], v: q[1] };
            }
            mesh.add_surface_element(el);
        }
        if debug_faces() {
            eprintln!("face {k1}: frontal Delaunay, {} triangles", fm.triangles.len());
        }
        // a face finer than the mesh: the size field learns it, or the
        // surface optimization coarsens the face back to the field's size
        if props.maxh < mp.maxh {
            for p in &pts {
                mesh.restrict_local_h(*p, props.maxh, layer);
            }
        }
        let mut poles: Vec<PointIndex> = (0..nb).filter(|&i| on_pole[i]).map(|i| index[i]).collect();
        poles.sort_unstable();
        poles.dedup();
        self.split_bent_edges_except(mesh, mp, noldsurfel, segtab, &poles);
        true
    }

    /// Splits the surface edges (of elements from `first` on) whose
    /// normals turn by more than the bent edge angle at their midpoint on
    /// the surface, unless the new triangles would overlap the mesh
    /// (`SplitBentEdges`).
    pub fn split_bent_edges(&self, mesh: &mut Mesh, mp: &MeshingParameters, first: usize, segtab: &mut SegmentTables) {
        self.split_bent_edges_except(mesh, mp, first, segtab, &[]);
    }

    /// [`Self::split_bent_edges`], leaving the edges at the points `poles`
    /// alone: at a pole the normal jumps, so an edge there stays bent
    /// however often it is split.
    fn split_bent_edges_except(
        &self,
        mesh: &mut Mesh,
        mp: &MeshingParameters,
        first: usize,
        segtab: &mut SegmentTables,
        poles: &[PointIndex],
    ) {
        use std::collections::{BTreeMap, BTreeSet};
        let maxturn = self.bent_edge_angle(mp);
        if maxturn <= 0.0 || self.faces.is_empty() {
            return;
        }
        let face_of = |el: &netgen_mesh::Element2d| -> Option<&dyn GeometryFace> {
            let nr = el.index().nr0();
            if nr < 0 || nr as usize >= self.faces.len() {
                return None;
            }
            Some(self.faces[nr as usize].as_ref())
        };
        type Key = (i32, PointIndex, PointIndex);
        let key = |f: i32, a: PointIndex, b: PointIndex| -> Key {
            if a < b {
                (f, a, b)
            } else {
                (f, b, a)
            }
        };
        struct Mark {
            mid: PointIndex,
            gi: PointGeomInfo,
            p: Point3,
            layer: i32,
        }
        let mut straight: BTreeSet<Key> = BTreeSet::new();
        // the segments between points of these elements: the only ones an
        // element edge can be (all segments, per face, cost quadratic time)
        let mut on_face = vec![false; mesh.points().len()];
        let mut face_points = Vec::new();
        for el in &mesh.surface_elements()[first.min(mesh.surface_elements().len())..] {
            for &pi in el.pnums() {
                if let Some(i) = pi.idx() {
                    if !on_face[i] {
                        on_face[i] = true;
                        face_points.push(i);
                    }
                }
            }
        }
        let on = |pi: PointIndex| pi.idx().is_some_and(|i| on_face.get(i).copied().unwrap_or(false));
        // a set: the segments at the face's points are all candidates
        let mut segedges: BTreeSet<(PointIndex, PointIndex)> = BTreeSet::new();
        segtab.refresh(mesh);
        for &i in &face_points {
            for &si in segtab.at_point(i) {
                let seg = &mesh.segments()[si];
                if on(seg[0]) && on(seg[1]) {
                    segedges.insert(if seg[0] < seg[1] { (seg[0], seg[1]) } else { (seg[1], seg[0]) });
                }
            }
        }
        let pt = |m: &Mesh, pi: PointIndex| *m.points()[pi.idx().expect("invalid point")].point();
        let mut nsplit = 0;
        for _round in 0..8 {
            let mut opposite: BTreeMap<Key, Vec<PointIndex>> = BTreeMap::new();
            for sei in first..mesh.surface_elements().len() {
                let el = &mesh.surface_elements()[sei];
                if el.is_deleted() || el.typ() != netgen_mesh::ElementType::Trig || face_of(el).is_none() {
                    continue;
                }
                for i in 0..3 {
                    opposite.entry(key(el.index().nr0(), el[i], el[(i + 1) % 3])).or_default().push(el[(i + 2) % 3]);
                }
            }
            let mut marked: BTreeMap<Key, Mark> = BTreeMap::new();
            for sei in first..mesh.surface_elements().len() {
                let el = mesh.surface_elements()[sei];
                if el.is_deleted() || el.typ() != netgen_mesh::ElementType::Trig {
                    continue;
                }
                let Some(gface) = face_of(&el) else { continue };
                for i in 0..3 {
                    let j = (i + 1) % 3;
                    let e = key(el.index().nr0(), el[i], el[j]);
                    if opposite.get(&e).map_or(0, Vec::len) != 2 || marked.contains_key(&e) || straight.contains(&e) {
                        continue;
                    }
                    if segedges.contains(&(e.1, e.2)) || poles.contains(&e.1) || poles.contains(&e.2) {
                        continue;
                    }
                    let (mut g1, mut g2) = (el.geominfo()[i], el.geominfo()[j]);
                    gface.align_geom_info(&mut g1, &mut g2);
                    let mut gm = g1;
                    gm.u = 0.5 * (g1.u + g2.u);
                    gm.v = 0.5 * (g1.v + g2.v);
                    let pm = gface.point(&gm);
                    let n1 = gface.normal(&pt(mesh, el[i]), Some(&g1)).normalized();
                    let n2 = gface.normal(&pt(mesh, el[j]), Some(&g2)).normalized();
                    let nm = gface.normal(&pm, Some(&gm)).normalized();
                    let turn = netgen_gprim::math::acos((n1 * nm).clamp(-1.0, 1.0))
                        + netgen_gprim::math::acos((nm * n2).clamp(-1.0, 1.0));
                    // straight also for a NaN turn, like upstream's !(turn >= maxturn)
                    if turn.partial_cmp(&maxturn).is_none_or(|o| o == std::cmp::Ordering::Less) {
                        straight.insert(e);
                        continue;
                    }
                    gm.trignum = el.index().nr1();
                    let layer = mesh.points()[el[i].idx().expect("invalid point")].layer();
                    marked.insert(e, Mark { mid: PointIndex::INVALID, gi: gm, p: pm, layer });
                }
            }
            if marked.is_empty() {
                break;
            }
            let mut region = BBox::<3>::empty();
            for (e, mk) in &marked {
                region.add(&mk.p);
                region.add(&pt(mesh, e.1));
                region.add(&pt(mesh, e.2));
                for &c in &opposite[e] {
                    region.add(&pt(mesh, c));
                }
            }
            region.increase(1e-3 * region.diam());
            let mut setree: BoxTree<3, SurfaceElementIndex> = BoxTree::new(region.pmin(), region.pmax());
            for (sei, el) in mesh.surface_elements().iter().enumerate() {
                if el.is_deleted() || el.typ() != netgen_mesh::ElementType::Trig {
                    continue;
                }
                let mut b = BBox::<3>::new(pt(mesh, el[0]), pt(mesh, el[1]));
                b.add(&pt(mesh, el[2]));
                if b.intersects(&region) {
                    setree.insert(b.pmin(), b.pmax(), SurfaceElementIndex::from_usize(sei));
                }
            }
            let keys: Vec<Key> = marked.keys().copied().collect();
            for e in keys {
                let mkp = marked[&e].p;
                let mut overlap = false;
                for &c in &opposite[&e] {
                    for (a, b) in [(e.1, c), (e.2, c)] {
                        let (pa, pb) = (pt(mesh, a), pt(mesh, b));
                        let mut bx = BBox::<3>::new(mkp, pa);
                        bx.add(&pb);
                        setree.get_first_intersecting(bx.pmin(), bx.pmax(), |sej| {
                            let el2 = &mesh.surface_elements()[sej.idx().expect("invalid element")];
                            let q = [pt(mesh, el2[0]), pt(mesh, el2[1]), pt(mesh, el2[2])];
                            overlap = overlap
                                || netgen_gprim::geomtest3d::intersect_triangle_triangle(
                                    [&mkp, &pa, &pb],
                                    [&q[0], &q[1], &q[2]],
                                );
                            overlap
                        });
                    }
                }
                if overlap {
                    straight.insert(e);
                    marked.remove(&e);
                } else {
                    let layer = marked[&e].layer;
                    let mid = mesh.add_point_with(mkp, layer, PointType::Surface);
                    marked.get_mut(&e).unwrap_or_else(|| unreachable!()).mid = mid;
                }
            }
            if marked.is_empty() {
                break;
            }
            let nse_before = mesh.surface_elements().len();
            for sei in first..nse_before {
                let el = mesh.surface_elements()[sei];
                if el.is_deleted() || el.typ() != netgen_mesh::ElementType::Trig || face_of(&el).is_none() {
                    continue;
                }
                let fnr = el.index().nr0();
                let v = [el[0], el[1], el[2]];
                let g = [el.geominfo()[0], el.geominfo()[1], el.geominfo()[2]];
                let mut has = [false; 3];
                let mut m = [PointIndex::INVALID; 3];
                let mut gm = [PointGeomInfo::default(); 3];
                let mut nm = 0;
                for i in 0..3 {
                    if let Some(mk) = marked.get(&key(fnr, v[i], v[(i + 1) % 3])) {
                        has[i] = true;
                        m[i] = mk.mid;
                        gm[i] = mk.gi;
                        nm += 1;
                    }
                }
                if nm == 0 {
                    continue;
                }
                let mut kids: Vec<([PointIndex; 3], [PointGeomInfo; 3])> = Vec::new();
                let mut add = |a: PointIndex,
                               ga: PointGeomInfo,
                               b: PointIndex,
                               gb: PointGeomInfo,
                               c: PointIndex,
                               gc: PointGeomInfo| {
                    kids.push(([a, b, c], [ga, gb, gc]));
                };
                if nm == 3 {
                    add(v[0], g[0], m[0], gm[0], m[2], gm[2]);
                    add(v[1], g[1], m[1], gm[1], m[0], gm[0]);
                    add(v[2], g[2], m[2], gm[2], m[1], gm[1]);
                    add(m[0], gm[0], m[1], gm[1], m[2], gm[2]);
                } else if nm == 1 {
                    let i = if has[0] {
                        0
                    } else if has[1] {
                        1
                    } else {
                        2
                    };
                    let (j, l) = ((i + 1) % 3, (i + 2) % 3);
                    add(v[i], g[i], m[i], gm[i], v[l], g[l]);
                    add(m[i], gm[i], v[j], g[j], v[l], g[l]);
                } else {
                    let i = if !has[0] {
                        1
                    } else if !has[1] {
                        2
                    } else {
                        0
                    };
                    let (j, l) = ((i + 1) % 3, (i + 2) % 3);
                    add(m[i], gm[i], v[j], g[j], m[j], gm[j]);
                    add(v[i], g[i], m[i], gm[i], v[l], g[l]);
                    add(m[i], gm[i], m[j], gm[j], v[l], g[l]);
                }
                {
                    let r = mesh
                        .surface_element_mut(SurfaceElementIndex::from_usize(sei))
                        .unwrap_or_else(|| unreachable!());
                    for q in 0..3 {
                        r[q] = kids[0].0[q];
                        r.geominfo_mut()[q] = kids[0].1[q];
                    }
                }
                for kid in &kids[1..] {
                    let mut nel = netgen_mesh::Element2d::trig(kid.0);
                    nel.set_index(el.index());
                    for q in 0..3 {
                        nel.geominfo_mut()[q] = kid.1[q];
                    }
                    mesh.add_surface_element(nel);
                }
            }
            nsplit += marked.len();
        }
        if nsplit > 0 {
            mesh.calc_surfaces_of_node();
        }
    }

    /// Meshes all faces and optimizes the surface mesh (`MeshSurface`).
    /// Returns the number of faces that failed.
    pub fn mesh_surface(&self, mesh: &mut Mesh, mp: &MeshingParameters) -> usize {
        mesh.clear_face_descriptors();
        for (k, face) in self.faces.iter().enumerate() {
            let k1 = k as i32 + 1;
            let mut fd = FaceRegion::new(k1, face.domin() + 1, face.domout() + 1, k1);
            if let Some(c) = face.properties().col {
                fd.set_surfcolour(netgen_gprim::Vector(c));
            }
            mesh.add_face_descriptor(fd);
            mesh.set_bc_name(k as i32, face.properties().get_name());
        }
        let mut max_index = mesh.nfd() as i32;
        for sel in mesh.surface_elements() {
            max_index = max_index.max(sel.index().nr1());
        }
        while (mesh.nfd() as i32) < max_index {
            let n = mesh.nfd() as i32;
            mesh.add_face_descriptor(FaceRegion::new(n + 1, 0, 0, -1));
        }

        let mut n_failed_faces = 0;
        let mut glob2loc = vec![0i32; mesh.points().len()];
        let mut segtab = SegmentTables::default();
        for k in 0..self.faces.len() {
            if self.identifications.faces.primary(k) != k {
                continue;
            }
            if let Some(only) = debug_only_faces() {
                if !only.contains(&(k + 1)) {
                    continue;
                }
            }
            if self.is_connecting_close_surfaces(k) {
                self.mesh_connecting_face(mesh, k);
                continue;
            }
            if glob2loc.len() < mesh.points().len() {
                glob2loc.resize(mesh.points().len(), 0);
            }
            let debug_t0 = debug_faces().then(std::time::Instant::now);
            let debug_n0 = mesh.surface_elements().len();
            let mut debug_fallback = false;
            let failed = match (self.face_meshing, self.faces[k].parametric()) {
                (FaceMeshing::Occ, Some(_))
                    if mp.modern
                        && std::env::var_os("NG_NO_FRONTAL").is_none()
                        && self.mesh_face_frontal(mesh, mp, k, &mut segtab) =>
                {
                    false
                }
                (FaceMeshing::Occ, Some(_)) => {
                    let mut failed =
                        self.mesh_face_occ(mesh, mp, k, &mut glob2loc, ProjectType::ParameterSpace, true, &mut segtab);
                    if failed {
                        debug_fallback = true;
                        if glob2loc.len() < mesh.points().len() {
                            glob2loc.resize(mesh.points().len(), 0);
                        }
                        failed =
                            self.mesh_face_occ(mesh, mp, k, &mut glob2loc, ProjectType::PlaneSpace, false, &mut segtab);
                    }
                    failed
                }
                _ => self.mesh_face(mesh, mp, k, &mut glob2loc, &mut segtab),
            };
            if let Some(t0) = debug_t0 {
                eprintln!(
                    "face {}: {:.3}s, {} triangles{}{}",
                    k + 1,
                    t0.elapsed().as_secs_f64(),
                    mesh.surface_elements().len() - debug_n0,
                    if debug_fallback { ", plane-space fallback" } else { "" },
                    if failed { ", FAILED" } else { "" }
                );
            }
            if failed {
                n_failed_faces += 1;
            }
        }
        if self.face_meshing == FaceMeshing::Occ && self.faces.iter().any(|f| f.parametric().is_some()) {
            mesh.find_illegal_trigs();
        }
        if n_failed_faces > 0 {
            return n_failed_faces;
        }
        if mp.perfstepsend >= MESHCONST_OPTSURFACE {
            mesh.calc_surfaces_of_node();
            optimize_surface(mesh, self, mp);
        }

        let nf = self.faces.len();
        let ids = &self.identifications.faces;
        let mut split = false;
        for f in 0..nf {
            if ids.primary(f) != f {
                split |= self.split_trigs_on_shared_edges(mesh, f);
            }
        }
        if split {
            mesh.compress();
            mesh.calc_surfaces_of_node();
        }

        let mut have_identifications = false;
        let mut mapto: HashMap<(PointIndex, usize), PointIndex> = HashMap::new();
        for f in 0..nf {
            if ids.primary(f) != f {
                have_identifications = true;
                self.map_surface_mesh(mesh, f, &mut mapto);
            }
        }

        // identify the points on identified faces
        if have_identifications {
            mesh.calc_surfaces_of_node();
            let mut is_identified_face = vec![false; nf];
            for f in 0..nf {
                for ident in ids.of(f) {
                    is_identified_face[ident.from] = true;
                    is_identified_face[ident.to] = true;
                }
            }
            let mut pi_to_face = vec![-1i32; mesh.points().len()];
            let mut pi_of_face: Vec<Vec<PointIndex>> = vec![Vec::new(); nf];
            for f in 0..nf {
                if !is_identified_face[f] {
                    continue;
                }
                for si in mesh.surface_elements_of_face(FaceRegionIndex::from_usize(f)) {
                    for &pi in mesh.surface_elements()[si.idx().expect("invalid element")].pnums() {
                        let k = pi.idx().expect("invalid point");
                        if mesh.points()[k].typ() == PointType::Surface && pi_to_face[k] == -1 {
                            pi_to_face[k] = f as i32;
                            pi_of_face[f].push(pi);
                        }
                    }
                }
            }
            let get =
                |m: &HashMap<(PointIndex, usize), PointIndex>, key| m.get(&key).copied().unwrap_or(PointIndex::INVALID);
            for f in 0..nf {
                for ident in ids.of(f) {
                    if ident.from != f {
                        continue;
                    }
                    for &pi in &pi_of_face[f] {
                        let pi_primary = if ids.primary(ident.from) == ident.from {
                            pi
                        } else {
                            get(&mapto, (pi, ids.primary(ident.to)))
                        };
                        let pi_other = if ids.primary(ident.to) == ident.to {
                            pi_primary
                        } else {
                            get(&mapto, (pi_primary, ident.to))
                        };
                        mesh.identifications_mut().add_named(pi, pi_other, &ident.name, ident.typ);
                    }
                }
            }
        }

        mesh.calc_surfaces_of_node();
        0
    }

    /// Meshes face `k`, which connects two close surfaces, with one quad per
    /// boundary segment mapped onto the other surface (the
    /// `IsConnectingCloseSurfaces` branch of `MeshSurface`); a face
    /// connecting close surfaces in several directions takes one in which
    /// the quads are conforming.
    fn mesh_connecting_face(&self, mesh: &mut Mesh, k: usize) {
        let edge_ids = &self.identifications.edges;
        let segments = self.faces[k].boundary(mesh);
        let edgenr_of =
            |m: &Mesh, s: &Segment| (m.edge_descriptor(s.index()).expect("edge descriptor").edgenr() - 1) as usize;
        let relevant_edges: BTreeSet<usize> = segments.iter().map(|s| edgenr_of(mesh, s)).collect();

        let np = mesh.points().len();
        let mut is_point_in_tree = vec![false; np];
        let mut tree = PointTree::new(self.bounding_box);
        for s in &segments {
            for pi in [s[0], s[1]] {
                let i = pi.idx().expect("invalid point");
                if !is_point_in_tree[i] {
                    tree.insert(*mesh.points()[i].point(), pi, -1);
                    is_point_in_tree[i] = true;
                }
            }
        }

        let mut p2seg: Vec<Vec<usize>> = vec![Vec::new(); np];
        for (si, s) in segments.iter().enumerate() {
            p2seg[s[0].idx().expect("invalid point")].push(si);
            p2seg[s[1].idx().expect("invalid point")].push(si);
        }

        let is_closesurface_ident = |ident: &ShapeIdentification| {
            ident.typ == IdType::CLOSESURFACES
                && relevant_edges.contains(&ident.from)
                && relevant_edges.contains(&ident.to)
        };
        let bb = &self.bounding_box;
        let same_trafo = |a: &ShapeIdentification, b: &ShapeIdentification| match (&a.trafo, &b.trafo) {
            (Some(ta), Some(tb)) => {
                let p0 = *bb.pmin();
                let d = bb.diam();
                [p0, p0 + Vec3::new(d, 0.0, 0.0), p0 + Vec3::new(0.0, d, 0.0), p0 + Vec3::new(0.0, 0.0, d)]
                    .iter()
                    .all(|p| netgen_gprim::dist(&ta.apply(p), &tb.apply(p)) <= 1e-8 * d)
            }
            _ => a.name == b.name,
        };
        let is_mapped = |edgenr: usize, dir: &ShapeIdentification| {
            edge_ids.of(edgenr).iter().any(|ident| is_closesurface_ident(ident) && same_trafo(ident, dir))
        };

        let mut nsegs_on_edge = vec![0usize; self.edges.len()];
        for s in &segments {
            nsegs_on_edge[edgenr_of(mesh, s)] += 1;
        }
        let mut candidates: Vec<&ShapeIdentification> = Vec::new();
        for &edgenr in &relevant_edges {
            for ident in edge_ids.of(edgenr) {
                if is_closesurface_ident(ident) && ident.from == edgenr {
                    candidates.push(ident);
                }
            }
        }
        // prefer a direction in which every edge not mapped has a single
        // segment, otherwise the quads are not conforming
        let mut face_ident = candidates.first().copied();
        for &cand in &candidates {
            if relevant_edges.iter().all(|&e| nsegs_on_edge[e] <= 1 || is_mapped(e, cand)) {
                face_ident = Some(cand);
                break;
            }
        }

        const UNINITIALIZED: i32 = -2;
        const NOT_MAPPED: i32 = -1;
        let mut mapped_edges = vec![UNINITIALIZED; self.edges.len()];
        let mut trafo: Option<netgen_gprim::transform::Transformation<3>> = None;
        for s in &segments {
            let edgenr = edgenr_of(mesh, s);
            if mapped_edges[edgenr] == UNINITIALIZED {
                mapped_edges[edgenr] = NOT_MAPPED;
                for edge_ident in edge_ids.of(edgenr) {
                    if edge_ident.typ == IdType::CLOSESURFACES
                        && edge_ident.from == edgenr
                        && relevant_edges.contains(&edge_ident.to)
                        && face_ident.is_none_or(|fi| same_trafo(edge_ident, fi))
                    {
                        trafo = edge_ident.trafo;
                        mapped_edges[edgenr] = edge_ident.to as i32;
                        break;
                    }
                }
            }
            if mapped_edges[edgenr] == NOT_MAPPED {
                continue;
            }
            let mut sel = Element2d::from_np(4).expect("quad");
            sel[0] = s[0];
            sel[1] = s[1];
            for i in 0..2 {
                sel.geominfo_mut()[i].u = s.geominfo(i).u;
                sel.geominfo_mut()[i].v = s.geominfo(i).v;
            }
            let mut p2 = *mesh.points()[s[1].idx().expect("invalid point")].point();
            let mut p3 = *mesh.points()[s[0].idx().expect("invalid point")].point();
            match &trafo {
                Some(t) => {
                    p2 = t.apply(&p2);
                    p3 = t.apply(&p3);
                }
                None => {
                    let other = &self.edges[mapped_edges[edgenr] as usize];
                    other.project_point(&mut p2, None);
                    other.project_point(&mut p3, None);
                }
            }
            sel[2] = tree.find(p2, -1);
            sel[3] = tree.find(p3, -1);
            // the mapped segment, for the parameters of the other two points
            let mut s_other = Segment::default();
            for &si_other in &p2seg[sel[2].idx().expect("invalid point")] {
                s_other = segments[si_other];
                if (s_other[0] == sel[2] && s_other[1] == sel[3]) || (s_other[0] == sel[3] && s_other[1] == sel[2]) {
                    break;
                }
            }
            for i in 0..2 {
                let i_other = if sel[i + 2] == s_other[i] { i } else { 1 - i };
                sel.geominfo_mut()[i + 2].u = s_other.geominfo(i_other).u;
                sel.geominfo_mut()[i + 2].v = s_other.geominfo(i_other).v;
            }
            sel.set_index(FaceRegionIndex::from_usize(k));
            mesh.add_surface_element(sel);
        }
    }

    /// Do all vertices of face `k` have a close-surface identification with
    /// another of its vertices (`IsConnectingCloseSurfaces`)?
    pub fn is_connecting_close_surfaces(&self, k: usize) -> bool {
        let mut verts: BTreeMap<usize, bool> = BTreeMap::new();
        for &e in self.faces[k].edges() {
            verts.insert(self.edges[e].start_vertex(), false);
            verts.insert(self.edges[e].end_vertex(), false);
        }
        let keys: Vec<usize> = verts.keys().copied().collect();
        for v in keys {
            if verts[&v] {
                continue;
            }
            for ident in self.identifications.vertices.of(v) {
                let other = if ident.to == v { ident.from } else { ident.to };
                if ident.typ == IdType::CLOSESURFACES && verts.contains_key(&other) {
                    verts.insert(v, true);
                    verts.insert(other, true);
                }
            }
        }
        verts.values().all(|&m| m)
    }

    /// Splits the triangles of face `dst`'s primary whose vertices all lie
    /// on edges shared by both faces at their centre: mapped onto `dst`
    /// they would give a triangle with the same vertices
    /// (`SplitTrigsOnSharedEdges`).
    fn split_trigs_on_shared_edges(&self, mesh: &mut Mesh, dst: usize) -> bool {
        let src = self.identifications.faces.primary(dst);
        let srcface = self.faces[src].as_ref();
        let mut on_boundary = vec![0u8; mesh.points().len()];
        for seg in srcface.boundary(mesh) {
            for pi in [seg[0], seg[1]] {
                on_boundary[pi.idx().expect("invalid point")] |= 1;
            }
        }
        for seg in self.faces[dst].boundary(mesh) {
            for pi in [seg[0], seg[1]] {
                on_boundary[pi.idx().expect("invalid point")] |= 2;
            }
        }
        let mut split = false;
        for sei in 0..mesh.surface_elements().len() {
            let el = mesh.surface_elements()[sei];
            let fd_surf = mesh.face_descriptor(el.index()).map_or(-1, |fd| fd.surfnr());
            if el.is_deleted() || el.np() != 3 || fd_surf != src as i32 + 1 {
                continue;
            }
            if (0..3).any(|j| on_boundary[el[j].idx().expect("invalid point")] != 3) {
                continue;
            }
            let pt = |j: usize| *mesh.points()[el[j].idx().expect("invalid point")].point();
            let mut p = netgen_gprim::point::center3(&pt(0), &pt(1), &pt(2));
            let gi = srcface.project(&mut p);
            let pc = mesh.add_point_with(p, 1, PointType::Surface);
            for i in 0..3 {
                let mut part = el;
                part[(i + 2) % 3] = pc;
                part.geominfo_mut()[(i + 2) % 3] = gi;
                mesh.add_surface_element(part);
            }
            mesh.surface_element_mut(SurfaceElementIndex::from_usize(sei)).unwrap_or_else(|| unreachable!()).delete();
            split = true;
        }
        split
    }

    /// Meshes face `dst` by mapping its primary's mesh (`MapSurfaceMesh`):
    /// boundary points are found among the existing ones, inner points are
    /// added, the elements inverted if the map reverses the orientation;
    /// `mapto` records the point map in both directions.
    fn map_surface_mesh(&self, mesh: &mut Mesh, dst: usize, mapto: &mut HashMap<(PointIndex, usize), PointIndex>) {
        let src = self.identifications.faces.primary(dst);
        let (srcface, dstface) = (self.faces[src].as_ref(), self.faces[dst].as_ref());
        let trafo = self.identifications.faces.primary_to_me(dst);
        let pidx = |pi: PointIndex| pi.idx().expect("invalid point");

        let np = mesh.points().len();
        let mut pmap = vec![PointIndex::INVALID; np];

        // the boundary points, mapped, in a search tree
        let mut is_point_in_tree = vec![false; np];
        let mut tree = PointTree::new(self.bounding_box);
        for seg in srcface.boundary(mesh) {
            for i in 0..2 {
                let pi = seg[i];
                if is_point_in_tree[pidx(pi)] {
                    continue;
                }
                let mut p = *mesh.points()[pidx(pi)].point();
                match &trafo {
                    Some(t) => p = t.apply(&p),
                    None => {
                        let edgenr = mesh.edge_descriptor(seg.index()).expect("edge descriptor").edgenr() - 1;
                        for &e in dstface.edges() {
                            if self.identifications.edges.primary(e) as i32 == edgenr {
                                let edge = &self.edges[e];
                                if mesh.points()[pidx(pi)].typ() == PointType::Fixed {
                                    let (vs, ve) = (
                                        self.vertices[edge.start_vertex()].point(),
                                        self.vertices[edge.end_vertex()].point(),
                                    );
                                    p = if (vs - p).length2() > (ve - p).length2() { ve } else { vs };
                                } else {
                                    edge.project_point(&mut p, None);
                                }
                            }
                        }
                    }
                }
                tree.insert(p, pi, -1);
                is_point_in_tree[pidx(pi)] = true;
            }
        }

        let mut uv_values: Vec<Vec<(f64, f64)>> = vec![Vec::new(); np];
        for seg in dstface.boundary(mesh) {
            for i in 0..2 {
                let pi = seg[i];
                if !pmap[pidx(pi)].is_valid() {
                    let found = tree.find(*mesh.points()[pidx(pi)].point(), -1);
                    pmap[pidx(found)] = pi;
                }
                let (u, v) = (seg.geominfo(i).u, seg.geominfo(i).v);
                let vals = &mut uv_values[pidx(pi)];
                if !vals.iter().any(|&(u1, v1)| (u - u1) * (u - u1) + (v - v1) * (v - v1) < 1e-7) {
                    vals.push((u, v));
                }
            }
        }

        // None: decide on the first element
        let mut do_invert: Option<bool> = if trafo.is_none() { Some(true) } else { None };

        for sei in 0..mesh.surface_elements().len() {
            let sel = mesh.surface_elements()[sei];
            let fd_surf = mesh.face_descriptor(sel.index()).map_or(-1, |fd| fd.surfnr());
            if fd_surf != src as i32 + 1 {
                continue;
            }
            let mut sel_new = sel;
            sel_new.set_index(FaceRegionIndex::from_usize(dst));
            for i in 0..sel.np() {
                let pi = sel[i];
                if !pmap[pidx(pi)].is_valid() {
                    let mut p = *mesh.points()[pidx(pi)].point();
                    match &trafo {
                        Some(t) => p = t.apply(&p),
                        None => {
                            dstface.project(&mut p);
                        }
                    }
                    pmap[pidx(pi)] = mesh.add_point_with(p, 1, PointType::Surface);
                }
                sel_new[i] = pmap[pidx(pi)];
                mapto.insert((pi, dst), pmap[pidx(pi)]);
                mapto.insert((pmap[pidx(pi)], src), pi);
            }
            if do_invert.is_none() {
                let t = trafo.unwrap_or_else(|| unreachable!());
                let n_src = srcface.normal(mesh.points()[pidx(sel[0])].point(), None);
                let n_dist = dstface.normal(mesh.points()[pidx(sel_new[0])].point(), None);
                let normal_matrix = t.matrix().transpose().inverse();
                do_invert = Some((normal_matrix * n_src) * n_dist < 0.0);
            }
            if do_invert == Some(true) {
                sel_new.invert();
            }

            let nsel = sel_new.np();
            for i in 0..nsel {
                let pi = sel_new[i];
                if pidx(pi) >= np {
                    // a new, inner surface point
                    let mut p = *mesh.points()[pidx(pi)].point();
                    sel_new.geominfo_mut()[i] = dstface.project(&mut p);
                    continue;
                }
                let uvs = &uv_values[pidx(pi)];
                if uvs.len() == 1 {
                    let (u, v) = uvs[0];
                    sel_new.geominfo_mut()[i] = PointGeomInfo { u, v, ..PointGeomInfo::default() };
                } else if uvs.len() > 1 {
                    // several pairs: the one closest to a point next to it
                    let eps = 1e-3;
                    let q = |k: usize| mesh.points()[pidx(sel_new[(i + k) % nsel])].point().to_vector();
                    let mut p = ((1.0 - eps) * q(0) + eps / 2.0 * q(1) + eps / 2.0 * q(2)).to_point();
                    let gi_p = dstface.project(&mut p);
                    let mut gi = PointGeomInfo { trignum: gi_p.trignum, ..PointGeomInfo::default() };
                    let mut min_dist = f64::MAX;
                    for &(u, v) in uvs {
                        let d = (gi_p.u - u) * (gi_p.u - u) + (gi_p.v - v) * (gi_p.v - v);
                        if d < min_dist {
                            min_dist = d;
                            gi.u = u;
                            gi.v = v;
                        }
                    }
                    sel_new.geominfo_mut()[i] = gi;
                } else {
                    panic!("MapSurfaceMesh: point {pi:?} of face {dst} has no parameters");
                }
            }
            mesh.add_surface_element(sel_new);
        }
    }

    /// Names the domains after the solids and normalizes the element
    /// numbering (`FinalizeMesh`).
    pub fn finalize_mesh(&self, mesh: &mut Mesh) {
        let n = self.solids.len().min(mesh.n_domains().max(0) as usize);
        for i in 0..n {
            if let Some(name) = &self.solids[i].name {
                mesh.set_material(i as i32 + 1, name);
            }
        }
        mesh.order_elements();
    }

    /// Meshes the geometry (`GenerateMesh`): the steps from
    /// `mp.perfstepsstart` to `mp.perfstepsend`. Returns 1 if volume
    /// meshing or a 2D boundary layer failed (upstream throws for the
    /// latter), else 0.
    pub fn generate_mesh(&self, mesh: &mut Mesh, mp: &MeshingParameters) -> i32 {
        if mp.perfstepsstart <= MESHCONST_ANALYSE {
            mesh.geomtype = self.geomtype;
            self.analyse(mesh, mp);
        }
        if mp.perfstepsend <= MESHCONST_ANALYSE {
            return 0;
        }
        if mp.perfstepsstart <= MESHCONST_MESHEDGES {
            self.find_edges(mesh, mp);
        }
        if mp.perfstepsend <= MESHCONST_MESHEDGES {
            return 0;
        }
        if self.dimension == 1 {
            self.finalize_mesh(mesh);
            mesh.set_dimension(1);
            return 0;
        }
        if mp.perfstepsstart <= MESHCONST_MESHSURFACE {
            let mut bl_infos = Vec::new();
            if self.dimension == 2 {
                let face_names: Vec<String> = self.faces.iter().map(|f| f.properties().get_name().to_owned()).collect();
                match crate::boundarylayer::insert_boundary_layers_2d(mesh, &mp.boundary_layers, &face_names) {
                    Ok(infos) => bl_infos = infos,
                    // upstream throws
                    Err(_) => return 1,
                }
            }
            self.mesh_surface(mesh, mp);
            if self.dimension == 2 {
                crate::boundarylayer::finalize_boundary_layers_2d(mesh, &bl_infos);
            }
        }
        if mp.perfstepsend <= MESHCONST_OPTSURFACE {
            return 0;
        }
        if self.dimension == 2 {
            self.finalize_mesh(mesh);
            mesh.set_dimension(2);
            return 0;
        }
        if mp.perfstepsstart <= MESHCONST_MESHVOLUME {
            // MeshVolume names the domains after the solids first
            let n = self.solids.len().min(mesh.n_domains().max(0) as usize);
            for i in 0..n {
                if let Some(name) = &self.solids[i].name {
                    mesh.set_material(i as i32 + 1, name);
                }
            }
            if mesh_volume(mp, mesh) != Meshing3Result::Ok {
                return 1;
            }
        }
        if mp.perfstepsend <= MESHCONST_MESHVOLUME {
            return 0;
        }
        if mp.perfstepsstart <= MESHCONST_OPTVOLUME {
            optimize_volume(mp, mesh);
        }
        self.finalize_mesh(mesh);
        0
    }
}

/// Meshing step: mesh size analysis (`MESHCONST_ANALYSE`).
pub const MESHCONST_ANALYSE: i32 = 1;
/// Meshing step: edges (`MESHCONST_MESHEDGES`).
pub const MESHCONST_MESHEDGES: i32 = 2;
/// Meshing step: surface (`MESHCONST_MESHSURFACE`).
pub const MESHCONST_MESHSURFACE: i32 = 3;
/// Meshing step: surface optimization (`MESHCONST_OPTSURFACE`).
pub const MESHCONST_OPTSURFACE: i32 = 4;
/// Meshing step: volume (`MESHCONST_MESHVOLUME`).
pub const MESHCONST_MESHVOLUME: i32 = 5;
/// Meshing step: volume optimization (`MESHCONST_OPTVOLUME`).
pub const MESHCONST_OPTVOLUME: i32 = 6;

impl crate::geometry::RefinementGeometry for NetgenGeometry {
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
        if edgenr > 0 && ((edgenr - 1) as usize) < self.edges.len() {
            self.edges[(edgenr - 1) as usize].point_between_edge(p1, p2, secpoint, ap1, ap2)
        } else {
            let gi =
                EdgePointGeomInfo { dist: ap1.dist + secpoint * (ap2.dist - ap1.dist), ..EdgePointGeomInfo::default() };
            (*p1 + secpoint * (*p2 - *p1), gi)
        }
    }

    fn update_geom_info(&self, surfnr: i32, p: &Point3, gi: &mut PointGeomInfo) {
        if surfnr > 0 && surfnr as usize <= self.faces.len() {
            let face = &self.faces[surfnr as usize - 1];
            let mut pp = *p;
            if !face.project_point_gi(&mut pp, gi) {
                pp = *p;
                *gi = face.project(&mut pp);
            }
        }
    }

    fn project_point_edge(
        &self,
        _surfi1: i32,
        _surfi2: i32,
        p: &mut Point3,
        gi: Option<&mut EdgePointGeomInfo>,
        edgenr: i32,
    ) {
        if edgenr > 0 && ((edgenr - 1) as usize) < self.edges.len() {
            self.edges[(edgenr - 1) as usize].project_point(p, gi);
        }
    }

    fn bisect_update_geom_info(&self, surfnr: i32, p: &Point3, gi: &mut PointGeomInfo) -> bool {
        if surfnr < 1 || surfnr as usize > self.faces.len() {
            return false;
        }
        let face = &self.faces[surfnr as usize - 1];
        let tol = 1e-8 * face.bounding_box().diam();
        if netgen_gprim::dist(&face.point(gi), p) > tol {
            self.update_geom_info(surfnr, p, gi);
            return true;
        }
        false
    }

    fn align_geom_info(&self, surfnr: i32, gi1: &mut PointGeomInfo, gi2: &mut PointGeomInfo) {
        if surfnr > 0 && (surfnr as usize) <= self.faces.len() {
            self.faces[surfnr as usize - 1].align_geom_info(gi1, gi2);
        }
    }
}

/// Whether `NG_DEBUG_FACES` asks for a line per meshed face.
fn debug_faces() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("NG_DEBUG_FACES").is_some())
}

/// The faces (1-based) `NG_ONLY_FACES` restricts surface meshing to, for debugging.
fn debug_only_faces() -> Option<&'static Vec<usize>> {
    static ONLY: std::sync::OnceLock<Option<Vec<usize>>> = std::sync::OnceLock::new();
    ONLY.get_or_init(|| {
        let v = std::env::var("NG_ONLY_FACES").ok()?;
        Some(v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
    })
    .as_ref()
}

/// Closes the boundary loops of a face in its parameters at its poles: a
/// pole is a line in the parameters (`u` or `v` constant) that the surface
/// maps to one point, where the loop arrives at one end of the line and
/// leaves from the other. The gap gets segments along the line, all at the
/// pole's mesh point, as many as fit around the pole at the mesh size `h`
/// (its triangles there collapse onto the pole and are dropped after
/// meshing, leaving a fan). Returns which points lie on a pole line, `None`
/// if a loop is open anywhere else.
fn close_at_poles(
    surf: &dyn ParametricSurface,
    mesh: &Mesh,
    uv: &mut Vec<[f64; 2]>,
    global: &mut Vec<PointIndex>,
    segs: &mut Vec<[u32; 2]>,
    maxh: f64,
    layer: usize,
) -> Option<Vec<bool>> {
    let n = uv.len();
    let mut degree = vec![0i32; n];
    for s in segs.iter() {
        degree[s[0] as usize] += 1;
        degree[s[1] as usize] -= 1;
    }
    let mut on_pole = vec![false; n];
    if degree.iter().all(|&d| d == 0) {
        return Some(on_pole);
    }
    if degree.iter().any(|&d| d.abs() > 1) {
        return None;
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in uv.iter() {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let tol = 1e-9 * (hi[0] - lo[0]).max(hi[1] - lo[1]);
    let ins: Vec<usize> = (0..n).filter(|&i| degree[i] < 0).collect();
    let outs: Vec<usize> = (0..n).filter(|&i| degree[i] > 0).collect();
    let mut used = vec![false; outs.len()];
    // pairs of ends at one place: (a, b, the parameters they share)
    let mut merges: Vec<(usize, usize, [f64; 2])> = Vec::new();
    for &a in &ins {
        // the loop arrives at a and leaves from b, the same mesh point
        let j = (0..outs.len()).find(|&j| !used[j] && global[outs[j]] == global[a])?;
        used[j] = true;
        let b = outs[j];
        let (pa, pb) = (uv[a], uv[b]);
        // k: the coordinate along the pole line, c the constant one
        let k = if (pa[1] - pb[1]).abs() <= tol {
            Some(0)
        } else if (pa[0] - pb[0]).abs() <= tol {
            Some(1)
        } else {
            None
        };
        let pole = k.is_some_and(|k| {
            let deriv = |q: [f64; 2]| {
                let (_, du, dv) = surf.d1(q[0], q[1]);
                if k == 0 {
                    (du.length(), dv.length())
                } else {
                    (dv.length(), du.length())
                }
            };
            let (da, xa) = deriv(pa);
            let (db, xb) = deriv(pb);
            !(da.is_nan() || db.is_nan() || da > 1e-6 * xa || db > 1e-6 * xb)
        });
        if !pole {
            // the curves of two edges ending at a vertex leave a gap in the
            // parameters (a CAD model within its tolerance): small next to
            // the segments there, the ends become one, where the surface
            // is nearest the vertex
            let at = |i: usize| *mesh.points()[global[i].idx().expect("invalid point")].point();
            let vertex = at(a);
            let (sa, sb) = (surf.value(pa[0], pa[1]), surf.value(pb[0], pb[1]));
            let next = |i: usize, incoming: bool| {
                segs.iter()
                    .find(|s| s[usize::from(incoming)] as usize == i)
                    .map(|s| (at(s[usize::from(!incoming)] as usize) - vertex).length())
            };
            let (Some(lin), Some(lout)) = (next(a, true), next(b, false)) else {
                return None;
            };
            let gap = (sa - sb).length();
            if gap >= 0.5 * lin.min(lout) || gap.is_nan() {
                return None;
            }
            let keep = if (sa - vertex).length() <= (sb - vertex).length() { pa } else { pb };
            merges.push((a, b, keep));
            continue;
        }
        let k = k?;
        let c = 1 - k;
        // along the pole line the parameter of a point on the pole is
        // arbitrary: the end of an edge there takes it from the edge's next
        // point, so the edge meets the pole the way it approaches it
        if let Some(s) = segs.iter().find(|s| s[1] as usize == a) {
            uv[a][k] = uv[s[0] as usize][k];
        }
        if let Some(s) = segs.iter().find(|s| s[0] as usize == b) {
            uv[b][k] = uv[s[1] as usize][k];
        }
        let (pa, pb) = (uv[a], uv[b]);
        let deriv = |q: [f64; 2]| {
            let (_, du, dv) = surf.d1(q[0], q[1]);
            if k == 0 {
                (du.length(), dv.length())
            } else {
                (dv.length(), du.length())
            }
        };
        let (_, xa) = deriv(pa);
        let (_, xb) = deriv(pb);
        // the circumference around the pole at distance h, into the face
        let pole = *mesh.points()[global[a].idx().expect("invalid point")].point();
        let h = min2(maxh, mesh.get_h(pole, layer));
        let toward = if pa[c] - lo[c] <= hi[c] - pa[c] { 1.0 } else { -1.0 };
        let delta = toward * (h / (0.5 * (xa + xb))).min(0.5 * (hi[c] - lo[c]));
        let at = |t: f64| {
            let mut q = [0.0; 2];
            q[k] = pa[k] + t * (pb[k] - pa[k]);
            q[c] = pa[c] + delta;
            surf.value(q[0], q[1])
        };
        const SAMPLES: usize = 32;
        let ring: f64 =
            (0..SAMPLES).map(|i| (at((i + 1) as f64 / SAMPLES as f64) - at(i as f64 / SAMPLES as f64)).length()).sum();
        let pieces = ((ring / h).round() as usize).clamp(1, 64);
        on_pole[a] = true;
        on_pole[b] = true;
        let mut prev = a as u32;
        for i in 1..pieces {
            let t = i as f64 / pieces as f64;
            let mut q = [0.0; 2];
            q[k] = pa[k] + t * (pb[k] - pa[k]);
            q[c] = pa[c];
            uv.push(q);
            global.push(global[a]);
            on_pole.push(true);
            let id = (uv.len() - 1) as u32;
            segs.push([prev, id]);
            prev = id;
        }
        segs.push([prev, b as u32]);
    }
    // b goes, a takes its segments
    let mut gone: Vec<usize> = Vec::new();
    for &(a, b, keep) in &merges {
        uv[a] = keep;
        for s in segs.iter_mut() {
            for e in s.iter_mut() {
                if *e as usize == b {
                    *e = a as u32;
                }
            }
        }
        gone.push(b);
    }
    gone.sort_unstable();
    for &b in gone.iter().rev() {
        uv.remove(b);
        global.remove(b);
        on_pole.remove(b);
        for s in segs.iter_mut() {
            for e in s.iter_mut() {
                if *e as usize > b {
                    *e -= 1;
                }
            }
        }
    }
    Some(on_pole)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The plane z = 0 over the unit square.
    struct Plane;

    impl ParametricSurface for Plane {
        fn value(&self, u: f64, v: f64) -> Point3 {
            Point3::new(u, v, 0.0)
        }
        fn d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
            (Point3::new(u, v, 0.0), Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
        }
        fn normal(&self, _: &PointGeomInfo) -> Vec3 {
            Vec3::new(0.0, 0.0, 1.0)
        }
        fn project(&self, p: &mut Point3, gi: &mut PointGeomInfo) {
            *p = Point3::new(p[0], p[1], 0.0);
            gi.u = p[0];
            gi.v = p[1];
        }
        fn uv_bounds(&self) -> [f64; 4] {
            [0.0, 1.0, 0.0, 1.0]
        }
    }

    /// A mesh and a face's loop: parameters, mesh points, segments.
    type Loop = (Mesh, Vec<[f64; 2]>, Vec<PointIndex>, Vec<[u32; 2]>);

    /// The unit square's loop with the curve of the bottom edge ending
    /// `gap` below the vertex at (1, 0.01), where the right edge starts.
    fn square_with_gap(gap: f64) -> Loop {
        let mut mesh = Mesh::new();
        let uv = vec![
            [0.0, 0.0],
            [0.5, 0.0],
            [1.0, 0.01 - gap],
            [1.0, 0.01],
            [1.0, 0.5],
            [1.0, 1.0],
            [0.5, 1.0],
            [0.0, 1.0],
            [0.0, 0.5],
        ];
        let mut global = Vec::new();
        for (i, q) in uv.iter().enumerate() {
            global.push(if i == 3 { global[2] } else { mesh.add_point(Point3::new(q[0], q[1], 0.0)) });
        }
        mesh.points_mut()[global[2].idx().expect("point")].set_point(Point3::new(1.0, 0.01, 0.0));
        let segs = vec![[0, 1], [1, 2], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 0]];
        (mesh, uv, global, segs)
    }

    #[test]
    fn small_parameter_gap_at_a_vertex_is_closed() {
        let (mesh, mut uv, mut global, mut segs) = square_with_gap(0.01);
        let on_pole = close_at_poles(&Plane, &mesh, &mut uv, &mut global, &mut segs, 1.0, 0).expect("closed");
        assert_eq!((uv.len(), global.len(), on_pole.len()), (8, 8, 8));
        assert!(on_pole.iter().all(|&p| !p));
        // the end where the surface meets the vertex
        assert_eq!(uv[2], [1.0, 0.01]);
        assert_eq!(segs, vec![[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 0]]);
    }

    #[test]
    fn large_parameter_gap_stays_open() {
        let (mesh, mut uv, mut global, mut segs) = square_with_gap(0.3);
        assert!(close_at_poles(&Plane, &mesh, &mut uv, &mut global, &mut segs, 1.0, 0).is_none());
    }
}
