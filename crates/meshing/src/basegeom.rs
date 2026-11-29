//! The geometry interface and the generic meshing pipeline of
//! `basegeom.hpp` / `basegeom.cpp`: a geometry is a set of vertices, edges,
//! faces and solids, and `NetgenGeometry::GenerateMesh` meshes it step by
//! step: mesh size analysis, edge division, surface meshing face by face,
//! surface optimization, volume meshing and optimization.
//!
//! A geometry kernel (OpenCascade upstream, solidcore here later)
//! implements [`GeometryVertex`], [`GeometryEdge`] and [`GeometryFace`].
//!
//! Not ported yet: shape identifications (periodic and close surfaces, so
//! every shape is its own primary), boundary layers, 1D/2D geometries,
//! `meshsize_points` and mesh size files.

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::{max2, min2, BBox, Box3d, Point3, Vec3};
use netgen_mesh::{
    EdgePointGeomInfo, EdgeRegion, Element0d, FaceRegion, FaceRegionIndex, Mesh, PointGeomInfo, PointIndex,
    PointType, Segment, SurfaceElementIndex, VertexRegionIndex,
};

use crate::geometry::SurfaceGeometry;
use crate::improve2::optimize_surface;
use crate::meshfunc::{mesh_volume, optimize_volume};
use crate::meshing2::{Meshing2, Meshing2Result};
use crate::meshing3::Meshing3Result;
use crate::params::MeshingParameters;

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
    /// Domain on the normal's back side (0-based, -1 for none).
    fn domin(&self) -> i32;
    /// Domain on the normal's side (0-based, -1 for none).
    fn domout(&self) -> i32;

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
        let mut newgi = PointGeomInfo {
            trignum: gi1.trignum,
            u: gi1.u + secpoint * (gi2.u - gi1.u),
            v: gi1.v + secpoint * (gi2.v - gi1.v),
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
        let mid = |a: &PointGeomInfo, b: &PointGeomInfo| PointGeomInfo { trignum: 0, u: 0.5 * (a.u + b.u), v: 0.5 * (a.v + b.v) };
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
}

impl SurfaceGeometry for NetgenGeometry {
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
struct Line {
    p0: Point3,
    p1: Point3,
}

impl Line {
    fn length(&self) -> f64 {
        (self.p1 - self.p0).length()
    }
    fn dist(&self, other: &Line) -> f64 {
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
    pub fn analyse(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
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
    }

    /// Meshes the vertices and edges (`FindEdges`): a fixed point per
    /// vertex, then every edge divided by the mesh size into segments with
    /// their edge parameters.
    pub fn find_edges(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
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

        let mut edge_first_face = vec![-1i32; self.edges.len()];
        for (k, face) in self.faces.iter().enumerate() {
            for &e in face.edges() {
                if edge_first_face[e] < 0 {
                    edge_first_face[e] = k as i32 + 1;
                }
            }
        }

        for (edgenr, edge) in self.edges.iter().enumerate() {
            let startp = vert2meshpt[edge.start_vertex()];
            let endp = vert2meshpt[edge.end_vertex()];
            if edge.is_degenerated(1e-10) {
                continue;
            }
            let (edge_points, params) = divide_edge(edge.as_ref(), mp, mesh);
            let is_reversed = params[params.len() - 1] < params[0];
            let mut pnums = Vec::with_capacity(edge_points.len() + 2);
            pnums.push(if is_reversed { endp } else { startp });
            for p in &edge_points {
                pnums.push(mesh.add_point_with(*p, edge.properties().layer, PointType::Inner));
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
        }
        mesh.calc_surfaces_of_node();
    }

    /// Meshes face `k` (0-based) from its boundary (`MeshFace`); returns
    /// whether that failed.
    pub fn mesh_face(&self, mesh: &mut Mesh, mp: &MeshingParameters, k: usize, glob2loc: &mut [i32]) -> bool {
        let face = self.faces[k].as_ref();
        let mut bb = face.bounding_box();
        bb.increase(bb.diam() / 10.0);
        let mut meshing = Meshing2::new(self, mp, &Box3d::from_points(bb.pmin(), bb.pmax()));
        glob2loc.fill(0);
        let mut cntp = 0;
        let segments = face.boundary(mesh);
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
        for k in 0..self.faces.len() {
            if glob2loc.len() < mesh.points().len() {
                glob2loc.resize(mesh.points().len(), 0);
            }
            if self.mesh_face(mesh, mp, k, &mut glob2loc) {
                n_failed_faces += 1;
            }
        }
        if n_failed_faces > 0 {
            return n_failed_faces;
        }
        if mp.perfstepsend >= MESHCONST_OPTSURFACE {
            mesh.calc_surfaces_of_node();
            optimize_surface(mesh, self, mp);
        }
        mesh.calc_surfaces_of_node();
        0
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
    /// meshing failed, else 0.
    pub fn generate_mesh(&self, mesh: &mut Mesh, mp: &MeshingParameters) -> i32 {
        if mp.perfstepsstart <= MESHCONST_ANALYSE {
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
        if mp.perfstepsstart <= MESHCONST_MESHSURFACE {
            self.mesh_surface(mesh, mp);
        }
        if mp.perfstepsend <= MESHCONST_OPTSURFACE {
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
