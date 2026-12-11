//! Meshing of STL geometries (`meshstlsurface.cpp` and `STLMeshingDummy`
//! of `stlgeommesh.cpp`): analysis, edge meshing, surface meshing chart by
//! chart in the charts' planes, surface optimization on the triangulation,
//! and volume meshing.

use std::collections::{HashMap, HashSet};

use netgen_gprim::point::center2;
use netgen_gprim::{dist, Box3d, Point2, Point3, Vec3};
use netgen_mesh::{
    EdgePointGeomInfo, EdgeRegion, FaceRegion, FaceRegionIndex, GeomType, Mesh, PointGeomInfo, PointIndex, Segment,
    SegmentIndex, SurfaceElementIndex,
};
use netgen_meshing::adfront2::MultiPointGeomInfo;
use netgen_meshing::basegeom::{
    MESHCONST_MESHEDGES, MESHCONST_MESHSURFACE, MESHCONST_MESHVOLUME, MESHCONST_OPTSURFACE, MESHCONST_OPTVOLUME,
};
use netgen_meshing::improve2::MeshOptimize2d;
use netgen_meshing::meshfunc::{check_overlapping_boundary, mesh_volume, optimize_volume, remove_illegal_elements};
use netgen_meshing::meshing2::{ChartError, Meshing2, Meshing2Chart};
use netgen_meshing::meshing3::Meshing3Result;
use netgen_meshing::params::MeshingParameters;

use crate::geom::StlGeometry;
use crate::tool::StlParameters;

/// Result of STL surface meshing (`MESHING3_RESULT` values).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StlMeshingResult {
    /// Success (`MESHING3_OK`).
    Ok,
    /// Gave up after 20 outer trials (`MESHING3_OUTERSTEPSEXCEEDED`).
    OuterStepsExceeded,
    /// The surface mesh overlaps itself (`MESHING3_BADSURFACEMESH`).
    BadSurfaceMesh,
}

/// Analyses the geometry: edges, atlas, faces, lines, and one face
/// descriptor per face (`STLMeshing`).
pub fn stl_meshing(geom: &mut StlGeometry, mesh: &mut Mesh, mparam: &MeshingParameters, stlpar: &StlParameters) {
    geom.clear();
    geom.build_edges(stlpar);
    geom.make_atlas(mesh, mparam, stlpar);
    geom.calc_face_nums();
    geom.add_face_edges();
    geom.link_edges(stlpar);
    mesh.clear_face_descriptors();
    for i in 1..=geom.n_faces() {
        mesh.add_face_descriptor(FaceRegion::new(i, 1, 0, 0));
    }
}

/// Divides the lines by the mesh size into mesh segments, both
/// orientations for lines between two triangles (`STLFindEdges`).
fn stl_find_edges(geom: &mut StlGeometry, mesh: &mut Mesh, mparam: &MeshingParameters, stlparam: &StlParameters) {
    let h = mparam.maxh;
    geom.restrict_local_h(mesh, h, stlparam, mparam);
    let mut meshpoints: Vec<Point3> = Vec::new();
    let mut meshlines = Vec::new();
    for i in 1..=geom.n_lines() {
        meshlines.push(geom.line(i).mesh(&geom.points, &mut meshpoints, mesh));
    }
    for p in &meshpoints {
        mesh.add_point(*p);
    }
    for (i, line) in meshlines.iter().enumerate() {
        let i = i as i32 + 1;
        let lt = line.left_trig(1);
        let rt = line.right_trig(1);
        let left_face = geom.triangle(lt).facenum;
        let right_face = if rt != 0 { geom.triangle(rt).facenum } else { -1 };
        let mut ed_left = EdgeRegion::default();
        ed_left.set_edgenr(i);
        ed_left.set_surfnr(0, left_face);
        if rt != 0 {
            ed_left.set_surfnr(1, right_face);
        }
        let edsi_left = mesh.add_edge_descriptor(ed_left);
        mesh.edge_descriptor_mut(edsi_left)
            .unwrap_or_else(|| unreachable!())
            .set_index(FaceRegionIndex::from_nr1(left_face));
        let edsi_right = if rt != 0 {
            let mut ed_right = EdgeRegion::default();
            ed_right.set_edgenr(i);
            ed_right.set_surfnr(0, right_face);
            ed_right.set_surfnr(1, left_face);
            let e = mesh.add_edge_descriptor(ed_right);
            mesh.edge_descriptor_mut(e)
                .unwrap_or_else(|| unreachable!())
                .set_index(FaceRegionIndex::from_nr1(right_face));
            e
        } else {
            edsi_left
        };
        for j in 1..=line.ns() {
            let (p1, p2) = line.seg(j);
            if j == 2 && line.ns() == 2 {
                let (oldp1, oldp2) = line.seg(1);
                if oldp1 == p2 && oldp2 == p1 {
                    // don't use the second segment
                    continue;
                }
            }
            let trig1 = line.left_trig(j);
            let trig2 = line.right_trig(j);
            let trig1b = line.left_trig(j + 1);
            let trig2b = line.right_trig(j + 1);
            let mut seg = Segment::new(PointIndex::from_nr1(p1), PointIndex::from_nr1(p2));
            seg.epgeominfo_mut(0).dist = line.dist(j);
            seg.epgeominfo_mut(1).dist = line.dist(j + 1);
            seg.epgeominfo_mut(0).gi.trignum = trig1;
            seg.epgeominfo_mut(1).gi.trignum = trig1b;
            let pt = |pi: PointIndex| *mesh.points()[pi.idx().expect("invalid point")].point();
            assert!(dist(&pt(seg[0]), &pt(seg[1])) >= 1e-10, "Line segment of length 0");
            seg.set_index(edsi_left);
            mesh.add_segment(seg);
            if trig2 != 0 {
                let mut seg2 = Segment::new(PointIndex::from_nr1(p2), PointIndex::from_nr1(p1));
                seg2.epgeominfo_mut(0).dist = line.dist(j + 1);
                seg2.epgeominfo_mut(1).dist = line.dist(j);
                seg2.epgeominfo_mut(0).gi.trignum = trig2b;
                seg2.epgeominfo_mut(1).gi.trignum = trig2;
                seg2.set_index(edsi_right);
                mesh.add_segment(seg2);
            }
        }
    }
}

/// The surface meshing chart of STL geometries (`MeshingSTLSurface`): the
/// plane of the chart of the base line's triangle.
struct StlSurfaceChart<'g> {
    geom: &'g StlGeometry,
    p1: Point3,
    ex: Vec3,
    ey: Vec3,
}

impl StlSurfaceChart<'_> {
    fn meshchart(&self) -> i32 {
        self.geom.meshchart.get()
    }

    /// Chart coordinates (`ToPlane` without the chart check).
    fn to_plane(&self, locpoint: &Point3, h: f64) -> Point2 {
        let p1p = *locpoint - self.p1;
        Point2::new((p1p * self.ex) / h, (p1p * self.ey) / h)
    }

    /// `FromPlane`: the point projected onto the chart; `true` on failure.
    fn plane_to_surface(&self, plainpoint: &Point2, h: f64) -> (Point3, bool) {
        let p1p = (h * plainpoint[0]) * self.ex + (h * plainpoint[1]) * self.ey;
        let mut locpoint = self.p1 + p1p;
        let rv = self.geom.project(&mut locpoint);
        (locpoint, rv == 0)
    }
}

impl Meshing2Chart for StlSurfaceChart<'_> {
    /// `DefineTransformation` / `DefineTangentialPlane`.
    fn define_transformation(
        &mut self,
        ap1: Point3,
        ap2: Point3,
        gi1: &PointGeomInfo,
        _gi2: &PointGeomInfo,
    ) -> Result<(), ChartError> {
        let trig = gi1.trignum;
        let geom = self.geom;
        self.p1 = ap1;
        let mut p2 = ap2;
        let meshchart = geom.chart_nr(trig);
        geom.meshchart.set(meshchart);
        let mut nv = geom.chart(meshchart).normal();
        nv /= nv.length();
        geom.meshtrignv.set(nv);
        geom.triangle(trig).project_in_plain_dir(&geom.points, &nv, &mut p2);
        let mut ez = nv;
        ez /= ez.length();
        let mut ex = p2 - self.p1;
        ex -= (ex * ez) * ez;
        ex /= ex.length();
        self.ex = ex;
        self.ey = ez.cross(&ex);
        Ok(())
    }

    /// `TransformToPlain` / `ToPlane` with the chart check.
    fn transform_to_plain(&self, locpoint: &Point3, geominfo: &MultiPointGeomInfo, h: f64) -> (Point2, i32) {
        let mut foundinchart = false;
        for gi in &geominfo.0 {
            if gi.trignum == 0 {
                break;
            }
            if self.geom.trig_is_in_oc(gi.trignum, self.meshchart()) {
                foundinchart = true;
                break;
            }
        }
        (self.to_plane(locpoint, h), if foundinchart { 0 } else { -1 })
    }

    fn transform_from_plain(&self, plainpoint: &Point2, gi: &mut PointGeomInfo, h: f64) -> Point3 {
        self.try_transform_from_plain(plainpoint, gi, h).0
    }

    fn try_transform_from_plain(&self, plainpoint: &Point2, gi: &mut PointGeomInfo, h: f64) -> (Point3, bool) {
        let (locpoint, err) = self.plane_to_surface(plainpoint, h);
        self.compute_point_geom_info(&locpoint, gi);
        (locpoint, err)
    }

    fn is_line_vertex_on_chart(&self, _p1: &Point3, _p2: &Point3, _endpoint: usize, gi: &PointGeomInfo) -> bool {
        self.geom.trig_is_in_oc(gi.trignum, self.meshchart())
    }

    /// `GetChartBoundary` / `GetMeshChartBoundary`: the outer limit of the
    /// chart.
    fn chart_boundary(&self, h: f64) -> (Vec<Point2>, Vec<Point3>, Vec<[usize; 2]>) {
        let chart = self.geom.chart(self.meshchart());
        let mut points = Vec::new();
        let mut points3d = Vec::new();
        let mut lines = Vec::new();
        let mut ha: HashMap<i32, usize> = HashMap::new();
        for seg in chart.olimit() {
            let mut i2 = [0; 2];
            for j in 0..2 {
                let pi = seg[j];
                let lpi = match ha.get(&pi) {
                    Some(&l) => l,
                    None => {
                        let p3d = self.geom.point(pi);
                        points3d.push(p3d);
                        points.push(self.to_plane(&p3d, h));
                        ha.insert(pi, points.len());
                        points.len()
                    }
                };
                i2[j] = lpi;
            }
            lines.push(i2);
        }
        (points, points3d, lines)
    }

    fn choose_chart_point_geom_info(&self, mpgi: &MultiPointGeomInfo, pgi: &mut PointGeomInfo) -> bool {
        for gi in &mpgi.0 {
            if self.geom.trig_is_in_oc(gi.trignum, self.meshchart()) {
                *pgi = *gi;
                return false;
            }
        }
        pgi.trignum = 1;
        true
    }

    fn compute_point_geom_info(&self, p: &Point3, gi: &mut PointGeomInfo) -> bool {
        let mut hp = *p;
        gi.trignum = self.geom.project(&mut hp);
        gi.trignum == 0
    }

    fn belongs_to_active_chart(&self, _p: &Point3, gi: &PointGeomInfo) -> bool {
        self.geom.trig_is_in_oc(gi.trignum, self.meshchart())
    }
}

/// Meshes the faces with open segments once (`STLSurfaceMeshing1`).
fn stl_surface_meshing1(geom: &StlGeometry, mesh: &mut Mesh, mparam: &MeshingParameters) {
    let h = mparam.maxh;
    mesh.find_open_segments(0);
    let spiralps: Vec<i32> = (1..=geom.np()).filter(|&i| geom.spiral_point(i)).collect();
    let mut imeshsp: Vec<PointIndex> = Vec::new();
    let mut ispiral_point: Vec<i32> = Vec::new();
    for (k, mp) in mesh.points().iter().enumerate() {
        for &sp in &spiralps {
            if netgen_gprim::dist2(&geom.point(sp), mp.point()) < 1e-20 {
                imeshsp.push(PointIndex::from_usize(k));
                ispiral_point.push(sp);
                break;
            }
        }
    }
    let nfd = mesh.nfd();
    let mut compress = vec![0; mesh.points().len()];
    let mut opensegments: Vec<Vec<usize>> = vec![Vec::new(); nfd];
    for (i, &fdi) in mesh.opensegment_faces.iter().enumerate() {
        assert!(fdi >= 1 && fdi as usize <= nfd, "segment index {fdi} out of range [1, {nfd}]");
        opensegments[fdi as usize - 1].push(i);
    }
    let bb = geom.bounding_box();
    let bbox = Box3d::from_points(bb.pmin(), bb.pmax());
    for fnr in 1..=nfd {
        let segs = &opensegments[fnr - 1];
        if segs.is_empty() {
            continue;
        }
        let chart = StlSurfaceChart { geom, p1: Point3::default(), ex: Vec3::default(), ey: Vec3::default() };
        let mut meshing = Meshing2::with_chart(Box::new(chart), mparam, &bbox);
        let mut icompress: Vec<PointIndex> = Vec::new();
        let mut cntused = 0;
        for &pi in &imeshsp {
            cntused += 1;
            compress[pi.idx().expect("invalid point")] = cntused;
            icompress.push(pi);
        }
        for &i in segs {
            let seg = mesh.opensegments[i];
            for j in 0..2 {
                let k = seg[j].idx().expect("invalid point");
                if compress[k] == 0 {
                    cntused += 1;
                    compress[k] = cntused;
                    icompress.push(seg[j]);
                }
            }
        }
        for (hi, &pi) in icompress.iter().enumerate() {
            let p = *mesh.points()[pi.idx().expect("invalid point")].point();
            if hi < ispiral_point.len() {
                let sp = ispiral_point[hi];
                let mut mgi = MultiPointGeomInfo::default();
                for j in 1..=geom.n_trigs_per_point(sp) {
                    let gi = PointGeomInfo { trignum: geom.trig_per_point(sp, j), ..PointGeomInfo::default() };
                    mgi.add(&gi);
                }
                meshing.add_point(p, pi, Some(&mgi), true);
            } else {
                meshing.add_point(p, pi, None, true);
            }
        }
        for &i in segs {
            let seg = mesh.opensegments[i];
            meshing.add_boundary_element(seg[0], seg[1], &seg.epgeominfo(0).gi, &seg.epgeominfo(1).gi);
        }
        meshing.generate_mesh(mesh, mparam, h, fnr as i32, 1);
        for pi in &icompress {
            compress[pi.idx().expect("invalid point")] = 0;
        }
    }
    mesh.calc_surfaces_of_node();
}

/// Splits the segments of `opensegs` at their arc length middle on the
/// geometry line, restricting the mesh size to the new halves.
fn split_open_segments(geom: &StlGeometry, mesh: &mut Mesh, opensegs: &HashSet<(PointIndex, PointIndex)>) {
    let nsegold = mesh.segments().len();
    let mut newpht: HashMap<(PointIndex, PointIndex), PointIndex> = HashMap::new();
    let pt = |m: &Mesh, pi: PointIndex| *m.points()[pi.idx().expect("invalid point")].point();
    for i in 0..nsegold {
        let seg = mesh.segments()[i];
        let i2 = if seg[0] < seg[1] { (seg[0], seg[1]) } else { (seg[1], seg[0]) };
        if !opensegs.contains(&i2) {
            continue;
        }
        let newgi = EdgePointGeomInfo {
            dist: 0.5 * (seg.epgeominfo(0).dist + seg.epgeominfo(1).dist),
            ..EdgePointGeomInfo::default()
        };
        let edgenr = mesh.edge_descriptor(seg.index()).expect("edge descriptor").edgenr();
        let newpi = match newpht.get(&i2) {
            Some(&p) => p,
            None => {
                let (newp, _) = geom.line(edgenr).point_in_dist(&geom.points, newgi.dist);
                let p = mesh.add_point(newp);
                newpht.insert(i2, p);
                p
            }
        };
        let mut nseg1 = seg;
        let mut nseg2 = seg;
        nseg1[1] = newpi;
        *nseg1.epgeominfo_mut(1) = newgi;
        nseg2[0] = newpi;
        *nseg2.epgeominfo_mut(0) = newgi;
        *mesh.segment_mut(SegmentIndex::from_usize(i)).unwrap_or_else(|| unreachable!()) = nseg1;
        mesh.add_segment(nseg2);
        for s in [nseg1, nseg2] {
            let (a, b) = (pt(mesh, s[0]), pt(mesh, s[1]));
            mesh.restrict_local_h(center2(&a, &b), dist(&a, &b), 1);
        }
    }
}

fn open_segment_set(mesh: &Mesh) -> HashSet<(PointIndex, PointIndex)> {
    mesh.opensegments.iter().map(|s| if s[0] < s[1] { (s[0], s[1]) } else { (s[1], s[0]) }).collect()
}

/// Meshes the surface: repeated face meshing with repairs until the mesh
/// is closed, refining open segments where it fails, then removing
/// overlapping and inverted elements (`STLSurfaceMeshing`).
pub fn stl_surface_meshing(
    geom: &mut StlGeometry,
    mesh: &mut Mesh,
    mparam: &MeshingParameters,
    stlparam: &StlParameters,
) -> StlMeshingResult {
    // PrepareSurfaceMeshing
    geom.meshchart.set(-1);
    if mesh.segments().is_empty() {
        stl_find_edges(geom, mesh, mparam, stlparam);
    }
    let geom: &StlGeometry = geom;
    let mut outercnt = 20;
    loop {
        outercnt -= 1;
        if outercnt <= 0 {
            return StlMeshingResult::OuterStepsExceeded;
        }
        mesh.find_open_segments(0);
        let mut nopen = mesh.opensegments.len();
        if nopen > 0 {
            let mut trialcnt = 0;
            while nopen > 0 && trialcnt <= 5 {
                trialcnt += 1;
                stl_surface_meshing1(geom, mesh, mparam);
                mesh.find_open_segments(0);
                nopen = mesh.opensegments.len();
                mesh.find_illegal_trigs();
                if nopen > 0 {
                    let mut optmesh = MeshOptimize2d::new(mesh, geom);
                    optmesh.set_face_index(FaceRegionIndex::INVALID);
                    optmesh.set_metric_weight(0.0);
                    optmesh.mesh().calc_surfaces_of_node();
                    optmesh.edge_swapping(false);
                    optmesh.improve_mesh(mparam);
                }
                mesh.compress();
                mesh.find_open_segments(0);
                nopen = mesh.opensegments.len();
                if trialcnt <= 5 && nopen > 0 {
                    mesh.remove_one_layer_surface_elements();
                    if trialcnt >= 4 {
                        mesh.find_open_segments(0);
                        mesh.remove_one_layer_surface_elements();
                        mesh.find_open_segments(0);
                        nopen = mesh.opensegments.len();
                    }
                }
            }
            if nopen > 0 {
                mesh.find_open_segments(0);
                mesh.find_open_segments(0);
                mesh.remove_one_layer_surface_elements();
                mesh.find_open_segments(0);
                mesh.remove_one_layer_surface_elements();
                let openseght = open_segment_set(mesh);
                mesh.find_open_segments(0);
                mesh.remove_one_layer_surface_elements();
                mesh.find_open_segments(0);
                mesh.remove_one_layer_surface_elements();
                split_open_segments(geom, mesh, &openseght);
            }
            // nopen = -1: mesh again
            continue;
        }

        // the mesh is closed, verify it
        check_overlapping_boundary(mesh);
        let mut refpts: Vec<Point3> = Vec::new();
        let mut refh: Vec<f64> = Vec::new();
        let pt = |m: &Mesh, pi: PointIndex| *m.points()[pi.idx().expect("invalid point")].point();
        for k in 0..mesh.surface_elements().len() {
            let el = mesh.surface_elements()[k];
            if el.flags.badel {
                for j in 0..3 {
                    let p = pt(mesh, el[j]);
                    refpts.push(p);
                    refh.push(mesh.get_h(p, 1) / 2.);
                }
                mesh.surface_element_mut(SurfaceElementIndex::from_usize(k)).unwrap_or_else(|| unreachable!()).delete();
            }
        }
        for k in 0..mesh.surface_elements().len() {
            let el = mesh.surface_elements()[k];
            if el.is_deleted() || !el[0].is_valid() {
                continue;
            }
            let (a, b, c) = (pt(mesh, el[0]), pt(mesh, el[1]), pt(mesh, el[2]));
            let n = (b - a).cross(&(c - a));
            let ng = geom.triangle(el.geominfo()[0].trignum).normal();
            if n * ng < 0.0 {
                refpts.push(a);
                refh.push(mesh.get_h(a, 1) / 2.);
                mesh.surface_element_mut(SurfaceElementIndex::from_usize(k)).unwrap_or_else(|| unreachable!()).delete();
            }
        }
        for (p, h) in refpts.iter().zip(&refh) {
            mesh.restrict_local_h(*p, *h, 1);
        }
        mesh.remove_one_layer_surface_elements();
        let openseght = open_segment_set(mesh);
        mesh.find_open_segments(0);
        mesh.remove_one_layer_surface_elements();
        mesh.find_open_segments(0);
        split_open_segments(geom, mesh, &openseght);
        mesh.compress();
        mesh.find_open_segments(0);
        nopen = mesh.opensegments.len();
        if nopen == 0 {
            break;
        }
    }
    if check_overlapping_boundary(mesh) {
        return StlMeshingResult::BadSurfaceMesh;
    }
    mesh.compress();
    mesh.calc_surfaces_of_node();
    StlMeshingResult::Ok
}

/// Optimizes the surface mesh: `mp.optsteps2d` times the steps of
/// `mp.optimize2d` on all faces at once (`STLSurfaceOptimization`).
pub fn stl_surface_optimization(geom: &mut StlGeometry, mesh: &mut Mesh, mparam: &MeshingParameters) {
    {
        let g: &StlGeometry = geom;
        let mut optmesh = MeshOptimize2d::new(mesh, g);
        optmesh.set_face_index(FaceRegionIndex::INVALID);
        optmesh.set_metric_weight(mparam.elsizeweight);
        for _ in 0..mparam.optsteps2d {
            for step in mparam.optimize2d.chars() {
                optmesh.mesh().calc_surfaces_of_node();
                match step {
                    's' => optmesh.edge_swapping(false),
                    'S' => optmesh.edge_swapping(true),
                    'm' => optmesh.improve_mesh(mparam),
                    'c' => optmesh.combine_improve(),
                    _ => {}
                }
            }
        }
    }
    geom.surfaceoptimized = true;
    mesh.compress();
    mesh.calc_surfaces_of_node();
}

fn set_local_h_box(geom: &StlGeometry, mesh: &mut Mesh, grading: f64) {
    let bb = geom.bounding_box();
    let ten = Vec3::splat(10.0);
    mesh.set_local_h_box(*bb.pmin() - ten, *bb.pmax() + ten, grading, 1);
}

/// Meshes an STL geometry up to step `mparam.perfstepsend`
/// (`STLGeometry::GenerateMesh` / `STLMeshingDummy`); `None` if a step
/// failed (upstream returns 0 either way).
pub fn generate_mesh(
    geom: &mut StlGeometry,
    mesh: &mut Mesh,
    mparam: &MeshingParameters,
    stlparam: &StlParameters,
) -> Option<()> {
    if mparam.perfstepsstart > mparam.perfstepsend {
        return Some(());
    }
    geom.terminate = false;
    let mut success = true;
    if mparam.perfstepsstart <= MESHCONST_MESHEDGES {
        *mesh = Mesh::new();
        mesh.geomtype = GeomType::STL;
        mesh.set_global_h(mparam.maxh);
        set_local_h_box(geom, mesh, mparam.grading);
        if mparam.uselocalh {
            for mspnt in &mparam.meshsize_points {
                mesh.restrict_local_h(mspnt.pnt, mspnt.h, 1);
            }
        }
        success = false;
        stl_meshing(geom, mesh, mparam, stlparam);
        geom.edgesfound = true;
        geom.surfacemeshed = false;
        geom.surfaceoptimized = false;
        geom.volumemeshed = false;
    }
    if mparam.perfstepsstart <= MESHCONST_MESHSURFACE && mparam.perfstepsend >= MESHCONST_MESHSURFACE {
        if !geom.edgesfound || geom.surfacemeshed {
            return None;
        }
        success = false;
        if stl_surface_meshing(geom, mesh, mparam, stlparam) == StlMeshingResult::Ok {
            geom.surfacemeshed = true;
            geom.surfaceoptimized = false;
            geom.volumemeshed = false;
            success = true;
        }
    }
    if !success {
        return Some(());
    }
    if mparam.perfstepsstart <= MESHCONST_OPTSURFACE && mparam.perfstepsend >= MESHCONST_OPTSURFACE {
        if !geom.edgesfound || !geom.surfacemeshed {
            return None;
        }
        stl_surface_optimization(geom, mesh, mparam);
        if stlparam.recalc_h_opt {
            set_local_h_box(geom, mesh, mparam.grading);
            mesh.calc_local_h_from_surface_curvature(mparam.grading, stlparam.resthsurfmeshcurvfac, 1);
            let mut mpar = mparam.clone();
            mpar.optimize2d = "cmsmSm".into();
            stl_surface_optimization(geom, mesh, &mpar);
        }
        geom.surfaceoptimized = true;
    }
    if geom.is_surface_stl() {
        return Some(());
    }
    if mparam.perfstepsstart <= MESHCONST_MESHVOLUME && mparam.perfstepsend >= MESHCONST_MESHVOLUME {
        if geom.volumemeshed || !geom.edgesfound || !geom.surfacemeshed {
            return None;
        }
        mesh.find_open_elements(0);
        check_overlapping_boundary(mesh);
        if stlparam.recalc_h_opt {
            set_local_h_box(geom, mesh, mparam.grading);
            mesh.calc_local_h(mparam.grading, 1);
        }
        match mesh_volume(mparam, mesh) {
            Meshing3Result::Ok => {
                remove_illegal_elements(mesh, 0);
                geom.volumemeshed = true;
            }
            _ => return None,
        }
    }
    if mparam.perfstepsstart <= MESHCONST_OPTVOLUME && mparam.perfstepsend >= MESHCONST_OPTVOLUME {
        if !geom.edgesfound || !geom.surfacemeshed || !geom.volumemeshed {
            return None;
        }
        optimize_volume(mparam, mesh);
    }
    Some(())
}
