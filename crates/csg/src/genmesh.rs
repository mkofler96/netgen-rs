//! Mesh generation of CSG geometries (`genmesh.cpp`): special points,
//! edges, surfaces and volume.

use netgen_gprim::{BBox, Box3d, BoxSphere, Point3, Vec3};
use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::{Element0d, PointGeomInfo, PointType, Segment};
use netgen_mesh::index::{EdgeRegionIndex, FaceRegionIndex, PointIndex, SurfaceElementIndex, VertexRegionIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::Mesh;
use netgen_meshing::basegeom::{
    MESHCONST_ANALYSE, MESHCONST_MESHEDGES, MESHCONST_MESHSURFACE, MESHCONST_MESHVOLUME, MESHCONST_OPTSURFACE,
    MESHCONST_OPTVOLUME,
};
use netgen_meshing::improve2::MeshOptimize2d;
use netgen_meshing::meshfunc::{mesh_volume, optimize_volume, remove_illegal_elements};
use netgen_meshing::meshing2::{Meshing2, Meshing2Result};
use netgen_meshing::meshing3::Meshing3Result;
use netgen_meshing::params::MeshingParameters;

use crate::meshsurf::CsgSurfaceChart;

use crate::csgeom::{CsGeometry, SingularEdgeSpec};
use crate::edgeflw::{EdgeCalculation, EdgeError};
use crate::specpoin::{LayerPoint, SpecPointError, SpecialPoint, SpecialPointCalculation};
use netgen_gprim::math::libm;

/// An error of CSG mesh generation.
#[derive(Debug, Clone)]
pub enum CsgMeshError {
    /// Special point calculation failed.
    SpecPoints(SpecPointError),
    /// Edge calculation failed.
    Edges(EdgeError),
    /// Surface meshing failed.
    Surface,
    /// Volume meshing failed.
    Volume,
    /// A feature not ported yet.
    Unsupported(String),
}

impl std::fmt::Display for CsgMeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::SpecPoints(e) => write!(f, "{e}"),
            Self::Edges(e) => write!(f, "{e}"),
            Self::Surface => write!(f, "Problem in Surface mesh generation"),
            Self::Volume => write!(f, "Problem in volume mesh generation"),
            Self::Unsupported(s) => write!(f, "not supported yet: {s}"),
        }
    }
}

impl std::error::Error for CsgMeshError {}

impl From<SpecPointError> for CsgMeshError {
    fn from(e: SpecPointError) -> Self {
        Self::SpecPoints(e)
    }
}

impl From<EdgeError> for CsgMeshError {
    fn from(e: EdgeError) -> Self {
        Self::Edges(e)
    }
}

/// Writes the surfaces after the mesh (`CSGeometry::SaveSurfaces`).
pub fn save_surfaces(geom: &CsGeometry, out: &mut Ostream) {
    if !geom.singfaces.is_empty() || !geom.singedges.is_empty() || !geom.singpoints.is_empty() {
        return;
    }
    out.s("csgsurfaces ").i(geom.n_surf() as i64).s("\n");
    for i in 0..geom.n_surf() {
        // a spline surface: its base and cuts, and (like upstream) nothing
        // after it
        if let Some(ss) = geom.surface(i).as_any().downcast_ref::<crate::splinesurface::SplineSurface>() {
            for (classname, coeffs) in ss.mesh_file_data() {
                out.s(classname).s(" ").i(coeffs.len() as i64).s("\n");
                for c in coeffs {
                    out.f(c).s(" ");
                }
                out.s("\n");
            }
            return;
        }
        let (classname, coeffs) = geom.surface(i).primitive_data().expect("one-surface primitive");
        out.s(classname).s(" ");
        out.i(coeffs.len() as i64).s("\n");
        for c in coeffs {
            out.f(c).s(" ");
        }
        out.s("\n");
    }
}

/// The state kept between the meshing stages.
#[derive(Default)]
struct State {
    specpoints: Vec<SpecialPoint>,
    spoints: Vec<LayerPoint>,
}

/// `FindPoints`
fn find_points(geom: &mut CsGeometry, st: &mut State, mesh: &mut Mesh) -> Result<(), CsgMeshError> {
    mesh.pointelements.clear();
    for i in 0..geom.userpoints.len() {
        let up = geom.userpoints[i].clone();
        let pnum = mesh.add_point(up.p);
        let rf = geom.userpoints_ref_factor[i];
        mesh.points_mut().last_mut().expect("point").set_singularity(rf);
        mesh.add_locked_point(pnum);
        let index = up.index;
        if index == -1 {
            return Err(CsgMeshError::Unsupported("named user points".into()));
        }
        mesh.pointelements.push(Element0d { pnum, name: String::new(), index: VertexRegionIndex::from_nr1(index) });
    }
    let ideps = geom.id_eps();
    let mut spc = SpecialPointCalculation::new(geom);
    spc.set_id_eps(ideps);
    if st.spoints.is_empty() {
        st.spoints = spc.calc_special_points()?;
    }
    st.specpoints = spc.analyze_special_points(&mut st.spoints);
    Ok(())
}

/// `FindEdges`
fn find_edges(
    geom: &mut CsGeometry,
    mesh: &mut Mesh,
    st: &mut State,
    mparam: &MeshingParameters,
    setmeshsize: bool,
) -> Result<(), CsgMeshError> {
    for i in 0..geom.identifications.len() {
        if let Some(d) = geom.identifications[i].domain() {
            let sol = geom.toplevelobjects[d].solid.clone();
            let hbox = BoxSphere::new(*geom.bounding_box());
            let surfs = geom.independent_surface_indices_in_box(&sol, &hbox);
            geom.identifications[i].set_domain_surfaces(surfs);
        }
    }
    let ideps = geom.id_eps();
    let seg_seginfo = {
        let mut ec = EdgeCalculation::new(geom, &mut st.specpoints, mparam);
        ec.set_id_eps(ideps);
        ec.calc(mparam.maxh, mesh)?;
        ec.seg_seginfo
    };
    for i in 0..geom.singedges.len() {
        let points = singular_edge_find_points(geom, i, mesh);
        if setmeshsize {
            let globalh = 10. * geom.bounding_box().diam();
            singular_edge_set_mesh_size(&geom.singedges[i], &points, mesh, globalh);
        }
    }
    for i in 0..geom.singpoints.len() {
        singular_point_find_points(geom, i, mesh);
    }
    for edi in 0..mesh.edge_descriptors().len() {
        let ed = mesh.edge_descriptors()[edi].clone();
        let surf_rep = ed.index().nr1();
        let mut ok = 0;
        for (k, fd) in mesh.face_descriptors().iter().enumerate() {
            if fd.surfnr() == surf_rep
                && fd.domain_in() == ed.domain_in() + 1
                && fd.domain_out() == ed.domain_out() + 1
                && fd.tlosurface() == ed.tlosurface() + 1
            {
                ok = k as i32 + 1;
            }
        }
        if ok == 0 {
            ok = mesh
                .add_face_descriptor(FaceRegion::new(
                    surf_rep,
                    ed.domain_in() + 1,
                    ed.domain_out() + 1,
                    ed.tlosurface() + 1,
                ))
                .nr1();
        }
        mesh.edge_descriptors_mut()[edi].set_index(FaceRegionIndex::from_nr1(ok));
    }
    if !geom.identifications.is_empty() {
        for i in 0..geom.identifications.len() {
            geom.identifications[i].identify_points(geom, mesh);
        }
        for i in 0..geom.identifications.len() {
            let faces = geom.identifications[i].identify_faces(geom, mesh);
            geom.identifications[i].identfaces = faces;
        }
    }
    // The intersecting edge check only looks at segments with nonzero
    // seg_seginfo, which `EdgeCalculation::calc` resets to zero.
    debug_assert!(seg_seginfo.iter().all(|&s| s == 0));
    Ok(())
}

/// `SingularEdge::FindPointsOnEdge`: marks the segments between the two
/// solids singular and returns their points.
fn singular_edge_find_points(geom: &CsGeometry, nr: usize, mesh: &mut Mesh) -> Vec<Point3> {
    let se = &geom.singedges[nr];
    let rep = |v: Vec<i32>| -> Vec<i32> { v.into_iter().map(|s| geom.surface_class_representant(s)).collect() };
    let si1 = rep(se.sol1.surface_indices(&geom.prims));
    let si2 = rep(se.sol2.surface_indices(&geom.prims));
    let mut points = Vec::new();
    for si in 0..mesh.segments().len() {
        let seg = mesh.segments()[si];
        let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor").clone();
        if se.domnr != -1 && se.domnr != ed.domain_in() && se.domnr != ed.domain_out() {
            continue;
        }
        let surfi1 = geom.surface_class_representant(ed.surfnr(0));
        let surfi2 = geom.surface_class_representant(ed.surfnr(1));
        if (si1.contains(&surfi1) && si2.contains(&surfi2)) || (si1.contains(&surfi2) && si2.contains(&surfi1)) {
            let pt = |pi: PointIndex| *mesh.points()[pi.idx().expect("point")].point();
            points.push(pt(seg[0]));
            points.push(pt(seg[1]));
            let edm = mesh.edge_descriptor_mut(seg.index()).expect("edge descriptor");
            edm.set_sing_edge_left(se.factor);
            edm.set_sing_edge_right(se.factor);
        }
    }
    points
}

/// `SingularEdge::SetMeshSize` (with `beta = 1`).
fn singular_edge_set_mesh_size(se: &SingularEdgeSpec, points: &[Point3], mesh: &mut Mesh, globalh: f64) {
    let beta: f64 = 1.0;
    let mut hloc = libm::pow(globalh, 1.0 / beta);
    if se.maxhinit > 0.0 && se.maxhinit < hloc {
        hloc = se.maxhinit;
        if points.len() > 1 {
            for i in 0..points.len() - 1 {
                mesh.restrict_local_h_line(points[i], points[i + 1], hloc, 1);
            }
        } else {
            for p in points {
                mesh.restrict_local_h(*p, hloc, 1);
            }
        }
    } else {
        for p in points {
            mesh.restrict_local_h(*p, hloc, 1);
        }
    }
}

/// `SingularPoint::FindPoints`: marks fixed points on three solids'
/// boundaries with at least three surfaces singular.
fn singular_point_find_points(geom: &mut CsGeometry, nr: usize, mesh: &mut Mesh) {
    let sols = geom.singpoints[nr].sols.clone();
    let factor = geom.singpoints[nr].factor;
    let mut surfk = Vec::new();
    for k in 0..mesh.points().len() {
        if mesh.points()[k].typ() != PointType::Fixed {
            continue;
        }
        let p = *mesh.points()[k].point();
        let prims = &geom.prims;
        if !sols.iter().all(|s| s.is_in(prims, &p, 1e-6) && !s.is_strict_in(prims, &p, 1e-6)) {
            continue;
        }
        let mut surf: Vec<i32> = Vec::new();
        for solk in &sols {
            let Some(tansol) = solk.tangential_solid(&geom.prims, &p, &mut surfk, 1e-3) else {
                continue;
            };
            let d = Vec3::new(1e-3, 1e-3, 1e-3);
            let b = BoxSphere::new(BBox::new(p - d, p + d));
            surfk = geom.surface_indices_in_box_raw(&tansol, &b);
            for s in &surfk {
                if !surf.contains(s) {
                    surf.push(*s);
                }
            }
        }
        if surf.len() < 3 {
            continue;
        }
        mesh.points_mut()[k].set_singularity(factor);
    }
}

/// Meshes a CSG geometry up to step `mparam.perfstepsend`
/// (`CSGGenerateMesh`).
pub fn generate_mesh(geom: &mut CsGeometry, mesh: &mut Mesh, mparam: &MeshingParameters) -> Result<(), CsgMeshError> {
    let mut st = State::default();
    if mparam.perfstepsstart <= MESHCONST_ANALYSE {
        mesh.delete_mesh();
        mesh.set_global_h(mparam.maxh);
        mesh.set_minimal_h(mparam.minh);
        let maxhdom: Vec<f64> = geom.toplevelobjects.iter().map(|t| t.maxh).collect();
        mesh.set_max_h_domain(&maxhdom);
        if mparam.uselocalh {
            let maxsize = geom.max_size();
            mesh.set_local_h_box(
                Point3::new(-maxsize, -maxsize, -maxsize),
                Point3::new(maxsize, maxsize, maxsize),
                mparam.grading,
                1,
            );
            for mspnt in &mparam.meshsize_points {
                mesh.restrict_local_h(mspnt.pnt, mspnt.h, mspnt.layer);
            }
        }
        st.spoints.clear();
        find_points(geom, &mut st, mesh)?;
    }
    if mparam.perfstepsend <= MESHCONST_ANALYSE {
        return Ok(());
    }
    if mparam.perfstepsstart <= MESHCONST_MESHEDGES {
        find_edges(geom, mesh, &mut st, mparam, true)?;
        if mparam.uselocalh {
            mesh.calc_local_h(mparam.grading, 1);
            mesh.delete_mesh();
            find_points(geom, &mut st, mesh)?;
            find_edges(geom, mesh, &mut st, mparam, true)?;
            mesh.delete_mesh();
            find_points(geom, &mut st, mesh)?;
            find_edges(geom, mesh, &mut st, mparam, false)?;
        }
    }
    if mparam.perfstepsend <= MESHCONST_MESHEDGES {
        return Ok(());
    }
    let mut mp = mparam.clone();
    if mp.perfstepsstart <= MESHCONST_MESHSURFACE {
        mesh_surface(geom, mesh, &mut mp)?;
        mesh.calc_surfaces_of_node();
    }
    if mp.perfstepsend <= MESHCONST_OPTSURFACE {
        return Ok(());
    }
    if mp.perfstepsstart <= MESHCONST_MESHVOLUME {
        for (i, tlo) in geom.toplevelobjects.iter().enumerate() {
            mesh.set_material(i as i32 + 1, &tlo.material);
        }
        if mesh_volume(&mp, mesh) != Meshing3Result::Ok {
            return Err(CsgMeshError::Volume);
        }
        remove_illegal_elements(mesh, 0);
    }
    if mp.perfstepsend <= MESHCONST_MESHVOLUME {
        return Ok(());
    }
    if mp.perfstepsstart <= MESHCONST_OPTVOLUME {
        optimize_volume(&mp, mesh);
    }
    mesh.order_elements();
    Ok(())
}

/// `MeshSurface`
fn mesh_surface(geom: &mut CsGeometry, mesh: &mut Mesh, mparam: &mut MeshingParameters) -> Result<(), CsgMeshError> {
    let noldp = mesh.points().len();
    let nfd = mesh.nfd();
    let mut masterface: Vec<usize> = (1..=nfd).collect();
    loop {
        let mut changed = false;
        for ident in &geom.identifications {
            for (f0, f1) in ident.identified_faces() {
                let (a, b) = ((f0 - 1) as usize, (f1 - 1) as usize);
                if masterface[a] < masterface[b] {
                    changed = true;
                    masterface[b] = masterface[a];
                }
                if masterface[b] < masterface[a] {
                    changed = true;
                    masterface[a] = masterface[b];
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut bccnt = 0;
    for k in 0..geom.n_surf() {
        bccnt = bccnt.max(geom.surface(k).data().bcprop);
    }
    for k in 0..nfd {
        let mut increased = false;
        let fd = mesh.face_descriptors()[k].clone();
        let surf = geom.surface(fd.surfnr() as usize);
        let fdm = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(k)).expect("face descriptor");
        if fd.tlosurface() != 0 && geom.toplevelobjects[(fd.tlosurface() - 1) as usize].bc > 0 {
            fdm.set_bcproperty(geom.toplevelobjects[(fd.tlosurface() - 1) as usize].bc);
        } else if surf.data().bcprop != -1 {
            fdm.set_bcproperty(surf.data().bcprop);
        } else {
            bccnt += 1;
            fdm.set_bcproperty(bccnt);
            increased = true;
        }
        for bcm in &geom.bcmodifications {
            if geom.surface_class_representant(fd.surfnr()) == geom.surface_class_representant(bcm.si)
                && (fd.domain_in() == bcm.tlonr + 1 || fd.domain_out() == bcm.tlonr + 1)
            {
                if bcm.bcname.is_none() {
                    fdm.set_bcproperty(bcm.bcnr);
                } else if !increased {
                    bccnt += 1;
                    fdm.set_bcproperty(bccnt);
                    increased = true;
                }
            }
        }
    }
    let mut names = vec!["default".to_owned(); bccnt.max(0) as usize];
    for fd in mesh.face_descriptors() {
        let nextbcname = if fd.tlosurface() != 0 {
            geom.toplevelobjects[(fd.tlosurface() - 1) as usize].bcname.clone()
        } else {
            geom.surface(fd.surfnr() as usize).data().bcname.clone()
        };
        let bcp = fd.bcproperty();
        if nextbcname != "default" && bcp >= 1 && bcp <= bccnt {
            names[(bcp - 1) as usize] = nextbcname;
        }
    }
    for k in 0..nfd {
        let fdm = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(k)).expect("face descriptor");
        let bcp = fdm.bcproperty();
        let name = if bcp >= 1 && bcp <= bccnt { names[(bcp - 1) as usize].clone() } else { "default".to_owned() };
        fdm.name.set(Some(name));
    }
    for k in 0..nfd {
        let fdm = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(k)).expect("face descriptor");
        for bcm in &geom.bcmodifications {
            if let Some(name) = &bcm.bcname {
                if geom.surface_class_representant(fdm.surfnr()) == geom.surface_class_representant(bcm.si)
                    && (fdm.domain_in() == bcm.tlonr + 1 || fdm.domain_out() == bcm.tlonr + 1)
                {
                    fdm.name.set(Some(name.clone()));
                }
            }
        }
    }
    for bcm in &mut geom.bcmodifications {
        bcm.bcname = None;
    }
    // faces of singular faces' solids are singular on the domain's side
    // (with singularity 1, whatever the factor, like upstream)
    for j in 0..geom.singfaces.len() {
        let sol = geom.singfaces[j].sol.clone();
        let domnr = geom.singfaces[j].domnr;
        let hbox = BoxSphere::new(*geom.bounding_box());
        let surfs = geom.independent_surface_indices_in_box(&sol, &hbox);
        for k in 0..mesh.nfd() {
            let fd = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(k)).expect("face descriptor");
            for &sn in &surfs {
                if sn == fd.surfnr() {
                    if domnr == fd.domain_in() {
                        fd.set_domain_in_singular(1.0);
                    }
                    if domnr == fd.domain_out() {
                        fd.set_domain_out_singular(1.0);
                    }
                }
            }
        }
    }
    mesh.calc_surfaces_of_node();
    let bb = geom.bounding_box();
    let bbox = Box3d::from_points(bb.pmin(), bb.pmax());
    for k in 1..=nfd {
        if masterface[k - 1] != k {
            continue;
        }
        let fd = mesh.face_descriptors()[k - 1].clone();
        let oldnf = mesh.surface_elements().len();
        let geomr: &CsGeometry = geom;
        let surf = geomr.surface(fd.surfnr() as usize);
        let chart = CsgSurfaceChart::new(surf, mparam);
        let mut meshing = Meshing2::with_chart(Box::new(chart), mparam, &bbox);
        let eps = 1e-8 * geomr.max_size();
        for i in 0..noldp {
            let p = *mesh.points()[i].point();
            meshing.add_point(p, PointIndex::from_usize(i), None, surf.point_on_surface(&p, eps));
        }
        let mut segments: Vec<Segment> = mesh
            .segments()
            .iter()
            .filter(|s| mesh.edge_descriptor(s.index()).map_or(-1, |ed| ed.index().nr1()) == k as i32)
            .copied()
            .collect();
        for ident in &geomr.identifications {
            ident.build_surface_elements(geomr, &mut segments, mesh, fd.surfnr() as usize);
        }
        for seg in &segments {
            let gi = PointGeomInfo { trignum: k as i32, ..PointGeomInfo::default() };
            meshing.add_boundary_element(seg[0], seg[1], &gi, &gi);
        }
        let mut maxh = mparam.maxh;
        if fd.domain_in() != 0 {
            let tlo = &geomr.toplevelobjects[(fd.domain_in() - 1) as usize];
            if tlo.solid.maxh.get() < maxh {
                maxh = tlo.solid.maxh.get();
            }
            maxh = maxh.min(tlo.maxh);
        }
        if fd.domain_out() != 0 {
            let tlo = &geomr.toplevelobjects[(fd.domain_out() - 1) as usize];
            if tlo.solid.maxh.get() < maxh {
                maxh = tlo.solid.maxh.get();
            }
            maxh = maxh.min(tlo.maxh);
        }
        if fd.tlosurface() != 0 {
            let hi = geomr.toplevelobjects[(fd.tlosurface() - 1) as usize].maxh;
            if hi < maxh {
                maxh = hi;
            }
        }
        let mut mpl = mparam.clone();
        mpl.checkoverlap = false;
        let res = meshing.generate_mesh(mesh, &mpl, maxh, k as i32, 1);
        drop(meshing);
        mparam.checkoverlap = false;
        if res != Meshing2Result::Ok {
            return Err(CsgMeshError::Surface);
        }
        let fi = FaceRegionIndex::from_nr1(k as i32);
        for sei in oldnf..mesh.surface_elements().len() {
            mesh.surface_element_mut(SurfaceElementIndex::from_usize(sei)).expect("element").set_index(fi);
        }
        mesh.find_illegal_trigs();
        if !segments.is_empty() {
            for i in 1..=mparam.optsteps2d {
                for step in 0..4 {
                    let mut meshopt = MeshOptimize2d::new(mesh, geomr);
                    meshopt.set_face_index(fi);
                    meshopt.set_metric_weight(mparam.elsizeweight);
                    match step {
                        0 => meshopt.edge_swapping(i > mparam.optsteps2d / 2),
                        2 => meshopt.combine_improve(),
                        _ => meshopt.improve_mesh(mparam),
                    }
                }
            }
        }
    }
    for si in 0..mesh.segments().len() {
        let seg = mesh.segments()[si];
        if mesh.edge_descriptor(seg.index()).is_some_and(|ed| ed.edgenr() < 0) {
            mesh.segments_mut()[si].set_index(EdgeRegionIndex::INVALID);
        }
    }
    mesh.compress();
    loop {
        let mut changed = false;
        for k in 1..=nfd {
            if masterface[k - 1] == k {
                continue;
            }
            let oldnf = mesh.surface_elements().len();
            let mut segments: Vec<Segment> = mesh
                .segments()
                .iter()
                .filter(|s| mesh.edge_descriptor(s.index()).map_or(-1, |ed| ed.index().nr1()) == k as i32)
                .copied()
                .collect();
            let geomr: &CsGeometry = geom;
            let surfnr = mesh.face_descriptors()[k - 1].surfnr() as usize;
            for ident in &geomr.identifications {
                let found = ident.identified_faces().iter().any(|&(a, b)| a == k as i32 || b == k as i32);
                if !found {
                    continue;
                }
                ident.build_surface_elements(geomr, &mut segments, mesh, surfnr);
                if segments.is_empty() {
                    break;
                }
            }
            let fi = FaceRegionIndex::from_nr1(k as i32);
            for sei in oldnf..mesh.surface_elements().len() {
                mesh.surface_element_mut(SurfaceElementIndex::from_usize(sei)).expect("element").set_index(fi);
            }
            if segments.is_empty() {
                masterface[k - 1] = k;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    mesh.split_separated_faces();
    mesh.calc_surfaces_of_node();
    Ok(())
}
