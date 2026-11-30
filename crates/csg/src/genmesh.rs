//! Mesh generation of CSG geometries (`genmesh.cpp`): special points,
//! edges, surfaces and volume.

use netgen_gprim::Point3;
use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::Element0d;
use netgen_mesh::index::{FaceRegionIndex, VertexRegionIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::Mesh;
use netgen_meshing::basegeom::{MESHCONST_ANALYSE, MESHCONST_MESHEDGES};
use netgen_meshing::params::MeshingParameters;

use crate::csgeom::CsGeometry;
use crate::edgeflw::{EdgeCalculation, EdgeError};
use crate::specpoin::{LayerPoint, SpecPointError, SpecialPoint, SpecialPointCalculation};

/// An error of CSG mesh generation.
#[derive(Debug, Clone)]
pub enum CsgMeshError {
    /// Special point calculation failed.
    SpecPoints(SpecPointError),
    /// Edge calculation failed.
    Edges(EdgeError),
    /// A feature not ported yet.
    Unsupported(String),
}

impl std::fmt::Display for CsgMeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::SpecPoints(e) => write!(f, "{e}"),
            Self::Edges(e) => write!(f, "{e}"),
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
    _setmeshsize: bool,
) -> Result<(), CsgMeshError> {
    if !geom.singedges.is_empty() || !geom.singpoints.is_empty() {
        return Err(CsgMeshError::Unsupported("singular edges and points".into()));
    }
    let ideps = geom.id_eps();
    let seg_seginfo = {
        let mut ec = EdgeCalculation::new(geom, &mut st.specpoints, mparam);
        ec.set_id_eps(ideps);
        ec.calc(mparam.maxh, mesh)?;
        ec.seg_seginfo
    };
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
        return Err(CsgMeshError::Unsupported("identifications".into()));
    }
    // The intersecting edge check only looks at segments with nonzero
    // seg_seginfo, which `EdgeCalculation::calc` resets to zero.
    debug_assert!(seg_seginfo.iter().all(|&s| s == 0));
    Ok(())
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
    Err(CsgMeshError::Unsupported("surface meshing".into()))
}
