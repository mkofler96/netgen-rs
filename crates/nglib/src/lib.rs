//! The nglib interface of netgen (`nglib/nglib.cpp`) as a safe Rust API.
//!
//! Upstream keeps the meshing parameters (`mparam`, `stlparam`) and the STL
//! triangles and edges read before `Ng_STL_InitSTLGeometry` in globals; here
//! they live in an [`Nglib`] context, with the same semantics: every call
//! that takes [`MeshingParameters`] transfers them into the context's
//! parameters (`Transfer_Parameters`), and parameters not transferred keep
//! their values between calls.
//!
//! Numbering is 1-based like nglib's. Functions are named after the nglib
//! ones without the `Ng_` prefix. A mesh remembers the STL geometry
//! `stl_make_edges` gave it (`Mesh::SetGeometry`), which
//! [`Nglib::generate_second_order`] and [`Nglib::uniform_refinement`] use;
//! other meshes refine straight, like upstream's base geometry.
//!
//! Not ported: the solution data and redraw stubs, and `Ng_MergeMesh` of
//! two meshes (upstream returns `NG_ERROR`).

pub mod ngx;

use std::cell::RefCell;
use std::path::Path;
use std::rc::Rc;

use netgen_csg::csgeom::CsGeometry;
use netgen_geom2d::SplineGeometry2d;
use netgen_gprim::{Point3, Vec3};
use netgen_mesh::element::{Element, Element2d, Segment};
use netgen_mesh::index::{ElementIndex, PointIndex, SegmentIndex, SurfaceElementIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::{EdgePointGeomInfo, Mesh, PointGeomInfo};
use netgen_meshing::geometry::{RefinementGeometry, SurfaceGeometry};
use netgen_meshing::meshfunc::{mesh_volume, optimize_volume, remove_illegal_elements};
use netgen_meshing::params::MeshingParameters as NgMeshingParameters;
use netgen_meshing::refine::refine;
use netgen_meshing::secondorder::make_second_order;
use netgen_stl::{ReadTriangle, StlGeometry, StlMeshingResult, StlParameters, StlStatus};

/// Result codes (`Ng_Result`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NgResult {
    /// `NG_ERROR`
    Error = -1,
    /// `NG_OK`
    Ok = 0,
    /// `NG_SURFACE_INPUT_ERROR`
    SurfaceInputError = 1,
    /// `NG_VOLUME_FAILURE`
    VolumeFailure = 2,
    /// `NG_STL_INPUT_ERROR`
    StlInputError = 3,
    /// `NG_SURFACE_FAILURE`
    SurfaceFailure = 4,
    /// `NG_FILE_NOT_FOUND`
    FileNotFound = 5,
}

/// Surface element types (`Ng_Surface_Element_Type`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SurfaceElementType {
    /// `NG_TRIG`
    Trig = 1,
    /// `NG_QUAD`
    Quad = 2,
    /// `NG_TRIG6`
    Trig6 = 3,
    /// `NG_QUAD6`
    Quad6 = 4,
    /// `NG_QUAD8`
    Quad8 = 5,
}

/// Volume element types (`Ng_Volume_Element_Type`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VolumeElementType {
    /// `NG_TET`
    Tet = 1,
    /// `NG_PYRAMID`
    Pyramid = 2,
    /// `NG_PRISM`
    Prism = 3,
    /// `NG_TET10`
    Tet10 = 4,
}

/// The meshing parameters of nglib (`Ng_Meshing_Parameters`).
#[derive(Clone, Debug, PartialEq)]
pub struct MeshingParameters {
    /// Use local mesh sizes.
    pub uselocalh: bool,
    /// Maximal mesh size.
    pub maxh: f64,
    /// Minimal mesh size.
    pub minh: f64,
    /// Fineness (not transferred, like upstream).
    pub fineness: f64,
    /// Grading.
    pub grading: f64,
    /// Elements per edge (`segmentsperedge`).
    pub elementsperedge: f64,
    /// Elements per curvature radius (`curvaturesafety`).
    pub elementspercurve: f64,
    /// Not transferred.
    pub closeedgeenable: bool,
    /// Not transferred.
    pub closeedgefact: f64,
    /// Not transferred.
    pub minedgelenenable: bool,
    /// Not transferred.
    pub minedgelen: f64,
    /// Second order elements.
    pub second_order: bool,
    /// Quad dominated surface meshes.
    pub quad_dominated: bool,
    /// A mesh size file, read by `stl_make_edges`.
    pub meshsize_filename: Option<String>,
    /// Not transferred.
    pub optsurfmeshenable: bool,
    /// Not transferred.
    pub optvolmeshenable: bool,
    /// 2D optimization steps.
    pub optsteps_2d: i32,
    /// 3D optimization steps.
    pub optsteps_3d: i32,
    /// Invert the volume elements.
    pub invert_tets: bool,
    /// Invert the surface elements.
    pub invert_trigs: bool,
    /// Check for overlaps.
    pub check_overlap: bool,
    /// Check the boundary for overlaps.
    pub check_overlapping_boundary: bool,
}

impl Default for MeshingParameters {
    /// `Ng_Meshing_Parameters()`
    fn default() -> Self {
        Self {
            uselocalh: true,
            maxh: 1000.0,
            minh: 0.0,
            fineness: 0.5,
            grading: 0.3,
            elementsperedge: 2.0,
            elementspercurve: 2.0,
            closeedgeenable: false,
            closeedgefact: 2.0,
            minedgelenenable: false,
            minedgelen: 1e-4,
            second_order: false,
            quad_dominated: false,
            meshsize_filename: None,
            optsurfmeshenable: true,
            optvolmeshenable: true,
            optsteps_2d: 3,
            optsteps_3d: 3,
            invert_tets: false,
            invert_trigs: false,
            check_overlap: true,
            check_overlapping_boundary: true,
        }
    }
}

impl MeshingParameters {
    /// `Reset_Parameters`
    pub fn reset_parameters(&mut self) {
        *self = Self::default();
    }
}

/// An STL geometry (`Ng_STL_Geometry`), shared with the meshes made from it.
#[derive(Clone, Debug, Default)]
pub struct NgStlGeometry(Rc<RefCell<StlGeometry>>);

impl NgStlGeometry {
    /// The geometry.
    pub fn geometry(&self) -> std::cell::Ref<'_, StlGeometry> {
        self.0.borrow()
    }
}

/// A mesh (`Ng_Mesh`): a netgen mesh and the STL geometry it was made from.
#[derive(Debug)]
pub struct NgMesh {
    mesh: Mesh,
    geometry: Option<NgStlGeometry>,
}

impl NgMesh {
    fn from_mesh(mesh: Mesh) -> Self {
        Self { mesh, geometry: None }
    }

    /// The netgen mesh.
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// The netgen mesh, mutable.
    pub fn mesh_mut(&mut self) -> &mut Mesh {
        &mut self.mesh
    }

    /// `Ng_SaveMesh`: saves in netgen's `.vol` format.
    ///
    /// # Errors
    ///
    /// If the file cannot be written.
    pub fn save_mesh(&self, path: impl AsRef<Path>) -> Result<(), netgen_mesh::vol::VolError> {
        self.mesh.save_vol(path)
    }

    /// `Ng_MergeMesh(mesh, filename)`: merges a `.vol` file, with its
    /// surface numbers after this mesh's face descriptors.
    pub fn merge_mesh(&mut self, path: impl AsRef<Path>) -> NgResult {
        let path = path.as_ref();
        if std::fs::File::open(path).is_err() {
            return NgResult::FileNotFound;
        }
        let num_pts = self.mesh.points().len();
        let face_offset = self.mesh.nfd() as i32;
        if self.mesh.merge_vol(path, face_offset).is_err() {
            return NgResult::Error;
        }
        if self.mesh.points().len() > num_pts {
            NgResult::Ok
        } else {
            NgResult::Error
        }
    }

    /// `Ng_AddPoint`
    pub fn add_point(&mut self, x: [f64; 3]) {
        self.mesh.add_point(Point3::new(x[0], x[1], x[2]));
    }

    /// `Ng_AddSurfaceElement`: a triangle on face 1 (the type is ignored,
    /// like upstream).
    pub fn add_surface_element(&mut self, _et: SurfaceElementType, pi: &[i32]) {
        let mut el =
            Element2d::trig([PointIndex::from_nr1(pi[0]), PointIndex::from_nr1(pi[1]), PointIndex::from_nr1(pi[2])]);
        el.set_index(netgen_mesh::index::FaceRegionIndex::from_nr1(1));
        self.mesh.add_surface_element(el);
    }

    /// `Ng_AddVolumeElement`: a tetrahedron in domain 1 (the type is
    /// ignored, like upstream).
    pub fn add_volume_element(&mut self, _et: VolumeElementType, pi: &[i32]) {
        let mut el = Element::tet([
            PointIndex::from_nr1(pi[0]),
            PointIndex::from_nr1(pi[1]),
            PointIndex::from_nr1(pi[2]),
            PointIndex::from_nr1(pi[3]),
        ]);
        el.set_index(netgen_mesh::index::VolumeRegionIndex::from_nr1(1));
        self.mesh.add_volume_element(el);
    }

    /// `Ng_GetNP`
    pub fn get_np(&self) -> i32 {
        self.mesh.points().len() as i32
    }

    /// `Ng_GetNSE`
    pub fn get_nse(&self) -> i32 {
        self.mesh.surface_elements().len() as i32
    }

    /// `Ng_GetNE`
    pub fn get_ne(&self) -> i32 {
        self.mesh.volume_elements().len() as i32
    }

    /// `Ng_GetPoint`
    ///
    /// # Panics
    ///
    /// If there is no point `num`.
    pub fn get_point(&self, num: i32) -> [f64; 3] {
        let p = self.mesh.point(PointIndex::from_nr1(num)).expect("point number").point();
        [p[0], p[1], p[2]]
    }

    fn surface_element(&self, num: i32) -> &Element2d {
        self.mesh.surface_element(SurfaceElementIndex::from_nr1(num)).expect("surface element number")
    }

    /// `Ng_GetSurfaceElement`: the type and the point numbers.
    ///
    /// # Panics
    ///
    /// If there is no surface element `num`.
    pub fn get_surface_element(&self, num: i32) -> (SurfaceElementType, Vec<i32>) {
        let el = self.surface_element(num);
        (surface_type(el), el.pnums().iter().map(|p| p.nr1()).collect())
    }

    /// `Ng_GetVolumeElement`: the type and the point numbers.
    ///
    /// # Panics
    ///
    /// If there is no volume element `num`.
    pub fn get_volume_element(&self, num: i32) -> (VolumeElementType, Vec<i32>) {
        let el = self.mesh.volume_element(ElementIndex::from_nr1(num)).expect("volume element number");
        let et = match el.np() {
            5 => VolumeElementType::Pyramid,
            6 => VolumeElementType::Prism,
            10 => VolumeElementType::Tet10,
            _ => VolumeElementType::Tet,
        };
        (et, el.pnums().iter().map(|p| p.nr1()).collect())
    }

    /// `Ng_RestrictMeshSizeGlobal`
    pub fn restrict_mesh_size_global(&mut self, h: f64) {
        self.mesh.set_global_h(h);
    }

    /// `Ng_RestrictMeshSizePoint`
    pub fn restrict_mesh_size_point(&mut self, p: [f64; 3], h: f64) {
        self.mesh.restrict_local_h(Point3::new(p[0], p[1], p[2]), h, 1);
    }

    /// `Ng_RestrictMeshSizeBox`: restricts at the points of a grid of
    /// spacing `h` in the box.
    pub fn restrict_mesh_size_box(&mut self, pmin: [f64; 3], pmax: [f64; 3], h: f64) {
        let mut x = pmin[0];
        while x < pmax[0] {
            let mut y = pmin[1];
            while y < pmax[1] {
                let mut z = pmin[2];
                while z < pmax[2] {
                    self.mesh.restrict_local_h(Point3::new(x, y, z), h, 1);
                    z += h;
                }
                y += h;
            }
            x += h;
        }
    }

    /// `Ng_AddPoint_2D`
    pub fn add_point_2d(&mut self, x: [f64; 2]) {
        self.mesh.add_point(Point3::new(x[0], x[1], 0.0));
    }

    /// `Ng_AddBoundarySeg_2D`
    pub fn add_boundary_seg_2d(&mut self, pi1: i32, pi2: i32) {
        self.mesh.add_segment(Segment::new(PointIndex::from_nr1(pi1), PointIndex::from_nr1(pi2)));
    }

    /// `Ng_GetNP_2D`
    pub fn get_np_2d(&self) -> i32 {
        self.get_np()
    }

    /// `Ng_GetNE_2D`
    pub fn get_ne_2d(&self) -> i32 {
        self.get_nse()
    }

    /// `Ng_GetNSeg_2D`
    pub fn get_nseg_2d(&self) -> i32 {
        self.mesh.segments().len() as i32
    }

    /// `Ng_GetPoint_2D`
    ///
    /// # Panics
    ///
    /// If there is no point `num`.
    pub fn get_point_2d(&self, num: i32) -> [f64; 2] {
        let p = self.get_point(num);
        [p[0], p[1]]
    }

    /// `Ng_GetElement_2D`: the type, the point numbers and the material
    /// (face descriptor) number.
    ///
    /// # Panics
    ///
    /// If there is no element `num`.
    pub fn get_element_2d(&self, num: i32) -> (SurfaceElementType, Vec<i32>, i32) {
        let el = self.surface_element(num);
        (surface_type(el), el.pnums().iter().map(|p| p.nr1()).collect(), el.index().nr1())
    }

    /// `Ng_GetSegment_2D`: the point numbers and the boundary (edge) number.
    ///
    /// # Panics
    ///
    /// If there is no segment `num`.
    pub fn get_segment_2d(&self, num: i32) -> ([i32; 2], i32) {
        let seg = self.mesh.segment(SegmentIndex::from_nr1(num)).expect("segment number");
        let edgenr = self.mesh.edge_descriptor(seg.index()).map_or(0, |ed| ed.edgenr());
        ([seg[0].nr1(), seg[1].nr1()], edgenr)
    }
}

fn surface_type(el: &Element2d) -> SurfaceElementType {
    match el.np() {
        4 => SurfaceElementType::Quad,
        6 if el.nv() == 4 => SurfaceElementType::Quad6,
        6 => SurfaceElementType::Trig6,
        8 => SurfaceElementType::Quad8,
        _ => SurfaceElementType::Trig,
    }
}

/// Upstream's base `NetgenGeometry` without shapes: points between are
/// interpolated.
pub struct StraightGeometry;

impl SurfaceGeometry for StraightGeometry {
    fn normal(&self, _surfind: i32, _p: &Point3, _gi: Option<&PointGeomInfo>) -> Vec3 {
        Vec3::new(0.0, 0.0, 0.0)
    }

    fn project_point_gi(&self, _surfind: i32, _p: &mut Point3, _gi: &mut PointGeomInfo) -> bool {
        false
    }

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
        (*p1 + secpoint * (*p2 - *p1), PointGeomInfo::default())
    }
}

impl RefinementGeometry for StraightGeometry {
    fn point_between_edge(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        _surfi1: i32,
        _surfi2: i32,
        _edgenr: i32,
        ap1: &EdgePointGeomInfo,
        ap2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo) {
        let gi =
            EdgePointGeomInfo { dist: ap1.dist + secpoint * (ap2.dist - ap1.dist), ..EdgePointGeomInfo::default() };
        (*p1 + secpoint * (*p2 - *p1), gi)
    }
}

/// The library state upstream keeps in globals: the meshing parameters and
/// the STL triangles and edges added before `stl_init_stl_geometry`.
#[derive(Debug)]
pub struct Nglib {
    /// The meshing parameters (`mparam`).
    pub mparam: NgMeshingParameters,
    /// The STL parameters (`stlparam`).
    pub stlparam: StlParameters,
    readtrias: Vec<ReadTriangle>,
    readedges: Vec<Point3>,
}

impl Default for Nglib {
    fn default() -> Self {
        Self::init()
    }
}

impl Nglib {
    /// `Ng_Init`
    pub fn init() -> Self {
        Self {
            mparam: NgMeshingParameters::default(),
            stlparam: StlParameters::default(),
            readtrias: Vec::new(),
            readedges: Vec::new(),
        }
    }

    /// `Transfer_Parameters`: copies the nglib parameters into `mparam`.
    pub fn transfer_parameters(&mut self, mp: &MeshingParameters) {
        let m = &mut self.mparam;
        m.uselocalh = mp.uselocalh;
        m.maxh = mp.maxh;
        m.minh = mp.minh;
        m.grading = mp.grading;
        m.curvaturesafety = mp.elementspercurve;
        m.segmentsperedge = mp.elementsperedge;
        m.secondorder = mp.second_order;
        m.quad = mp.quad_dominated;
        m.optsteps2d = mp.optsteps_2d;
        m.optsteps3d = mp.optsteps_3d;
        m.inverttets = mp.invert_tets;
        m.inverttrigs = mp.invert_trigs;
        m.checkoverlap = mp.check_overlap;
        m.checkoverlappingboundary = mp.check_overlapping_boundary;
    }

    /// `Ng_NewMesh`: an empty mesh with one face descriptor.
    pub fn new_mesh(&self) -> NgMesh {
        let mut mesh = Mesh::new();
        mesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 1));
        NgMesh::from_mesh(mesh)
    }

    /// `Ng_LoadMesh`
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn load_mesh(&self, path: impl AsRef<Path>) -> Result<NgMesh, netgen_mesh::vol::VolError> {
        Ok(NgMesh::from_mesh(Mesh::load_vol(path)?))
    }

    /// `Ng_GenerateVolumeMesh`: meshes the volume inside the surface mesh
    /// and optimizes it.
    pub fn generate_volume_mesh(&mut self, mesh: &mut NgMesh, mp: &MeshingParameters) -> NgResult {
        self.transfer_parameters(mp);
        let m = &mut mesh.mesh;
        m.calc_local_h(self.mparam.grading, 1);
        mesh_volume(&self.mparam, m);
        remove_illegal_elements(m, 0);
        optimize_volume(&self.mparam, m);
        NgResult::Ok
    }

    /// `Ng_LoadGeometry_2D`
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn load_geometry_2d(&self, path: impl AsRef<Path>) -> Result<SplineGeometry2d, netgen_geom2d::LoadError> {
        SplineGeometry2d::load(path)
    }

    /// `Ng_GenerateMesh_2D`: the mesh has no geometry, so, like upstream,
    /// the optimization steps do not change it.
    ///
    /// # Errors
    ///
    /// If meshing fails (upstream throws).
    pub fn generate_mesh_2d(
        &mut self,
        geom: &SplineGeometry2d,
        mp: &MeshingParameters,
    ) -> Result<NgMesh, netgen_geom2d::MeshFromSpline2dError> {
        self.transfer_parameters(mp);
        let mut m = Mesh::new();
        netgen_geom2d::mesh_from_spline_2d_with(geom, &mut m, &self.mparam, &StraightGeometry)?;
        Ok(NgMesh::from_mesh(m))
    }

    /// `Ng_STL_LoadGeometry`: reads the file's triangles into the triangles
    /// to initialize with (dropping those added before) and returns a new
    /// empty geometry, to be set up by [`Nglib::stl_init_stl_geometry`].
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn stl_load_geometry(
        &mut self,
        path: impl AsRef<Path>,
        binary: bool,
    ) -> Result<NgStlGeometry, netgen_stl::LoadError> {
        let geo = StlGeometry::load_as(path, binary)?;
        self.readtrias.clear();
        self.readedges.clear();
        let geo2 = self.stl_new_geometry();
        for i in 1..=geo.nt() {
            let t = geo.triangle(i);
            let p = |k: usize| geo.point(t.p(k));
            let n = t.normal();
            self.stl_add_triangle(&geo2, [p(0), p(1), p(2)], Some(n));
        }
        Ok(geo2)
    }

    /// `Ng_STL_NewGeometry`
    pub fn stl_new_geometry(&self) -> NgStlGeometry {
        NgStlGeometry::default()
    }

    /// `Ng_STL_AddTriangle`: positively oriented; without a normal, the
    /// normal is `(p0 - p1) x (p0 - p2)`. The geometry is ignored, like
    /// upstream: triangles are collected for the next initialization.
    pub fn stl_add_triangle(&mut self, _geom: &NgStlGeometry, p: [Point3; 3], nv: Option<Vec3>) {
        let n = nv.unwrap_or_else(|| (p[0] - p[1]).cross(&(p[0] - p[2])));
        self.readtrias.push(ReadTriangle::new(p, n));
    }

    /// `Ng_STL_AddEdge`: an edge to confirm at the next initialization.
    pub fn stl_add_edge(&mut self, _geom: &NgStlGeometry, p1: Point3, p2: Point3) {
        self.readedges.push(p1);
        self.readedges.push(p2);
    }

    /// `Ng_STL_InitSTLGeometry`: builds the geometry from the triangles
    /// added, then confirms the edges added (which, like upstream, stay for
    /// later initializations).
    pub fn stl_init_stl_geometry(&mut self, geom: &NgStlGeometry) -> NgResult {
        let mut geo = geom.0.borrow_mut();
        geo.init_from_triangles(&self.readtrias);
        self.readtrias.clear();
        if !self.readedges.is_empty() {
            geo.add_edges(&self.readedges);
        }
        match geo.status() {
            StlStatus::Good | StlStatus::Warning => NgResult::Ok,
            StlStatus::Error => NgResult::SurfaceInputError,
        }
    }

    /// `Ng_STL_MakeEdges`: analyses the geometry into edges, faces and
    /// charts for meshing `mesh`.
    pub fn stl_make_edges(&mut self, geom: &NgStlGeometry, mesh: &mut NgMesh, mp: &MeshingParameters) -> NgResult {
        mesh.geometry = Some(geom.clone());
        self.transfer_parameters(mp);
        let mut geo = geom.0.borrow_mut();
        let me = &mut mesh.mesh;
        me.set_global_h(self.mparam.maxh);
        let bb = *geo.bounding_box();
        let ten = Vec3::splat(10.0);
        me.set_local_h_box(*bb.pmin() - ten, *bb.pmax() + ten, 0.3, 1);
        if let Some(f) = &mp.meshsize_filename {
            // upstream reports an unreadable file and goes on
            if let Ok(text) = std::fs::read_to_string(f) {
                let _ = me.load_local_mesh_size(&text);
            }
        }
        netgen_stl::stl_meshing(&mut geo, me, &self.mparam, &self.stlparam);
        geo.edgesfound = true;
        geo.surfacemeshed = false;
        geo.surfaceoptimized = false;
        geo.volumemeshed = false;
        NgResult::Ok
    }

    /// `Ng_STL_GenerateSurfaceMesh`: meshes and optimizes the surface
    /// (`NG_OK` even if meshing failed, like upstream).
    pub fn stl_generate_surface_mesh(
        &mut self,
        geom: &NgStlGeometry,
        mesh: &mut NgMesh,
        mp: &MeshingParameters,
    ) -> NgResult {
        mesh.geometry = Some(geom.clone());
        self.transfer_parameters(mp);
        let mut geo = geom.0.borrow_mut();
        let me = &mut mesh.mesh;
        if netgen_stl::stl_surface_meshing(&mut geo, me, &self.mparam, &self.stlparam) == StlMeshingResult::Ok {
            geo.surfacemeshed = true;
            geo.surfaceoptimized = false;
            geo.volumemeshed = false;
        }
        netgen_stl::stl_surface_optimization(&mut geo, me, &self.mparam);
        NgResult::Ok
    }

    /// `Ng_Generate_SecondOrder`: with the mesh's STL geometry, if any.
    pub fn generate_second_order(&self, mesh: &mut NgMesh) {
        match &mesh.geometry {
            Some(g) => make_second_order(&*g.0.borrow(), &mut mesh.mesh),
            None => make_second_order(&StraightGeometry, &mut mesh.mesh),
        }
    }

    /// `Ng_2D_Generate_SecondOrder`
    pub fn generate_second_order_2d(&self, geom: &SplineGeometry2d, mesh: &mut NgMesh) {
        make_second_order(geom, &mut mesh.mesh);
    }

    /// `Ng_STL_Generate_SecondOrder`
    pub fn stl_generate_second_order(&self, geom: &NgStlGeometry, mesh: &mut NgMesh) {
        make_second_order(&*geom.0.borrow(), &mut mesh.mesh);
    }

    /// `Ng_CSG_Generate_SecondOrder`
    pub fn csg_generate_second_order(&self, geom: &CsGeometry, mesh: &mut NgMesh) {
        make_second_order(geom, &mut mesh.mesh);
    }

    /// `Ng_Uniform_Refinement`: with the mesh's STL geometry, if any.
    pub fn uniform_refinement(&self, mesh: &mut NgMesh) {
        match &mesh.geometry {
            Some(g) => refine(&*g.0.borrow(), &mut mesh.mesh),
            None => refine(&StraightGeometry, &mut mesh.mesh),
        }
    }

    /// `Ng_2D_Uniform_Refinement`
    pub fn uniform_refinement_2d(&self, geom: &SplineGeometry2d, mesh: &mut NgMesh) {
        refine(geom, &mut mesh.mesh);
    }

    /// `Ng_STL_Uniform_Refinement`
    pub fn stl_uniform_refinement(&self, geom: &NgStlGeometry, mesh: &mut NgMesh) {
        refine(&*geom.0.borrow(), &mut mesh.mesh);
    }

    /// `Ng_HP_Refinement(geom, mesh, levels, parameter)`: hp refinement
    /// towards the 2D geometry's singular points and edges, with splitting
    /// factor `parameter` (upstream's default 0.125).
    pub fn hp_refinement(
        &self,
        geom: &SplineGeometry2d,
        mesh: &mut NgMesh,
        levels: i32,
        parameter: f64,
    ) -> netgen_meshing::hprefinement::HpRefinement {
        netgen_meshing::hprefinement::hp_refinement(
            &mut mesh.mesh,
            geom,
            netgen_meshing::hprefinement::SplittingType::Hp,
            levels,
            parameter,
            true,
            false,
        )
    }

    /// `Ng_CSG_Uniform_Refinement`
    pub fn csg_uniform_refinement(&self, geom: &CsGeometry, mesh: &mut NgMesh) {
        refine(geom, &mut mesh.mesh);
    }
}
