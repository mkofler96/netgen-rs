//! Prismatic boundary layers (`GenerateBoundaryLayer` and
//! `BoundaryLayerTool` of `boundarylayer.cpp` /
//! `boundarylayer_interpolate.cpp` / `boundarylayer_limiter.hpp`).
//!
//! The chosen surfaces of a volume mesh grow layers of prisms into a
//! domain: every surface point gets a growth vector from the normals of its
//! faces, new points are added along it for each layer, the surface
//! elements are extruded into prisms (or, with only volume elements
//! inserted, the existing volume mesh is pushed away), and finally all
//! points move by their (smoothed, optionally limited) growth vectors.
//!
//! Boundary and material names are matched like upstream's `regex_match`
//! for the patterns `.*` (anything) and plain names (exact match) only;
//! material maps (`new_material` per boundary) are refused. Checked against
//! upstream on box meshes (one face, all faces, two layers, the limiter,
//! growing outside, projected endings); points with two growth groups
//! (reflex corners, interfaces between grown domains) are ported but not
//! covered by those cases.

mod insert;
mod interpolate;
pub(crate) mod layer2d;
mod limiter;

pub use layer2d::{
    finalize_boundary_layers_2d, insert_boundary_layer_2d, insert_boundary_layers_2d, BoundaryLayer2dInfo,
};

use std::collections::BTreeMap;

use netgen_gprim::math::acos;
use netgen_gprim::{Point3, Vec3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::{
    Element2d, ElementIndex, FaceRegion, FaceRegionIndex, Mesh, PointIndex, PointType, Segment, SurfaceElementIndex,
};

/// A selection of domains or boundaries (`variant<string, int, vector<int>>`).
#[derive(Clone, Debug, PartialEq)]
pub enum Selection {
    /// By name pattern.
    Name(String),
    /// One number.
    Nr(i32),
    /// Several numbers.
    List(Vec<i32>),
}

/// The material of the new layers (`variant<string, map<string, string>>`).
#[derive(Clone, Debug, PartialEq)]
pub enum NewMaterial {
    /// One material for all layers.
    Single(String),
    /// Per boundary name pattern, the material of its layer.
    Map(BTreeMap<String, String>),
}

/// Boundaries to project the layer endings onto
/// (`variant<string, vector<int>>`).
#[derive(Clone, Debug, PartialEq)]
pub enum ProjectBoundaries {
    /// By name pattern.
    Name(String),
    /// By face descriptor numbers.
    List(Vec<i32>),
}

/// Parameters of a boundary layer (`BoundaryLayerParameters`).
#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryLayerParameters {
    /// The thickness of each layer.
    pub thickness: Vec<f64>,
    /// The domains to grow into.
    pub domain: Selection,
    /// The boundaries to grow from.
    pub boundary: Selection,
    /// The material of the new layers; `None`: only volume elements are
    /// inserted into the existing domain.
    pub new_material: Option<NewMaterial>,
    /// Boundaries on which the layer endings are projected.
    pub project_boundaries: Option<ProjectBoundaries>,
    /// Grow out of the domains instead of into them.
    pub outside: bool,
    /// Grow the layer along the boundaries where it ends.
    pub grow_edges: bool,
    /// Reduce the thickness automatically to avoid intersections.
    pub limit_growth_vectors: bool,
    /// Do the side faces keep their surface number (`!outside` if `None`)?
    pub sides_keep_surfaceindex: Option<bool>,
    /// Mark the affected boundaries and edges as not to be curved.
    pub disable_curving: bool,
}

impl BoundaryLayerParameters {
    /// Layers of the given thicknesses into `domain` from all boundaries,
    /// with upstream's defaults otherwise.
    pub fn new(thickness: Vec<f64>, domain: Selection) -> Self {
        Self {
            thickness,
            domain,
            boundary: Selection::Name(".*".into()),
            new_material: None,
            project_boundaries: None,
            outside: false,
            grow_edges: true,
            limit_growth_vectors: false,
            sides_keep_surfaceindex: None,
            disable_curving: true,
        }
    }
}

/// A failure of boundary layer generation (upstream's exceptions).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoundaryLayerError(pub String);

impl std::fmt::Display for BoundaryLayerError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for BoundaryLayerError {}

fn err(msg: impl Into<String>) -> BoundaryLayerError {
    BoundaryLayerError(msg.into())
}

/// `regex_match(name, pattern)` for the supported patterns.
fn name_matches(name: &str, pattern: &str) -> bool {
    pattern == ".*" || name == pattern
}

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

fn test(bits: &[bool], i: i32) -> bool {
    usize::try_from(i).ok().and_then(|i| bits.get(i)).copied().unwrap_or(false)
}

/// The two vectors with the largest (`find_max`) or smallest scalar product
/// (`FindCloseVectors`).
fn find_close_vectors(ns: &[Vec3], find_max: bool) -> (usize, usize) {
    let (mut maxpos1, mut maxpos2) = (0, 0);
    let mut val = if find_max { -1e99 } else { 1e99 };
    for i in 0..ns.len() {
        for j in i + 1..ns.len() {
            let ip = ns[i] * ns[j];
            if (find_max && ip > val) || (!find_max && ip < val) {
                val = ip;
                maxpos1 = i;
                maxpos2 = j;
            }
        }
    }
    (maxpos1, maxpos2)
}

/// A point where no growth vector fits all face normals
/// (`SpecialPointException`).
#[derive(Debug)]
struct SpecialPoint;

/// `DenseMatrix::Det` of a 3 x 3 matrix, row-major.
fn det3(d: &[f64; 9]) -> f64 {
    d[0] * d[4] * d[8] + d[1] * d[5] * d[6] + d[2] * d[3] * d[7]
        - d[0] * d[5] * d[7]
        - d[1] * d[3] * d[8]
        - d[2] * d[4] * d[6]
}

/// The growth vector with scalar product 1 with every face normal, where
/// that exists (`CalcGrowthVector`).
fn calc_growth_vector(ns: &[Vec3]) -> Result<Vec3, SpecialPoint> {
    match ns.len() {
        0 => return Ok(Vec3::splat(0.0)),
        1 => return Ok(ns[0]),
        2 => {
            let mut gw = ns[0];
            let n = ns[1];
            let npn = gw * n;
            let npnp = gw * gw;
            let nn = n * n;
            if (nn - npn * npn / npnp).abs() < 1e-6 {
                return Ok(n);
            }
            gw += (nn - npn) / (nn - npn * npn / npnp) * (n - npn / npnp * gw);
            return Ok(gw);
        }
        3 => {
            let mut mat = [0.0; 9];
            for i in 0..3 {
                for j in 0..3 {
                    mat[3 * i + j] = ns[i][j];
                }
            }
            if det3(&mat).abs() > 1e-2 {
                let mut m = [0.0; 9];
                for i in 0..3 {
                    for j in 0..3 {
                        m[3 * i + j] = ns[i] * ns[j];
                    }
                }
                let det = det3(&m);
                if det.abs() > 1e-2 {
                    // CalcInverse
                    let d = 1.0 / det;
                    let mut inv = [0.0; 9];
                    inv[0] = d * (m[4] * m[8] - m[5] * m[7]);
                    inv[3] = (-d) * (m[3] * m[8] - m[5] * m[6]);
                    inv[6] = d * (m[3] * m[7] - m[4] * m[6]);
                    inv[1] = (-d) * (m[1] * m[8] - m[2] * m[7]);
                    inv[4] = d * (m[0] * m[8] - m[2] * m[6]);
                    inv[7] = (-d) * (m[0] * m[7] - m[1] * m[6]);
                    inv[2] = d * (m[1] * m[5] - m[2] * m[4]);
                    inv[5] = (-d) * (m[0] * m[5] - m[2] * m[3]);
                    inv[8] = d * (m[0] * m[4] - m[1] * m[3]);
                    let mut growth = Vec3::splat(0.0);
                    for i in 0..3 {
                        let mut res = 0.0;
                        for j in 0..3 {
                            res += inv[3 * i + j] * 1.0;
                        }
                        growth += res * ns[i];
                    }
                    return Ok(growth);
                }
            }
        }
        _ => {}
    }
    let (maxpos1, maxpos2) = find_close_vectors(ns, true);
    let mut new_normals = ns.to_vec();
    let mut average = 0.5 * (ns[maxpos1] + ns[maxpos2]);
    average.normalize();
    new_normals[maxpos1] = average;
    new_normals.remove(maxpos2);
    let gw = calc_growth_vector(&new_normals)?;
    if ns.iter().any(|n| *n * gw < 0.0) {
        return Err(SpecialPoint);
    }
    Ok(gw)
}

/// One of the growth directions of a special point
/// (`SpecialBoundaryPoint::GrowthGroup`).
#[derive(Clone, Debug, Default)]
pub(crate) struct GrowthGroup {
    pub(crate) faces: Vec<i32>,
    pub(crate) growth_vector: Vec3,
    pub(crate) new_points: Vec<PointIndex>,
}

/// A point that grows in two directions (`SpecialBoundaryPoint`).
#[derive(Clone, Debug, Default)]
pub(crate) struct SpecialBoundaryPoint {
    pub(crate) growth_groups: Vec<GrowthGroup>,
    pub(crate) separating_direction: Vec3,
    pub(crate) domain_split: bool,
    pub(crate) wedge_domain: i32,
}

impl SpecialBoundaryPoint {
    /// Splits the faces at the two most opposing normals
    /// (`SpecialBoundaryPoint(normals)`).
    fn new(normals: &BTreeMap<i32, Vec3>) -> Result<Self, SpecialPoint> {
        let ns: Vec<Vec3> = normals.values().copied().collect();
        let faces: Vec<i32> = normals.keys().copied().collect();
        let (m1, m2) = find_close_vectors(&ns, false);
        let (minface1, minface2) = (faces[m1], faces[m2]);
        let mut g1_faces = vec![minface1];
        let mut g2_faces = vec![minface2];
        let (n1, n2) = (normals[&minface1], normals[&minface2]);
        let separating_direction = 0.5 * (n2 - n1);
        for &facei in normals.keys() {
            if facei != minface1 && facei != minface2 {
                g1_faces.push(facei);
                g2_faces.push(facei);
            }
        }
        let normals1: Vec<Vec3> = g1_faces.iter().map(|f| normals[f]).collect();
        let normals2: Vec<Vec3> = g2_faces.iter().map(|f| normals[f]).collect();
        let g1 = GrowthGroup { growth_vector: calc_growth_vector(&normals1)?, faces: g1_faces, new_points: Vec::new() };
        let g2 = GrowthGroup { growth_vector: calc_growth_vector(&normals2)?, faces: g2_faces, new_points: Vec::new() };
        Ok(Self { growth_groups: vec![g1, g2], separating_direction, domain_split: false, wedge_domain: -1 })
    }
}

/// Where a point's growth vector lives (upstream keeps a pointer).
#[derive(Clone, Copy, Debug)]
pub(crate) enum Gw {
    /// `growthvectors[pi]`.
    Point(PointIndex),
    /// The growth vector of group `.1` of special point `.0`.
    Group(PointIndex, usize),
    /// `non_bl_growth_vectors[pi]`.
    NonBl(PointIndex),
}

/// For each point, the surface elements containing it, ascending
/// (`CreatePoint2SurfaceElementTable`).
fn point2sel(mesh: &Mesh) -> Vec<Vec<SurfaceElementIndex>> {
    let mut t = vec![Vec::new(); mesh.points().len()];
    for (i, el) in mesh.surface_elements().iter().enumerate() {
        for &pi in el.pnums() {
            t[pidx(pi)].push(SurfaceElementIndex::from_usize(i));
        }
    }
    for r in &mut t {
        r.sort();
    }
    t
}

/// The surface elements with both points of segment `seg`, in the order of
/// its smaller vertex's elements (`GetSegmentSurfaceElements`).
fn segment_surface_elements(p2sel: &[Vec<SurfaceElementIndex>], seg: &Segment) -> Vec<SurfaceElementIndex> {
    let (v1, v2) = if seg[1] < seg[0] { (seg[1], seg[0]) } else { (seg[0], seg[1]) };
    let els2 = &p2sel[pidx(v2)];
    p2sel[pidx(v1)].iter().copied().filter(|e| els2.contains(e)).collect()
}

/// Is every segment of the mesh there once (not once per face)
/// (`HaveSingleSegments`)?
fn have_single_segments(mesh: &Mesh, p2sel: &[Vec<SurfaceElementIndex>]) -> bool {
    let mut v2seg = vec![Vec::new(); mesh.points().len()];
    for (i, s) in mesh.segments().iter().enumerate() {
        v2seg[pidx(s[0])].push(i);
        v2seg[pidx(s[1])].push(i);
    }
    for (segi, seg) in mesh.segments().iter().enumerate() {
        if segment_surface_elements(p2sel, seg).len() < 2 {
            continue;
        }
        let (pi0, pi1) = (seg[0].min(seg[1]), seg[0].max(seg[1]));
        for &other in &v2seg[pidx(seg[0])] {
            if other == segi {
                continue;
            }
            let so = mesh.segments()[other];
            if so[0].min(so[1]) == pi0 && so[0].max(so[1]) == pi1 {
                return false;
            }
        }
        return true;
    }
    true
}

/// A boundary layer generator (`BoundaryLayerTool`).
pub struct BoundaryLayerTool<'m> {
    pub(crate) mesh: &'m mut Mesh,
    pub(crate) params: BoundaryLayerParameters,
    pub(crate) growthvectors: Vec<Vec3>,
    pub(crate) non_bl_growth_vectors: BTreeMap<PointIndex, Vec3>,
    pub(crate) p2sel: Vec<Vec<SurfaceElementIndex>>,
    pub(crate) domains: Vec<bool>,
    pub(crate) is_edge_moved: Vec<bool>,
    pub(crate) is_boundary_projected: Vec<bool>,
    pub(crate) is_boundary_moved: Vec<bool>,
    pub(crate) moved_segs: Vec<usize>,
    pub(crate) max_edge_nr: i32,
    pub(crate) nfd_old: usize,
    pub(crate) ndom_old: i32,
    pub(crate) new_mat_nrs: Vec<i32>,
    pub(crate) moved_surfaces: Vec<bool>,
    pub(crate) np: usize,
    pub(crate) nseg: usize,
    pub(crate) nse: usize,
    pub(crate) first_new_pi: PointIndex,
    pub(crate) total_height: f64,
    pub(crate) point_types: Vec<PointType>,
    pub(crate) par_heights: Vec<f64>,
    pub(crate) par_surfid: Vec<i32>,
    pub(crate) insert_only_volume_elements: bool,
    pub(crate) par_new_mat: BTreeMap<String, String>,
    pub(crate) have_material_map: bool,
    pub(crate) par_project_boundaries: Vec<i32>,
    pub(crate) have_single_segments: bool,
    pub(crate) old_segments: Vec<Segment>,
    pub(crate) free_segments: Vec<Segment>,
    pub(crate) segments: Vec<Segment>,
    pub(crate) new_segments: Vec<Segment>,
    pub(crate) new_segments_on_moved_bnd: Vec<Segment>,
    pub(crate) seg_face: Vec<i32>,
    pub(crate) new_sels: Vec<Element2d>,
    pub(crate) new_sels_on_moved_bnd: Vec<Element2d>,
    pub(crate) mapto: Vec<Vec<PointIndex>>,
    pub(crate) mapfrom: Vec<PointIndex>,
    pub(crate) surfacefacs: Vec<f64>,
    pub(crate) si_map: Vec<i32>,
    pub(crate) special_boundary_points: BTreeMap<PointIndex, SpecialBoundaryPoint>,
    pub(crate) growth_vector_map: BTreeMap<PointIndex, (Gw, f64)>,
    pub(crate) wedge_elements: Vec<ElementIndex>,
}

/// Generates the boundary layer (`GenerateBoundaryLayer`).
///
/// # Errors
///
/// As upstream throws: a chosen boundary not between a grown and another
/// domain, no material for an extruded boundary, overlapping layers.
pub fn generate_boundary_layer(mesh: &mut Mesh, params: &BoundaryLayerParameters) -> Result<(), BoundaryLayerError> {
    let mut tool = BoundaryLayerTool::new(mesh, params.clone())?;
    tool.perform()
}

impl<'m> BoundaryLayerTool<'m> {
    /// Sets up the tool (`BoundaryLayerTool(mesh, params)`).
    ///
    /// # Errors
    ///
    /// If no new material is given for a layer grown outside.
    pub fn new(mesh: &'m mut Mesh, params: BoundaryLayerParameters) -> Result<Self, BoundaryLayerError> {
        let mut t = Self {
            mesh,
            params,
            growthvectors: Vec::new(),
            non_bl_growth_vectors: BTreeMap::new(),
            p2sel: Vec::new(),
            domains: Vec::new(),
            is_edge_moved: Vec::new(),
            is_boundary_projected: Vec::new(),
            is_boundary_moved: Vec::new(),
            moved_segs: Vec::new(),
            max_edge_nr: -1,
            nfd_old: 0,
            ndom_old: 0,
            new_mat_nrs: Vec::new(),
            moved_surfaces: Vec::new(),
            np: 0,
            nseg: 0,
            nse: 0,
            first_new_pi: PointIndex::INVALID,
            total_height: 0.0,
            point_types: Vec::new(),
            par_heights: Vec::new(),
            par_surfid: Vec::new(),
            insert_only_volume_elements: true,
            par_new_mat: BTreeMap::new(),
            have_material_map: false,
            par_project_boundaries: Vec::new(),
            have_single_segments: true,
            old_segments: Vec::new(),
            free_segments: Vec::new(),
            segments: Vec::new(),
            new_segments: Vec::new(),
            new_segments_on_moved_bnd: Vec::new(),
            seg_face: Vec::new(),
            new_sels: Vec::new(),
            new_sels_on_moved_bnd: Vec::new(),
            mapto: Vec::new(),
            mapfrom: Vec::new(),
            surfacefacs: Vec::new(),
            si_map: Vec::new(),
            special_boundary_points: BTreeMap::new(),
            growth_vector_map: BTreeMap::new(),
            wedge_elements: Vec::new(),
        };
        t.process_parameters()?;
        if !t.domains.iter().any(|&b| b) {
            return Ok(t);
        }
        t.mesh.update_topology();
        t.old_segments = t.mesh.segments().to_vec();
        let p2sel = point2sel(t.mesh);
        t.have_single_segments = have_single_segments(t.mesh, &p2sel);
        t.build_segments(&p2sel);
        t.np = t.mesh.points().len();
        t.first_new_pi = PointIndex::from_usize(t.np);
        t.nse = t.mesh.surface_elements().len();
        t.nseg = t.segments.len();
        t.p2sel = p2sel;
        t.nfd_old = t.mesh.nfd();
        t.moved_surfaces = vec![false; t.nfd_old + 1];
        t.si_map = (0..=t.nfd_old as i32).collect();
        Ok(t)
    }

    fn fd(&self, nr1: i32) -> &FaceRegion {
        self.mesh.face_descriptor(FaceRegionIndex::from_nr1(nr1)).expect("face descriptor")
    }

    fn fd_mut(&mut self, nr1: i32) -> &mut FaceRegion {
        self.mesh.face_descriptor_mut(FaceRegionIndex::from_nr1(nr1)).expect("face descriptor")
    }

    fn pt(&self, pi: PointIndex) -> Point3 {
        *self.mesh.points()[pidx(pi)].point()
    }

    /// The unit normal of a surface element (`getNormal`).
    pub(crate) fn normal_of(&self, el: &Element2d) -> Vec3 {
        let v0 = self.pt(el[0]);
        (self.pt(el[1]) - v0).cross(&(self.pt(el[2]) - v0)).normalized()
    }

    /// The growth vector at `g`.
    pub(crate) fn gw(&self, g: Gw) -> Vec3 {
        match g {
            Gw::Point(pi) => self.growthvectors[pidx(pi)],
            Gw::Group(pi, k) => self.special_boundary_points[&pi].growth_groups[k].growth_vector,
            Gw::NonBl(pi) => self.non_bl_growth_vectors[&pi],
        }
    }

    pub(crate) fn gw_mut(&mut self, g: Gw) -> &mut Vec3 {
        match g {
            Gw::Point(pi) => &mut self.growthvectors[pidx(pi)],
            Gw::Group(pi, k) => {
                &mut self.special_boundary_points.get_mut(&pi).expect("special point").growth_groups[k].growth_vector
            }
            Gw::NonBl(pi) => self.non_bl_growth_vectors.get_mut(&pi).expect("growth vector"),
        }
    }

    /// `ProcessParameters`.
    fn process_parameters(&mut self) -> Result<(), BoundaryLayerError> {
        let nfd = self.mesh.nfd() as i32;
        let fdname =
            |m: &Mesh, i: i32| m.face_descriptor(FaceRegionIndex::from_nr1(i)).expect("fd").name.get().to_owned();
        match &self.params.boundary {
            Selection::Nr(bc) => {
                for i in 1..=nfd {
                    if self.fd(i).bcproperty() == *bc {
                        self.par_surfid.push(i);
                    }
                }
            }
            Selection::Name(s) => {
                let mut boundaries = vec![false; nfd as usize + 1];
                for i in 1..=nfd {
                    if name_matches(&fdname(self.mesh, i), s) {
                        boundaries[i as usize] = true;
                        if let Selection::Name(dom_pattern) = &self.params.domain {
                            let fd = self.fd(i);
                            let mat1 =
                                fd.domain_in() > 0 && name_matches(self.mesh.material(fd.domain_in()), dom_pattern);
                            let mat2 =
                                fd.domain_out() > 0 && name_matches(self.mesh.material(fd.domain_out()), dom_pattern);
                            if mat1 == mat2 {
                                boundaries[i as usize] = false;
                            }
                        }
                    }
                }
                for i in 1..=nfd {
                    if boundaries[i as usize] {
                        self.par_surfid.push(i);
                    }
                }
            }
            Selection::List(ids) => self.par_surfid.extend_from_slice(ids),
        }

        self.insert_only_volume_elements = self.params.new_material.is_none();
        match &self.params.new_material {
            Some(NewMaterial::Single(mat)) => {
                self.par_new_mat.insert(".*".into(), mat.clone());
            }
            Some(NewMaterial::Map(m)) => {
                self.par_new_mat = m.clone();
                self.have_material_map = true;
            }
            None => {}
        }

        match &self.params.project_boundaries {
            Some(ProjectBoundaries::Name(s)) => {
                for i in 1..=nfd {
                    if name_matches(&fdname(self.mesh, i), s) {
                        self.par_project_boundaries.push(i);
                    }
                }
            }
            Some(ProjectBoundaries::List(ids)) => self.par_project_boundaries.extend_from_slice(ids),
            None => {}
        }

        // the layer must end on periodic faces, else their points move off
        // the face
        {
            let idents = self.mesh.identifications();
            let mut periodic_point = vec![false; self.mesh.points().len()];
            for nr in 1..=idents.max_nr() {
                if idents.typ(nr) == IdType::PERIODIC {
                    for pair in idents.pairs(nr) {
                        for pi in pair {
                            periodic_point[pidx(pi)] = true;
                        }
                    }
                }
            }
            let mut periodic_face = vec![true; nfd as usize + 1];
            periodic_face[0] = false;
            for sel in self.mesh.surface_elements() {
                for &pi in sel.pnums() {
                    if !periodic_point[pidx(pi)] {
                        periodic_face[sel.index().nr1() as usize] = false;
                    }
                }
            }
            for i in 1..=nfd {
                if periodic_face[i as usize]
                    && !self.par_surfid.contains(&i)
                    && !self.par_project_boundaries.contains(&i)
                {
                    self.par_project_boundaries.push(i);
                }
            }
        }

        self.par_heights = self.params.thickness.clone();

        let nr_domains = self.mesh.n_domains();
        self.domains = vec![false; nr_domains as usize + 1];
        match &self.params.domain {
            Selection::Name(p) => {
                for i in 1..=nr_domains {
                    if name_matches(self.mesh.material(i), p) {
                        self.domains[i as usize] = true;
                    }
                }
            }
            Selection::Nr(d) => {
                if let Some(b) = usize::try_from(*d).ok().and_then(|d| self.domains.get_mut(d)) {
                    *b = true;
                }
            }
            Selection::List(ds) => {
                for &d in ds {
                    if let Some(b) = usize::try_from(d).ok().and_then(|d| self.domains.get_mut(d)) {
                        *b = true;
                    }
                }
            }
        }
        if !self.domains.iter().any(|&b| b) {
            return Ok(());
        }
        self.total_height = 0.0;
        for h in &self.par_heights {
            self.total_height += h;
        }
        self.max_edge_nr = -1;
        for seg in self.mesh.segments() {
            if seg.index().nr1() > self.max_edge_nr {
                self.max_edge_nr = seg.index().nr1();
            }
        }
        let mut ndom = self.mesh.n_domains();
        self.ndom_old = ndom;
        self.new_mat_nrs = vec![-1; nfd as usize + 1];
        if self.insert_only_volume_elements {
            for i in 1..=nfd {
                let (domin, domout) = (self.fd(i).domain_in(), self.fd(i).domain_out());
                for dom in [domin, domout] {
                    if test(&self.domains, dom) {
                        let mut dom = dom;
                        if self.params.outside {
                            dom = domin + domout - dom;
                            if dom == 0 {
                                return Err(err(
                                    "No new material specified for boundarylayer on the outside of domain",
                                ));
                            }
                        }
                        self.new_mat_nrs[i as usize] = dom;
                    }
                }
            }
        } else {
            for (bcname, matname) in self.par_new_mat.clone() {
                ndom += 1;
                self.mesh.set_material(ndom, &matname);
                for i in 1..=nfd {
                    if name_matches(&fdname(self.mesh, i), &bcname) {
                        self.new_mat_nrs[i as usize] = ndom;
                    }
                }
            }
        }
        if !self.params.outside {
            for b in &mut self.domains {
                *b = !*b;
            }
        }
        Ok(())
    }

    /// Duplicates segments per adjacent face, or keeps them, so that all
    /// geometry types look alike (`BuildSegments`).
    fn build_segments(&mut self, p2sel: &[Vec<SurfaceElementIndex>]) {
        for seg in self.mesh.segments().to_vec() {
            if self.mesh.has_edge_descriptor(&seg) {
                let ed = self.mesh.edge_descriptor(seg.index()).expect("edge descriptor");
                if ed.domain_in() == ed.domain_out() && ed.domain_in() > 0 {
                    self.free_segments.push(seg);
                    continue;
                }
            }
            if !self.have_single_segments {
                self.segments.push(seg);
                let face = if self.mesh.has_edge_descriptor(&seg) {
                    self.mesh.edge_descriptor(seg.index()).expect("edge descriptor").index().nr1()
                } else {
                    seg.index().nr1()
                };
                self.seg_face.push(face);
                continue;
            }
            for seli in segment_surface_elements(p2sel, &seg) {
                let mut seg = seg;
                let sel = &self.mesh.surface_elements()[seli.idx().expect("element")];
                let np = sel.np();
                for i in 0..np {
                    if sel[i] == seg[0] {
                        if sel[(i + 1) % np] != seg[1] {
                            let (a, b) = (seg[0], seg[1]);
                            seg[0] = b;
                            seg[1] = a;
                        }
                        break;
                    }
                }
                self.segments.push(seg);
                self.seg_face.push(sel.index().nr1());
            }
        }
    }

    /// `CreateNewFaceDescriptors`.
    fn create_new_face_descriptors(&mut self) -> Result<(), BoundaryLayerError> {
        self.surfacefacs = vec![0.0; self.nfd_old + 1];
        for i in 1..=self.nfd_old as i32 {
            let name = self.fd(i).name.get().to_owned();
            if self.par_surfid.contains(&i) {
                let is_in = test(&self.domains, self.fd(i).domain_in());
                if is_in != test(&self.domains, self.fd(i).domain_out()) {
                    let new_si = self.mesh.nfd() as i32 + 1;
                    self.surfacefacs[i as usize] = if is_in { 1.0 } else { -1.0 };
                    self.moved_surfaces[i as usize] = true;
                    if !self.insert_only_volume_elements {
                        let fd = self.fd(i).clone();
                        let nm = self.new_mat_nrs[i as usize];
                        let mut new_fd = FaceRegion::new(
                            -1,
                            if is_in { nm } else { fd.domain_in() },
                            if is_in { fd.domain_out() } else { nm },
                            -1,
                        );
                        new_fd.set_bcproperty(new_si);
                        new_fd.set_surfcolour(fd.surfcolour());
                        self.mesh.add_face_descriptor(new_fd);
                        self.si_map[i as usize] = new_si;
                        self.mesh.set_bc_name(new_si - 1, &format!("mapped_{name}"));
                    }
                }
                if self.params.disable_curving {
                    self.fd_mut(i).set_surfnr(-1);
                }
            }
        }
        for &si in &self.par_surfid {
            if self.surfacefacs.get(si as usize).copied().unwrap_or(0.0) == 0.0 {
                return Err(err(format!("Surface {si} is not a boundary of the domain to be grown into!")));
            }
        }
        Ok(())
    }

    /// `CreateFaceDescriptorsSides`.
    fn create_face_descriptors_sides(&mut self) {
        if self.insert_only_volume_elements {
            return;
        }
        let mut face_done = vec![false; self.mesh.nfd() + 1];
        for k in 0..self.mesh.surface_elements().len() {
            let sel = self.mesh.surface_elements()[k];
            let facei = sel.index().nr1();
            if face_done[facei as usize] {
                continue;
            }
            let point_moved = sel.pnums().iter().any(|&pi| self.growthvectors[pidx(pi)].length() > 0.0);
            if point_moved && !test(&self.moved_surfaces, facei) {
                let new_si = self.mesh.nfd() as i32 + 1;
                let fd_name = self.fd(facei).name.get().to_owned();
                let si = if self.params.sides_keep_surfaceindex.unwrap_or(!self.params.outside) { facei } else { -1 };
                let mut new_fd = FaceRegion::new(si, -1, -1, si);
                new_fd.set_bcproperty(new_si);
                self.mesh.add_face_descriptor(new_fd);
                self.si_map[facei as usize] = new_si;
                self.mesh.set_bc_name(new_si - 1, &fd_name);
                face_done[facei as usize] = true;
            }
        }
    }

    /// One normal per face at each surface point, combined into its growth
    /// vector (`CalculateGrowthVectors`).
    fn calculate_growth_vectors(&mut self) {
        self.growthvectors = vec![Vec3::splat(0.0); self.np];
        for k in 0..self.mesh.points().len() {
            let pi = PointIndex::from_usize(k);
            if self.mesh.points()[k].typ() == PointType::Inner {
                continue;
            }
            let mut normals: BTreeMap<i32, Vec3> = BTreeMap::new();
            for &sei in &self.p2sel[k] {
                let sel = self.mesh.surface_elements()[sei.idx().expect("element")];
                let facei = sel.index().nr1();
                if !self.par_surfid.contains(&facei) {
                    continue;
                }
                let n = self.surfacefacs[facei as usize] * self.normal_of(&sel);
                let np = sel.np();
                let itrig = sel.pnums().iter().position(|&p| p == pi).map_or(-1, |p| p as i64) + np as i64;
                // PNumMod is 1-based: `itrig + 1` is the point itself, so v0
                // is zero and the angle weight always pi/2 (kept from upstream)
                let at = |i: i64| sel[((i - 1).rem_euclid(np as i64)) as usize];
                let v0 = (self.pt(at(itrig + 1)) - self.pt(pi)).normalized();
                let v1 = (self.pt(at(itrig - 1)) - self.pt(pi)).normalized();
                let e = normals.entry(facei).or_insert(Vec3::splat(0.0));
                *e += acos(v0 * v1) * n;
            }
            for n in normals.values_mut() {
                *n *= 1.0 / n.length();
            }
            let ns: Vec<Vec3> = normals.values().copied().collect();
            if self.split_at_interface(pi, &normals) {
                continue;
            }
            match calc_growth_vector(&ns) {
                Ok(g) => self.growthvectors[k] = g,
                Err(SpecialPoint) => {
                    let sp = SpecialBoundaryPoint::new(&normals).expect("growth groups of a special point");
                    self.growthvectors[k] = sp.growth_groups[0].growth_vector;
                    self.special_boundary_points.insert(pi, sp);
                }
            }
        }
    }

    /// At an interface between two grown domains, each grows from its own
    /// faces (`SplitAtInterface`).
    fn split_at_interface(&mut self, pi: PointIndex, normals: &BTreeMap<i32, Vec3>) -> bool {
        if !self.insert_only_volume_elements || self.par_project_boundaries.is_empty() {
            return false;
        }
        let grown_domain = |s: &Self, facei: i32| {
            let fd = s.fd(facei);
            if test(&s.domains, fd.domain_in()) {
                fd.domain_out()
            } else {
                fd.domain_in()
            }
        };
        let mut faces_of_domain: BTreeMap<i32, Vec<i32>> = BTreeMap::new();
        for &facei in normals.keys() {
            faces_of_domain.entry(grown_domain(self, facei)).or_default().push(facei);
        }
        if faces_of_domain.len() != 2 {
            return false;
        }
        let doms: Vec<i32> = faces_of_domain.keys().copied().collect();
        let (dom0, dom1) = (doms[0], doms[1]);
        let mut n_interface = Vec3::splat(0.0);
        for &sei in &self.p2sel[pidx(pi)] {
            let sel = self.mesh.surface_elements()[sei.idx().expect("element")];
            let facei = sel.index().nr1();
            if !self.par_project_boundaries.contains(&facei) {
                continue;
            }
            let (din, dout) = (self.fd(facei).domain_in(), self.fd(facei).domain_out());
            if (din == dom0 && dout == dom1) || (din == dom1 && dout == dom0) {
                let mut n = self.normal_of(&sel);
                if n * n_interface < 0.0 {
                    n = -n;
                }
                n_interface += n;
            }
        }
        if n_interface.length2() == 0.0 {
            return false;
        }
        n_interface.normalize();
        let doms = [dom0, dom1];
        let mut gws = [Vec3::splat(0.0); 2];
        for i in 0..2 {
            let ns: Vec<Vec3> = faces_of_domain[&doms[i]].iter().map(|f| normals[f]).collect();
            match calc_growth_vector(&ns) {
                Ok(g) => gws[i] = g,
                Err(SpecialPoint) => return false,
            }
        }
        if gws[0] * gws[1] > 0.99 * gws[0].length() * gws[1].length() {
            return false;
        }
        let tangentiality = |i: usize| (gws[i] * n_interface).abs() / gws[i].length();
        let along = if tangentiality(0) <= tangentiality(1) { 0 } else { 1 };
        let other = 1 - along;
        let g_along = gws[along] - (gws[along] * n_interface) * n_interface;
        if g_along.length2() == 0.0 {
            return false;
        }
        let mut sp = SpecialBoundaryPoint {
            domain_split: true,
            wedge_domain: doms[other],
            separating_direction: Vec3::splat(0.0),
            growth_groups: Vec::new(),
        };
        for i in [along, other] {
            sp.growth_groups.push(GrowthGroup {
                faces: faces_of_domain[&doms[i]].clone(),
                growth_vector: if i == along { g_along } else { gws[i] },
                new_points: Vec::new(),
            });
        }
        self.special_boundary_points.insert(pi, sp);
        self.growthvectors[pidx(pi)] = g_along;
        true
    }

    /// For each moved segment, the segments with the same points and how
    /// their faces relate to the layer (`BuildSegMap`).
    fn build_seg_map(&mut self) -> Vec<Vec<(usize, i32)>> {
        let n = self.segments.len();
        let mut segs_done = vec![false; n];
        let mut segmap: Vec<Vec<(usize, i32)>> = vec![Vec::new(); n];
        self.is_edge_moved = vec![false; (self.max_edge_nr + 1).max(0) as usize];
        self.is_boundary_projected = vec![false; self.nfd_old + 1];
        self.is_boundary_moved = vec![false; self.nfd_old + 1];
        for si in 0..n {
            if segs_done[si] {
                continue;
            }
            let segi = self.segments[si];
            if !test(&self.moved_surfaces, self.seg_face[si]) {
                continue;
            }
            segs_done[si] = true;
            segmap[si].push((si, 0));
            self.moved_segs.push(si);
            if let Some(b) = self.is_edge_moved.get_mut(segi.index().nr1() as usize) {
                *b = true;
            }
            for sj in 0..n {
                if segs_done[sj] {
                    continue;
                }
                let segj = self.segments[sj];
                if (segi[0] == segj[0] && segi[1] == segj[1]) || (segi[0] == segj[1] && segi[1] == segj[0]) {
                    segs_done[sj] = true;
                    let fj = self.seg_face[sj];
                    let (din, dout) = (self.fd(fj).domain_in(), self.fd(fj).domain_out());
                    let typ = if test(&self.moved_surfaces, fj) {
                        self.moved_segs.push(sj);
                        0
                    } else if test(&self.domains, din) && test(&self.domains, dout) {
                        if din == 0 || dout == 0 {
                            self.is_boundary_projected[fj as usize] = true;
                        }
                        2
                    } else if !test(&self.domains, din) && !test(&self.domains, dout) {
                        self.is_boundary_moved[fj as usize] = true;
                        3
                    } else {
                        self.is_boundary_projected[fj as usize] = true;
                        1
                    };
                    segmap[si].push((sj, typ));
                }
            }
        }
        segmap
    }

    /// Projects growth vectors onto the boundaries the layer ends on
    /// (`ProjectGrowthVectorsOnSurface`).
    fn project_growth_vectors_on_surface(&mut self) -> Vec<bool> {
        let mut in_surface_direction = vec![false; self.nfd_old + 1];
        if self.params.grow_edges {
            for k in 0..self.mesh.surface_elements().len() {
                let sel = self.mesh.surface_elements()[k];
                let fi = sel.index().nr1();
                if !test(&self.is_boundary_projected, fi) {
                    continue;
                }
                let n = self.normal_of(&sel);
                let nv = sel.nv();
                for i in 0..sel.np() {
                    let pi = sel[i];
                    if self.growthvectors[pidx(pi)].length2() == 0.0 {
                        continue;
                    }
                    let next = sel[(i + 1) % nv];
                    let prev = sel[if i == 0 { nv - 1 } else { i - 1 }];
                    let v1 = (self.pt(next) - self.pt(pi)).normalized();
                    let v2 = (self.pt(prev) - self.pt(pi)).normalized();
                    let v3 = self.growthvectors[pidx(pi)].normalized();
                    let tol = v1.length() * 1e-12;
                    if v1 * v3 > -tol && v2 * v3 > -tol {
                        in_surface_direction[fi as usize] = true;
                    } else {
                        continue;
                    }
                    if !self.par_project_boundaries.contains(&fi) {
                        continue;
                    }
                    let g = &mut self.growthvectors[pidx(pi)];
                    let ng = n * *g;
                    let gg = *g * *g;
                    let nn = n * n;
                    let a = -ng * ng / (ng * ng - nn * gg);
                    let b = ng * gg / (ng * ng - nn * gg);
                    *g += a * *g + b * n;
                }
            }
            for k in 0..self.mesh.surface_elements().len() {
                let sel = self.mesh.surface_elements()[k];
                let fi = sel.index().nr1();
                if !test(&self.is_boundary_moved, fi) || !self.par_project_boundaries.contains(&fi) {
                    continue;
                }
                let n = self.normal_of(&sel);
                for &pi in sel.pnums() {
                    let g = &mut self.growthvectors[pidx(pi)];
                    if g.length2() == 0.0 {
                        continue;
                    }
                    *g -= (*g * n) / (n * n) * n;
                }
            }
        } else {
            for seg in self.segments.clone() {
                let mut count = 0;
                for (si2, seg2) in self.segments.iter().enumerate() {
                    if ((seg[0] == seg2[0] && seg[1] == seg2[1]) || (seg[0] == seg2[1] && seg[1] == seg2[0]))
                        && self.par_surfid.contains(&self.seg_face[si2])
                    {
                        count += 1;
                    }
                }
                if count == 1 {
                    self.growthvectors[pidx(seg[0])] = Vec3::splat(0.0);
                    self.growthvectors[pidx(seg[1])] = Vec3::splat(0.0);
                }
            }
        }
        in_surface_direction
    }
}
