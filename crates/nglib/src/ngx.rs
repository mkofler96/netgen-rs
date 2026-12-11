//! The mesh interface finite element codes use (`nginterface_v2.cpp`'s
//! `Ngx_Mesh`, and the 1-based `Ng_*` functions of `nginterface.cpp` over
//! the same mesh): elements with their vertices, edges and faces, nodes,
//! element transformations with derivatives, refinement hierarchies,
//! point location, refinement and curving.
//!
//! Upstream keeps one global mesh and geometry; an [`NgxMesh`] owns them.
//! Edges and faces are numbered from 0 like `Ngx_Mesh`; the `ng_*`
//! methods use the 1-based numbers of `nginterface.cpp`. Not ported: MPI
//! distribution, the visualization and Tcl hooks, sockets and the status
//! and thread functions.

use netgen_gprim::{Mat, Point3, Vec3};
use netgen_mesh::clusters::AnisotropicClusters;
use netgen_mesh::index::{ElementIndex, SurfaceElementIndex};
use netgen_mesh::meshtopology::{MeshTopology, TopologyOptions};
use netgen_mesh::{ElementType, Mesh, PointIndex};
use netgen_meshing::bisect::{bisect, BisectionInfo, BisectionOptions};
use netgen_meshing::curvedelems::{build_curved_elements, Ad, CurvedEvaluator, EvaluatorTopology, Scalar};
use netgen_meshing::geometry::RefinementGeometry;
use netgen_meshing::hprefinement::{hp_refinement, HpRefinement, SplittingType};
use netgen_meshing::pointsearch::{ElementMaps, PointSearch};
use netgen_meshing::secondorder::make_second_order;

use crate::StraightGeometry;

/// The refinement kinds of [`NgxMesh::refine`] (`NG_REFINEMENT_TYPE`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefinementType {
    /// Bisect the marked elements (`NG_REFINE_H`).
    H,
    /// Raise the order of the marked elements (`NG_REFINE_P`).
    P,
    /// Raise the order of marked elements away from singularities, bisect
    /// the others (`NG_REFINE_HP`).
    Hp,
}

/// An element as `Ngx_Mesh::GetElement` returns it (`Ng_Element`), all
/// numbers 0-based.
#[derive(Clone, Debug, PartialEq)]
pub struct NgElement {
    /// The type; `None` for point elements (`NG_PNT`).
    pub typ: Option<ElementType>,
    /// The region, 1-based as upstream stores it (`GetIndex` is one less).
    pub index: i32,
    /// The region's name.
    pub mat: String,
    /// All points.
    pub points: Vec<usize>,
    /// The vertices.
    pub vertices: Vec<usize>,
    /// The topology edges (-1 for none).
    pub edges: Vec<i64>,
    /// The topology faces (-1 for none).
    pub faces: Vec<i64>,
    /// The facets: points of 1D, edges of 2D, faces of 3D elements.
    pub facets: Vec<i64>,
    /// Is the element curved?
    pub is_curved: bool,
    /// The newest vertex of bisection, -1 if none.
    pub newest_vertex: i32,
}

/// A mesh with its geometry and topology (`Ngx_Mesh`).
pub struct NgxMesh {
    mesh: Mesh,
    geometry: Box<dyn RefinementGeometry>,
    options: TopologyOptions,
    topology: MeshTopology,
    evaltopo: EvaluatorTopology,
    clusters: AnisotropicClusters,
    hp: Option<(HpRefinement, EvaluatorTopology)>,
}

fn pidx(p: PointIndex) -> usize {
    p.idx().expect("invalid point")
}

fn nr0(x: Option<usize>) -> i64 {
    x.map_or(-1, |v| v as i64)
}

/// The shape functions of a linear volume element and their derivatives
/// (`GetShape`, `GetDShape`).
fn element_shapes(typ: ElementType, p: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    match typ {
        ElementType::Tet => {
            let shape = vec![p[0], p[1], p[2], 1.0 - p[0] - p[1] - p[2]];
            let d = vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, -1.0, -1.0]];
            (shape, d)
        }
        ElementType::Prism => {
            let shape = vec![
                p[0] * (1.0 - p[2]),
                p[1] * (1.0 - p[2]),
                (1.0 - p[0] - p[1]) * (1.0 - p[2]),
                p[0] * p[2],
                p[1] * p[2],
                (1.0 - p[0] - p[1]) * p[2],
            ];
            let d = vec![
                [1.0 - p[2], 0.0, -p[0]],
                [0.0, 1.0 - p[2], -p[1]],
                [-(1.0 - p[2]), -(1.0 - p[2]), -(1.0 - p[0] - p[1])],
                [p[2], 0.0, p[0]],
                [0.0, p[2], p[1]],
                [-p[2], -p[2], 1.0 - p[0] - p[1]],
            ];
            (shape, d)
        }
        _ => {
            let x: [Ad<3>; 3] = std::array::from_fn(|i| Ad::<3>::var(p[i], i));
            let s = ad_shapes(typ, x);
            (s.iter().map(|v| v.v).collect(), s.iter().map(|v| v.d).collect())
        }
    }
}

fn ad_shapes<T: Scalar>(typ: ElementType, p: [T; 3]) -> Vec<T> {
    let one = |t: T| t.rsub(1.0);
    match typ {
        ElementType::Pyramid => {
            let noz = one(p[2].clamp_apex());
            let den = noz;
            let xi = p[0].div(den);
            let eta = p[1].div(den);
            vec![
                one(xi).mul(one(eta)).mul(noz),
                xi.mul(one(eta)).mul(noz),
                xi.mul(eta).mul(noz),
                one(xi).mul(eta).mul(noz),
                p[2],
            ]
        }
        ElementType::Hex => {
            let (x, y, z) = (p[0], p[1], p[2]);
            vec![
                one(x).mul(one(y)).mul(one(z)),
                x.mul(one(y)).mul(one(z)),
                x.mul(y).mul(one(z)),
                one(x).mul(y).mul(one(z)),
                one(x).mul(one(y)).mul(z),
                x.mul(one(y)).mul(z),
                x.mul(y).mul(z),
                one(x).mul(y).mul(z),
            ]
        }
        ElementType::Tet => vec![p[0], p[1], p[2], one(p[0]).sub(p[1]).sub(p[2])],
        ElementType::Prism => {
            let l3 = one(p[0]).sub(p[1]);
            vec![
                p[0].mul(one(p[2])),
                p[1].mul(one(p[2])),
                l3.mul(one(p[2])),
                p[0].mul(p[2]),
                p[1].mul(p[2]),
                l3.mul(p[2]),
            ]
        }
        t => panic!("Element :: GetShape not implemented for {t:?}"),
    }
}

impl NgxMesh {
    /// The mesh on `geometry` (the base geometry if none), with the
    /// default topology tables (`Ngx_Mesh(mesh)`).
    pub fn new(mesh: Mesh, geometry: Option<Box<dyn RefinementGeometry>>) -> Self {
        let mut s = Self {
            mesh,
            geometry: geometry.unwrap_or_else(|| Box::new(StraightGeometry)),
            options: TopologyOptions::default(),
            topology: MeshTopology::default(),
            evaltopo: EvaluatorTopology::new(&Mesh::new()),
            clusters: AnisotropicClusters::default(),
            hp: None,
        };
        s.update_topology();
        s
    }

    /// The mesh.
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// The mesh, mutable; call [`NgxMesh::update_topology`] after changing
    /// it.
    pub fn mesh_mut(&mut self) -> &mut Mesh {
        &mut self.mesh
    }

    /// The topology tables.
    pub fn topology(&self) -> &MeshTopology {
        &self.topology
    }

    /// Updates the topology and the clusters (`UpdateTopology`).
    pub fn update_topology(&mut self) {
        self.options = self.mesh.topology_options();
        self.topology = self.mesh.build_topology(self.options);
        self.evaltopo = EvaluatorTopology::new(&self.mesh);
        self.clusters = AnisotropicClusters::new(&self.mesh);
    }

    /// Switches a topology table on or off: "edges", "faces",
    /// "parentedges" or "parentfaces" (`EnableTable`), then updates.
    ///
    /// # Panics
    ///
    /// For other names (upstream throws).
    pub fn enable_table(&mut self, name: &str, set: bool) {
        match name {
            "edges" => self.options.edges = set,
            "faces" => self.options.faces = set,
            "parentedges" => self.options.parent_edges = set,
            "parentfaces" => self.options.parent_faces = set,
            _ => panic!("nothing known about table {name}\nknown are 'edges', 'faces', 'parentedges', 'parentfaces'"),
        }
        self.mesh.set_topology_options(self.options);
        self.update_topology();
    }

    fn evaluator(&self) -> CurvedEvaluator<'_> {
        CurvedEvaluator::with_topology(&self.mesh, &self.evaltopo)
    }

    /// The dimension (`GetDimension`).
    pub fn dimension(&self) -> i32 {
        self.mesh.dimension()
    }

    /// The number of refinement levels (`GetNLevels`).
    pub fn n_levels(&self) -> usize {
        self.mesh.level_nv.len().max(1)
    }

    /// The number of vertices on `level` (`GetNVLevel`).
    pub fn nv_level(&self, level: usize) -> usize {
        self.mesh.level_nv.get(level).map_or(self.mesh.nv(), |&n| n)
    }

    /// The number of elements of dimension `dim` (`GetNElements`).
    pub fn n_elements(&self, dim: i32) -> i64 {
        match dim {
            0 => self.mesh.pointelements.len() as i64,
            1 => self.mesh.segments().len() as i64,
            2 => self.mesh.surface_elements().len() as i64,
            3 => self.mesh.volume_elements().len() as i64,
            _ => -1,
        }
    }

    /// The number of nodes of type `nt`: vertices, edges, faces, cells
    /// (`GetNNodes`).
    pub fn n_nodes(&self, nt: i32) -> i64 {
        match nt {
            0 => self.mesh.nv() as i64,
            1 => self.topology.n_edges() as i64,
            2 => self.topology.n_faces() as i64,
            3 => self.mesh.volume_elements().len() as i64,
            _ => -1,
        }
    }

    /// The number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.mesh.points().len()
    }

    /// Point `nr` (0-based) (`GetPoint`).
    pub fn point(&self, nr: usize) -> Point3 {
        *self.mesh.points()[nr].point()
    }

    /// The region of element `nr` of dimension `dim`, 1-based: point
    /// elements, segments and volume elements their index, surface elements
    /// their boundary condition number (`GetElementIndex`).
    pub fn element_index(&self, dim: i32, nr: usize) -> i32 {
        let m = &self.mesh;
        match dim {
            0 => m.pointelements[nr].index.nr1(),
            1 => m.segments()[nr].index().nr1(),
            2 => m.face_descriptor(m.surface_elements()[nr].index()).map_or(0, |fd| fd.bcproperty()),
            _ => m.volume_elements()[nr].index().nr1(),
        }
    }

    /// Element `nr` (0-based) of dimension `dim` (`GetElement<DIM>`).
    pub fn element(&self, dim: i32, nr: usize) -> NgElement {
        let m = &self.mesh;
        let top = &self.topology;
        match dim {
            0 => {
                let el = &m.pointelements[nr];
                let p = pidx(el.pnum);
                NgElement {
                    typ: None,
                    index: el.index.nr1(),
                    mat: m.region_name(0, el.index.nr1()).to_owned(),
                    points: vec![p],
                    vertices: vec![p],
                    edges: Vec::new(),
                    faces: Vec::new(),
                    facets: vec![p as i64],
                    is_curved: false,
                    newest_vertex: -1,
                }
            }
            1 => {
                let el = &m.segments()[nr];
                let ed = m.edge_descriptor(el.index());
                let points: Vec<usize> = el.pnums().iter().filter(|p| p.is_valid()).map(|&p| pidx(p)).collect();
                let edges = vec![nr0(top.segment_edge(nr))];
                let facets = match m.dimension() {
                    3 => Vec::new(),
                    2 => edges.clone(),
                    _ => points[..2].iter().map(|&p| p as i64).collect(),
                };
                NgElement {
                    typ: Some(if el[2].is_valid() { ElementType::Segment3 } else { ElementType::Segment }),
                    index: el.index().nr1(),
                    mat: ed.map_or("default".to_owned(), |e| e.name.get().to_owned()),
                    vertices: points[..2].to_vec(),
                    points,
                    edges,
                    faces: Vec::new(),
                    facets,
                    is_curved: ed.is_some_and(|e| e.edgenr() > 0),
                    newest_vertex: -1,
                }
            }
            2 => {
                let el = &m.surface_elements()[nr];
                let edges: Vec<i64> = top.surface_element_edges(nr).iter().map(|&e| nr0(e)).collect();
                let faces = vec![nr0(top.surface_element_face(nr))];
                let facets = if m.dimension() == 3 { faces.clone() } else { edges.clone() };
                NgElement {
                    typ: Some(el.typ()),
                    index: el.index().nr1(),
                    mat: m.face_descriptor(el.index()).map_or("default".to_owned(), |fd| fd.name.get().to_owned()),
                    points: el.pnums().iter().map(|&p| pidx(p)).collect(),
                    vertices: el.vertices().iter().map(|&p| pidx(p)).collect(),
                    edges,
                    faces,
                    facets,
                    is_curved: el.is_curved(),
                    newest_vertex: i32::from(el.newest_vertex()),
                }
            }
            _ => {
                let el = &m.volume_elements()[nr];
                let faces: Vec<i64> = top.element_faces(nr).iter().map(|&f| nr0(f)).collect();
                NgElement {
                    typ: Some(el.typ()),
                    index: el.index().nr1(),
                    mat: m.material(el.index().nr1()).to_owned(),
                    points: el.pnums().iter().map(|&p| pidx(p)).collect(),
                    vertices: el.vertices().iter().map(|&p| pidx(p)).collect(),
                    edges: top.element_edges(nr).iter().map(|&e| nr0(e)).collect(),
                    facets: faces.clone(),
                    faces,
                    is_curved: el.is_curved(),
                    newest_vertex: i32::from(el.newest_vertex()),
                }
            }
        }
    }

    /// The name of region `region_nr` (0-based) of codimension `codim`
    /// (`GetMaterialCD`).
    pub fn material_cd(&self, codim: i32, region_nr: i32) -> &str {
        let m = &self.mesh;
        match codim {
            0 => m.material(region_nr + 1),
            1 => m.region_name(m.dimension() - 1, region_nr + 1),
            2 => m.region_name(m.dimension() - 2, region_nr + 1),
            _ => m.cd3_name(region_nr),
        }
    }

    /// [`element_transformation`](Self::element_transformation) at each of
    /// `xis` (`MultiElementTransformation<3,3>`). Upstream's multi-point
    /// version evaluates each point like the single-point one wherever
    /// `EvaluateMapping` applies, which covers everything ported here.
    pub fn multi_element_transformation(&self, ei: usize, xis: &[[f64; 3]]) -> Vec<(Point3, [[f64; 3]; 3])> {
        xis.iter().map(|&xi| self.element_transformation(ei, xi)).collect()
    }

    /// [`surface_transformation`](Self::surface_transformation) at each of
    /// `xis` (`MultiElementTransformation<2,3>` and `<2,2>`).
    pub fn multi_surface_transformation(&self, sei: usize, xis: &[[f64; 2]]) -> Vec<(Point3, [[f64; 2]; 3])> {
        xis.iter().map(|&xi| self.surface_transformation(sei, xi)).collect()
    }

    /// [`segment_transformation`](Self::segment_transformation) at each of
    /// `xis` (`MultiElementTransformation<1,3>` and `<1,2>`).
    pub fn multi_segment_transformation(&self, si: usize, xis: &[f64]) -> Vec<(Point3, Vec3)> {
        xis.iter().map(|&xi| self.segment_transformation(si, xi)).collect()
    }

    /// The point of volume element `ei` (0-based) at `xi` and its Jacobian
    /// (`ElementTransformation<3,3>`); through the coarse mesh after hp
    /// refinement.
    pub fn element_transformation(&self, ei: usize, xi: [f64; 3]) -> (Point3, [[f64; 3]; 3]) {
        if let Some((hp, ctopo)) = &self.hp {
            let h = self.mesh.hp_info_volume(ElementIndex::from_usize(ei)).hp_elnr;
            let el = &hp.hpelements[h as usize];
            let (lami, dlami) = element_shapes(self.mesh.volume_elements()[ei].typ(), xi);
            let mut trans = [[0.0; 3]; 3];
            for k in 0..3 {
                for l in 0..3 {
                    for i in 0..el.np {
                        trans[l][k] += el.param[i][l] * dlami[i][k];
                    }
                }
            }
            let mut cxi = [0.0; 3];
            for i in 0..el.np {
                for j in 0..3 {
                    cxi[j] += el.param[i][j] * lami[i];
                }
            }
            let ev = CurvedEvaluator::with_topology(&hp.coarsemesh, ctopo);
            let (x, dc) = ev.element_transformation(el.coarse_elnr, cxi);
            return (x, (Mat::<3, 3>(dc) * Mat::<3, 3>(trans)).0);
        }
        self.evaluator().element_transformation(ei, xi)
    }

    /// The point of surface element `sei` (0-based) at `xi` and its
    /// Jacobian (`ElementTransformation<2,3>` and `<2,2>`).
    pub fn surface_transformation(&self, sei: usize, xi: [f64; 2]) -> (Point3, [[f64; 2]; 3]) {
        if let Some((hp, ctopo)) = &self.hp {
            let h = self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(sei)).hp_elnr;
            let el = &hp.hpelements[h as usize];
            let quad = self.mesh.surface_elements()[sei].typ() == ElementType::Quad;
            let (p0, p1) = (xi[0], xi[1]);
            let (lami, dlami): (Vec<f64>, Vec<[f64; 2]>) = if quad {
                (
                    vec![(1.0 - p0) * (1.0 - p1), p0 * (1.0 - p1), p0 * p1, (1.0 - p0) * p1],
                    vec![[-(1.0 - p1), -(1.0 - p0)], [1.0 - p1, -p0], [p1, p0], [-p1, 1.0 - p0]],
                )
            } else {
                (vec![p0, p1, 1.0 - p0 - p1], vec![[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]])
            };
            let mut trans = [[0.0; 2]; 2];
            for k in 0..2 {
                for l in 0..2 {
                    for i in 0..el.np {
                        trans[l][k] += el.param[i][l] * dlami[i][k];
                    }
                }
            }
            let mut cxi = [0.0; 2];
            for i in 0..el.np {
                for j in 0..2 {
                    cxi[j] += el.param[i][j] * lami[i];
                }
            }
            let ev = CurvedEvaluator::with_topology(&hp.coarsemesh, ctopo);
            let (x, dc) = ev.surface_transformation(el.coarse_elnr, cxi);
            return (x, (Mat::<3, 2>(dc) * Mat::<2, 2>(trans)).0);
        }
        self.evaluator().surface_transformation(sei, xi)
    }

    /// The point of segment `si` (0-based) at `xi` and its derivative
    /// (`ElementTransformation<1,3>`).
    pub fn segment_transformation(&self, si: usize, xi: f64) -> (Point3, Vec3) {
        if let Some((hp, ctopo)) = &self.hp {
            let h = self.mesh.hp_info_segment(netgen_mesh::index::SegmentIndex::from_usize(si)).hp_elnr;
            let el = &hp.hpelements[h as usize];
            let lami = [xi, 1.0 - xi];
            let dlami = [1.0, -1.0];
            let (mut cxi, mut trans) = (0.0, 0.0);
            for i in 0..2 {
                cxi += el.param[i][0] * lami[i];
                trans += el.param[i][0] * dlami[i];
            }
            let ev = CurvedEvaluator::with_topology(&hp.coarsemesh, ctopo);
            let (x, d) = ev.segment_transformation(el.coarse_elnr, cxi);
            return (x, trans * d);
        }
        self.evaluator().segment_transformation(si, xi)
    }

    /// The second derivatives of the map of an element of dimension
    /// `dims` (2 or 3; 1 by differences) at `xi`, `ddx[i * dims * dims +
    /// j * dims + k]` for component `i` (`MultiElementHesse`); by fourth
    /// order differences of the Jacobian where upstream's automatic
    /// differentiation does not apply.
    pub fn element_hesse(&self, dims: usize, nr: usize, xi: &[f64]) -> Vec<f64> {
        let ev = self.evaluator();
        if self.hp.is_none() {
            if dims == 3 {
                if let Some(h) = ev.element_hesse(nr, [xi[0], xi[1], xi[2]]) {
                    return h.iter().flatten().copied().collect();
                }
            }
            if dims == 2 {
                if let Some(h) = ev.surface_hesse(nr, [xi[0], xi[1]]) {
                    let dimr = self.mesh.dimension() as usize;
                    return h[..dimr].iter().flatten().copied().collect();
                }
            }
        }
        let dimr = if dims == 3 { 3 } else { self.mesh.dimension() as usize };
        let eps = 1e-4;
        let shift = [eps, -eps, 2.0 * eps, -2.0 * eps];
        let jac = |p: &[f64]| -> Vec<f64> {
            match dims {
                3 => self.element_transformation(nr, [p[0], p[1], p[2]]).1.iter().flatten().copied().collect(),
                2 => {
                    let d = self.surface_transformation(nr, [p[0], p[1]]).1;
                    d[..dimr].iter().flatten().copied().collect()
                }
                _ => {
                    let d = self.segment_transformation(nr, p[0]).1;
                    (0..dimr).map(|i| d[i]).collect()
                }
            }
        };
        let mut dx = vec![Vec::new(); 4 * dims];
        for j in 0..dims {
            for (s, sh) in shift.iter().enumerate() {
                let mut p = xi[..dims].to_vec();
                p[j] += sh;
                dx[4 * j + s] = jac(&p);
            }
        }
        let mut ddx = vec![0.0; dimr * dims * dims];
        for i in 0..dimr {
            for j in 0..dims {
                for k in 0..dims {
                    ddx[i * dims * dims + j * dims + k] = (8.0 * dx[4 * j][i * dims + k]
                        - 8.0 * dx[4 * j + 1][i * dims + k]
                        - dx[4 * j + 2][i * dims + k]
                        + dx[4 * j + 3][i * dims + k])
                        / (12.0 * eps);
                }
            }
        }
        ddx
    }

    /// The elements and boundary elements at vertex `vnr` (0-based)
    /// (`GetNode<0>`).
    pub fn vertex_node(&self, vnr: usize) -> (Vec<usize>, Vec<usize>) {
        let v = PointIndex::from_usize(vnr);
        let t = &self.topology;
        match self.mesh.dimension() {
            3 => (t.vertex_elements(v).to_vec(), t.vertex_surface_elements(v).to_vec()),
            2 => (t.vertex_surface_elements(v).to_vec(), t.vertex_segments(v).to_vec()),
            1 => (t.vertex_segments(v).to_vec(), t.vertex_point_elements(v).to_vec()),
            _ => (Vec::new(), Vec::new()),
        }
    }

    /// The vertices of edge `nr` (`GetNode<1>`).
    pub fn edge_node(&self, nr: usize) -> [usize; 2] {
        self.topology.edge_vertices(nr).map(pidx)
    }

    /// The vertices of face `nr` and its surface element, -1 if none
    /// (`GetNode<2>`).
    pub fn face_node(&self, nr: usize) -> (Vec<usize>, i64) {
        (
            self.topology.face_vertices(nr).iter().map(|&p| pidx(p)).collect(),
            nr0(self.topology.face_to_surface_element(nr)),
        )
    }

    /// The edges of face `fnr`, 0-based (`GetFaceEdges`).
    pub fn face_edges(&self, fnr: usize) -> Vec<i64> {
        self.topology.face_edges(&self.mesh, fnr, false).iter().map(|e| e - 1).collect()
    }

    /// Sets the refinement flag of element `elnr` (0-based) of dimension
    /// `dim` (`SetRefinementFlag<DIM>`).
    pub fn set_refinement_flag(&mut self, dim: i32, elnr: usize, flag: bool) {
        if dim == 2 {
            self.mesh
                .surface_element_mut(SurfaceElementIndex::from_usize(elnr))
                .expect("element")
                .set_refinement_flag(flag);
        } else {
            self.mesh.volume_element_mut(ElementIndex::from_usize(elnr)).expect("element").set_refinement_flag(flag);
        }
    }

    /// Curves the elements to `order` (`Curve`).
    pub fn curve(&mut self, order: i32) {
        build_curved_elements(self.geometry.as_ref(), &mut self.mesh, order, false);
        self.evaltopo = EvaluatorTopology::new(&self.mesh);
    }

    /// The curving order (`GetCurveOrder`).
    pub fn curve_order(&self) -> i32 {
        self.mesh.curved.order
    }

    /// Bisects the marked elements (`Refine`), then updates the topology
    /// and recurves if curved.
    pub fn refine(&mut self, reftype: RefinementType, onlyonce: bool) {
        let opt = BisectionOptions {
            usemarkedelements: true,
            refine_p: reftype == RefinementType::P,
            refine_hp: reftype == RefinementType::Hp,
            onlyonce,
            ..BisectionOptions::default()
        };
        bisect(&mut self.mesh, self.geometry.as_ref(), &opt, &mut BisectionInfo::default());
        self.update_topology();
        if self.mesh.curved.ishighorder {
            let order = self.mesh.curved.order;
            build_curved_elements(self.geometry.as_ref(), &mut self.mesh, order, false);
            self.evaltopo = EvaluatorTopology::new(&self.mesh);
        }
    }

    /// hp refinement towards the singularities (`HPRefinement`).
    pub fn hp_refinement(&mut self, levels: i32, parameter: f64, setorders: bool, ref_level: bool) {
        let hp = hp_refinement(
            &mut self.mesh,
            self.geometry.as_ref(),
            SplittingType::Hp,
            levels,
            parameter,
            setorders,
            ref_level,
        );
        self.finish_hp(hp);
    }

    /// The Alfeld split of every element (`SplitAlfeld`).
    pub fn split_alfeld(&mut self) {
        let fac = 1.0 / f64::from(self.mesh.dimension() + 1);
        let hp = hp_refinement(&mut self.mesh, self.geometry.as_ref(), SplittingType::Alfeld, 1, fac, true, true);
        self.finish_hp(hp);
    }

    fn finish_hp(&mut self, hp: HpRefinement) {
        let mut coarse = hp.coarsemesh.clone();
        coarse.update_topology();
        let ctopo = EvaluatorTopology::new(&coarse);
        self.update_topology();
        self.hp = Some((HpRefinement { coarsemesh: coarse, hpelements: hp.hpelements }, ctopo));
    }

    /// The refinement level of element `ei` (0-based) in direction `dir`
    /// (1..3) of its hp element, -1 without hp refinement
    /// (`GetHPElementLevel`).
    ///
    /// # Panics
    ///
    /// For an element without hp element or another direction.
    pub fn hp_element_level(&self, ei: usize, dir: i32) -> i32 {
        let Some((hp, _)) = &self.hp else { return -1 };
        let h = if self.mesh.dimension() == 2 {
            self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(ei)).hp_elnr
        } else {
            self.mesh.hp_info_volume(ElementIndex::from_usize(ei)).hp_elnr
        };
        assert!(h >= 0, "Ngx_Mesh::GetHPElementLevel: Wrong hp-element number!");
        let el = &hp.hpelements[h as usize];
        match dir {
            1 => el.levelx,
            2 => el.levely,
            3 => el.levelz,
            _ => panic!("Ngx_Mesh::GetHPElementLevel: dir has to be 1, 2 or 3!"),
        }
    }

    /// The parents of point `ni` (0-based), -1 if none (`GetParentNodes`).
    pub fn parent_nodes(&self, ni: usize) -> [i32; 2] {
        self.mesh.mlbetweennodes.get(ni).map_or([-1, -1], |p| [p[0].nr0(), p[1].nr0()])
    }

    /// The parent of element `ei` (0-based), -1 if none
    /// (`GetParentElement`).
    pub fn parent_element(&self, ei: usize) -> i32 {
        if self.mesh.dimension() == 3 {
            self.mesh.mlparentelement.get(ei).map_or(-1, |p| p.nr0())
        } else {
            self.mesh.mlparentsurfaceelement.get(ei).map_or(-1, |p| p.nr0())
        }
    }

    /// The parent of surface element `ei` (0-based) of a 3D mesh, -1 if
    /// none (`GetParentSElement`).
    pub fn parent_selement(&self, ei: usize) -> i32 {
        if self.mesh.dimension() != 3 {
            return -1;
        }
        self.mesh.mlparentsurfaceelement.get(ei).map_or(-1, |p| p.nr0())
    }

    /// Are the parent edges built? (`HasParentEdges`)
    pub fn has_parent_edges(&self) -> bool {
        self.options.parent_edges
    }

    /// The parents of edge `enr` (`GetParentEdges`).
    pub fn parent_edges(&self, enr: usize) -> (i32, [i64; 3]) {
        let (info, n) = self.topology.parent_edges(enr);
        (info, n.map(nr0))
    }

    /// The parents of face `fnr` (`GetParentFaces`).
    pub fn parent_faces(&self, fnr: usize) -> (i32, [i64; 4]) {
        let (info, n) = self.topology.parent_faces(fnr);
        (info, n.map(nr0))
    }

    /// The number of identifications (`GetNIdentifications`).
    pub fn n_identifications(&self) -> i32 {
        self.mesh.identifications().max_nr()
    }

    /// The type of identification `idnr` (0-based) (`GetIdentificationType`).
    pub fn identification_type(&self, idnr: i32) -> i32 {
        i32::from(self.mesh.identifications().typ(idnr + 1).0)
    }

    /// The point pairs of identification `idnr` (0-based), 0-based
    /// (`GetPeriodicVertices`).
    pub fn periodic_vertices(&self, idnr: i32) -> Vec<[i32; 2]> {
        self.mesh.identifications().pairs(idnr + 1).iter().map(|p| [p[0].nr0(), p[1].nr0()]).collect()
    }

    /// The element of dimension `dim` containing `p` (`None` if there is
    /// none) and the local coordinates (`FindElementOfPoint<DIM>`),
    /// restricted to the regions `indices` if given. Without an element
    /// the coordinates are what the search left, like upstream's.
    pub fn find_element_of_point(
        &self,
        dim: i32,
        p: &[f64],
        build_searchtree: bool,
        indices: Option<&[i32]>,
        tol: f64,
    ) -> (Option<usize>, [f64; 3]) {
        let m = &self.mesh;
        let mut lami = [0.0; 3];
        match dim {
            1 => {
                let mut pp = Point3::new(p[0], 0.0, 0.0);
                if m.dimension() > 1 {
                    pp[1] = p[1];
                }
                if m.dimension() == 3 {
                    pp[2] = p[2];
                }
                for (si, seg) in m.segments().iter().enumerate() {
                    let p1 = *m.points()[pidx(seg[0])].point();
                    let p2 = *m.points()[pidx(seg[1])].point();
                    let v1 = p2 - p1;
                    let v2 = pp - p1;
                    let lam = v1 * v2 / v1.length2();
                    let lam2 = (v2 - lam * v1).length() / v1.length();
                    if (-1e-10..=1.0 + 1e-10).contains(&lam) && lam2 < 1e-10 {
                        lami[0] = 1.0 - lam;
                        return (Some(si), lami);
                    }
                }
                (None, lami)
            }
            2 => {
                let mut pp = Point3::new(p[0], p[1], 0.0);
                if m.dimension() == 3 {
                    pp[2] = p[2];
                }
                let mut search = self.point_search();
                let mut lam3 = [0.0; 3];
                let Some(e) = search.surface_element_of_point(&pp, &mut lam3, indices, build_searchtree, true) else {
                    return (None, lami);
                };
                let typ = m.surface_elements()[e].typ();
                if typ == ElementType::Quad || typ == ElementType::Trig6 {
                    lami[0] = lam3[0];
                    lami[1] = lam3[1];
                } else {
                    lami[0] = 1.0 - lam3[0] - lam3[1];
                    lami[1] = lam3[0];
                }
                (Some(e), lami)
            }
            _ => {
                let mut search = self.point_search();
                let e = search.element_of_point(
                    &Point3::new(p[0], p[1], p[2]),
                    &mut lami,
                    indices,
                    build_searchtree,
                    true,
                    tol,
                );
                (e, lami)
            }
        }
    }

    /// Point location over the element maps of this mesh.
    fn point_search(&self) -> PointSearch<'_> {
        if self.hp.is_none() {
            return PointSearch::new(&self.mesh);
        }
        PointSearch::with_maps(
            &self.mesh,
            ElementMaps {
                element: Box::new(|ei, xi| self.element_transformation(ei, xi)),
                surface: Box::new(|sei, xi| self.surface_transformation(sei, xi)),
                element_curved: Box::new(|ei| self.is_element_curved(ei)),
                surface_curved: Box::new(|sei| self.is_surface_element_curved(sei)),
            },
        )
    }

    /// The surface number of surface element `ei` (1-based) in 3D, the
    /// segment's index in 2D (`GetSurfaceElementSurfaceNumber`).
    pub fn surface_element_surface_number(&self, ei: usize) -> i32 {
        let m = &self.mesh;
        if m.dimension() == 3 {
            m.face_descriptor(m.surface_elements()[ei - 1].index()).map_or(0, |fd| fd.surfnr())
        } else {
            m.segments()[ei - 1].index().nr1()
        }
    }

    /// The face descriptor of surface element `ei` (1-based), -1 in 2D
    /// (`GetSurfaceElementFDNumber`).
    pub fn surface_element_fd_number(&self, ei: usize) -> i32 {
        if self.mesh.dimension() == 3 {
            self.mesh.surface_elements()[ei - 1].index().nr1()
        } else {
            -1
        }
    }

    /// The order of element `enr` (1-based) (`GetElementOrder`).
    pub fn element_order(&self, enr: usize) -> i32 {
        if self.mesh.dimension() == 3 {
            i32::from(self.mesh.hp_info_volume(ElementIndex::from_usize(enr - 1)).orderx)
        } else {
            i32::from(self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(enr - 1)).orderx)
        }
    }

    /// The orders of element `enr` (1-based) (`GetElementOrders`).
    pub fn element_orders(&self, enr: usize) -> [i32; 3] {
        let h = if self.mesh.dimension() == 3 {
            self.mesh.hp_info_volume(ElementIndex::from_usize(enr - 1))
        } else {
            self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(enr - 1))
        };
        [i32::from(h.orderx), i32::from(h.ordery), i32::from(h.orderz)]
    }

    /// Sets the order of element `enr` (1-based) (`SetElementOrder`).
    pub fn set_element_order(&mut self, enr: usize, order: i32) {
        self.set_element_orders(enr, order, order, order);
    }

    /// Sets the orders of element `enr` (1-based) (`SetElementOrders`).
    pub fn set_element_orders(&mut self, enr: usize, ox: i32, oy: i32, oz: i32) {
        if self.mesh.dimension() == 3 {
            self.mesh.set_order_volume(ElementIndex::from_usize(enr - 1), ox, oy, oz);
        } else {
            self.mesh.set_order_surface(SurfaceElementIndex::from_usize(enr - 1), ox, oy);
        }
    }

    /// The order of surface element `enr` (1-based)
    /// (`GetSurfaceElementOrder`).
    pub fn surface_element_order(&self, enr: usize) -> i32 {
        i32::from(self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(enr - 1)).orderx)
    }

    /// The orders of surface element `enr` (1-based)
    /// (`Ng_GetSurfaceElementOrders`).
    pub fn surface_element_orders(&self, enr: usize) -> [i32; 2] {
        let h = self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(enr - 1));
        [i32::from(h.orderx), i32::from(h.ordery)]
    }

    /// Sets the order of surface element `enr` (1-based)
    /// (`Ng_SetSurfaceElementOrder`).
    pub fn set_surface_element_order(&mut self, enr: usize, order: i32) {
        self.set_surface_element_orders(enr, order, order);
    }

    /// Sets the orders of surface element `enr` (1-based)
    /// (`Ng_SetSurfaceElementOrders`).
    pub fn set_surface_element_orders(&mut self, enr: usize, ox: i32, oy: i32) {
        self.mesh.set_order_surface(SurfaceElementIndex::from_usize(enr - 1), ox, oy);
    }

    /// The cluster representative of vertex `vi` (1-based)
    /// (`GetClusterRepVertex`).
    pub fn cluster_rep_vertex(&self, vi: usize) -> i32 {
        self.clusters.vertex_representant(vi)
    }

    /// The cluster representative of edge `edi` (1-based).
    pub fn cluster_rep_edge(&self, edi: usize) -> i32 {
        self.clusters.edge_representant(edi)
    }

    /// The cluster representative of face `fai` (1-based).
    pub fn cluster_rep_face(&self, fai: usize) -> i32 {
        self.clusters.face_representant(fai)
    }

    /// The cluster representative of element `eli` (1-based).
    pub fn cluster_rep_element(&self, eli: usize) -> i32 {
        self.clusters.element_representant(eli)
    }

    /// Makes the mesh second order (`Ng_SecondOrder`).
    pub fn second_order(&mut self) {
        make_second_order(self.geometry.as_ref(), &mut self.mesh);
        self.update_topology();
    }
}

/// The 1-based functions of `nginterface.cpp` over the mesh.
impl NgxMesh {
    /// Number of elements of the mesh's dimension (`Ng_GetNE`).
    pub fn ng_get_ne(&self) -> usize {
        if self.mesh.dimension() == 3 {
            self.mesh.volume_elements().len()
        } else {
            self.mesh.surface_elements().len()
        }
    }

    /// Number of boundary elements (`Ng_GetNSE`).
    pub fn ng_get_nse(&self) -> usize {
        if self.mesh.dimension() == 3 {
            self.mesh.surface_elements().len()
        } else {
            self.mesh.segments().len()
        }
    }

    /// The type and 1-based points of element `ei` (1-based), degenerated
    /// prisms as pyramids or tets (`Ng_GetElement`).
    pub fn ng_get_element(&self, ei: usize) -> (ElementType, Vec<i32>) {
        let m = &self.mesh;
        if m.dimension() == 3 {
            let el = &m.volume_elements()[ei - 1];
            let mut epi: Vec<i32> = el.pnums().iter().map(|p| p.nr1()).collect();
            if el.typ() == ElementType::Prism {
                let map1 = [3, 2, 5, 6, 1];
                let map2 = [1, 3, 6, 4, 2];
                let map3 = [2, 1, 4, 5, 3];
                let mut map: Option<[usize; 5]> = None;
                let (mut deg1, mut deg2, mut deg3) = (0, 0, 0);
                if el[0] == el[3] {
                    map = Some(map1);
                    deg1 = 1;
                }
                if el[1] == el[4] {
                    map = Some(map2);
                    deg2 = 1;
                }
                if el[2] == el[5] {
                    map = Some(map3);
                    deg3 = 1;
                }
                match deg1 + deg2 + deg3 {
                    1 => {
                        let map = map.expect("map");
                        let e: Vec<i32> = (0..5).map(|i| el[map[i] - 1].nr1()).collect();
                        return (ElementType::Pyramid, e);
                    }
                    2 => {
                        if deg1 == 0 {
                            epi[3] = el[3].nr1();
                        }
                        if deg2 == 0 {
                            epi[3] = el[4].nr1();
                        }
                        if deg3 == 0 {
                            epi[3] = el[5].nr1();
                        }
                        epi.truncate(4);
                        return (ElementType::Tet, epi);
                    }
                    _ => {}
                }
            }
            (el.typ(), epi)
        } else {
            let el = &m.surface_elements()[ei - 1];
            (el.typ(), el.pnums().iter().map(|p| p.nr1()).collect())
        }
    }

    /// The region of element `ei` (1-based): its domain in 3D, its
    /// boundary condition in 2D (`Ng_GetElementIndex`).
    pub fn ng_get_element_index(&self, ei: usize) -> i32 {
        let m = &self.mesh;
        if m.dimension() == 3 {
            m.volume_elements()[ei - 1].index().nr1()
        } else {
            m.face_descriptor(m.surface_elements()[ei - 1].index()).map_or(0, |fd| fd.bcproperty())
        }
    }

    /// The type and 1-based points of boundary element `ei` (1-based)
    /// (`Ng_GetSurfaceElement`).
    pub fn ng_get_surface_element(&self, ei: usize) -> (ElementType, Vec<i32>) {
        let m = &self.mesh;
        if m.dimension() == 3 {
            let el = &m.surface_elements()[ei - 1];
            (el.typ(), el.pnums().iter().map(|p| p.nr1()).collect())
        } else {
            let seg = &m.segments()[ei - 1];
            if seg[2].is_valid() {
                (ElementType::Segment3, vec![seg[0].nr1(), seg[1].nr1(), seg[2].nr1()])
            } else {
                (ElementType::Segment, vec![seg[0].nr1(), seg[1].nr1()])
            }
        }
    }

    /// The boundary condition of boundary element `ei` (1-based)
    /// (`Ng_GetSurfaceElementIndex`).
    pub fn ng_get_surface_element_index(&self, ei: usize) -> i32 {
        let m = &self.mesh;
        if m.dimension() == 3 {
            m.face_descriptor(m.surface_elements()[ei - 1].index()).map_or(0, |fd| fd.bcproperty())
        } else {
            m.segments()[ei - 1].index().nr1()
        }
    }

    /// The domains on both sides of boundary element `selnr` (1-based)
    /// (`Ng_GetSurfaceElementNeighbouringDomains`).
    pub fn ng_neighbouring_domains(&self, selnr: usize) -> (i32, i32) {
        let m = &self.mesh;
        if m.dimension() == 3 {
            let fd = m.face_descriptor(m.surface_elements()[selnr - 1].index()).expect("face descriptor");
            (fd.domain_in(), fd.domain_out())
        } else {
            let ed = m.edge_descriptor(m.segments()[selnr - 1].index()).expect("edge descriptor");
            (ed.domain_in(), ed.domain_out())
        }
    }

    /// The 1-based edges of element `elnr` (1-based) with orientations ±1
    /// (`Ng_GetElement_Edges`).
    pub fn ng_get_element_edges(&self, elnr: usize) -> Vec<(i64, i32)> {
        let m = &self.mesh;
        let three = m.dimension() == 3;
        let edges =
            if three { self.topology.element_edges(elnr - 1) } else { self.topology.surface_element_edges(elnr - 1) };
        let mut out = Vec::new();
        for (k, e) in edges.iter().enumerate() {
            let Some(e) = e else { break };
            let ori = three && MeshTopology::element_edge_orientation(m, elnr - 1, k);
            out.push((*e as i64 + 1, if ori { -1 } else { 1 }));
        }
        out
    }

    /// The 1-based faces of element `elnr` (1-based) with orientation
    /// classes (`Ng_GetElement_Faces`).
    pub fn ng_get_element_faces(&self, elnr: usize) -> Vec<(i64, i32)> {
        let m = &self.mesh;
        if m.dimension() != 3 {
            return vec![(elnr as i64, 0)];
        }
        let mut out = Vec::new();
        for (k, f) in self.topology.element_faces(elnr - 1).iter().enumerate() {
            let Some(f) = f else { break };
            out.push((*f as i64 + 1, MeshTopology::element_face_orientation(m, elnr - 1, k)));
        }
        out
    }

    /// The 0-based face of surface element `selnr` (1-based) and its
    /// orientation class, -1 in 2D (`Ng_GetSurfaceElement_Face`).
    pub fn ng_get_surface_element_face(&self, selnr: usize) -> (i64, i32) {
        if self.mesh.dimension() != 3 {
            return (-1, 0);
        }
        (
            nr0(self.topology.surface_element_face(selnr - 1)),
            MeshTopology::surface_element_face_orientation(&self.mesh, selnr - 1),
        )
    }

    /// The parents of point `ni` (1-based), 1-based, 0 if none
    /// (`Ng_GetParentNodes`).
    pub fn ng_get_parent_nodes(&self, ni: usize) -> [i32; 2] {
        if ni <= self.mesh.mlbetweennodes.len() {
            let p = self.mesh.mlbetweennodes[ni - 1];
            let nr = |q: PointIndex| if q.is_valid() { q.nr1() } else { 0 };
            [nr(p[0]), nr(p[1])]
        } else {
            [0, 0]
        }
    }

    /// The closure nodes of cell `nodenr` as (type, number) pairs: its
    /// points (`nodenr` 1-based), edges and faces (`nodenr` 0-based, like
    /// upstream) and itself, as selected by the bits of `nodeset`
    /// (`Ng_GetClosureNodes(3, ...)`).
    pub fn ng_get_closure_nodes(&self, nodenr: usize, nodeset: i32) -> Vec<(i32, i64)> {
        let mut nodes = Vec::new();
        if nodeset & 1 != 0 {
            for &p in self.mesh.volume_elements()[nodenr - 1].pnums() {
                nodes.push((0, i64::from(p.nr0())));
            }
        }
        if nodeset & 2 != 0 {
            for &e in self.topology.element_edges(nodenr - 1) {
                nodes.push((1, nr0(e)));
            }
        }
        if nodeset & 4 != 0 {
            for f in self.topology.element_faces(nodenr) {
                let Some(f) = f else { break };
                nodes.push((2, *f as i64));
            }
        }
        if nodeset & 8 != 0 {
            nodes.push((3, nodenr as i64));
        }
        nodes
    }

    /// The periodic edge pairs of identification `idnr`, 1-based edges
    /// (`Ng_GetPeriodicEdges`).
    pub fn ng_get_periodic_edges(&self, idnr: i32) -> Vec<[i64; 2]> {
        let m = &self.mesh;
        let map = m.identifications().map(idnr, m.points().len(), false);
        let mut out = Vec::new();
        for (si, seg) in m.segments().iter().enumerate() {
            let (o1, o2) = (map[pidx(seg[0])], map[pidx(seg[1])]);
            if !o1.is_valid() || !o2.is_valid() {
                continue;
            }
            if let Some(other) =
                m.segments().iter().position(|s| (s[0] == o1 && s[1] == o2) || (s[0] == o2 && s[1] == o1))
            {
                out.push([nr0(self.topology.segment_edge(si)) + 1, nr0(self.topology.segment_edge(other)) + 1]);
            }
        }
        out
    }

    /// The segment's geometry edge number (`Ng_GetSegmentIndex`).
    pub fn ng_get_segment_index(&self, ei: usize) -> i32 {
        let m = &self.mesh;
        m.edge_descriptor(m.segments()[ei - 1].index()).map_or(0, |e| e.edgenr())
    }

    /// Is volume element `ei` (0-based) curved? (`IsElementCurved`)
    pub fn is_element_curved(&self, ei: usize) -> bool {
        let el = &self.mesh.volume_elements()[ei];
        if el.typ() != ElementType::Tet {
            return true;
        }
        if let Some((hp, _)) = &self.hp {
            let h = self.mesh.hp_info_volume(ElementIndex::from_usize(ei)).hp_elnr;
            let cel = &hp.coarsemesh.volume_elements()[hp.hpelements[h as usize].coarse_elnr];
            return cel.typ() != ElementType::Tet || cel.is_curved();
        }
        let c = &self.mesh.curved;
        let mut ndof = 4;
        if c.order > 1 {
            for e in self.topology.element_edges(ei).iter().flatten() {
                ndof += c.edgecoeffsindex[e + 1] - c.edgecoeffsindex[*e];
            }
            for f in self.topology.element_faces(ei).iter().flatten() {
                ndof += c.facecoeffsindex[f + 1] - c.facecoeffsindex[*f];
            }
        }
        ndof > 4
    }

    /// Is surface element `sei` (0-based) curved? (`IsSurfaceElementCurved`)
    pub fn is_surface_element_curved(&self, sei: usize) -> bool {
        let el = &self.mesh.surface_elements()[sei];
        let c = &self.mesh.curved;
        if el.typ() != ElementType::Trig {
            return true;
        }
        if !c.ishighorder {
            return false;
        }
        if let Some((hp, _)) = &self.hp {
            let h = self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(sei)).hp_elnr;
            let cel = &hp.coarsemesh.surface_elements()[hp.hpelements[h as usize].coarse_elnr];
            return cel.typ() != ElementType::Trig || cel.is_curved();
        }
        let mut ndof = 3;
        if c.order > 1 {
            for e in self.topology.surface_element_edges(sei).iter().flatten() {
                ndof += c.edgecoeffsindex[e + 1] - c.edgecoeffsindex[*e];
            }
            if let Some(f) = self.topology.surface_element_face(sei) {
                ndof += c.facecoeffsindex[f + 1] - c.facecoeffsindex[f];
            }
        }
        ndof > 3
    }

    /// Is segment `si` (0-based) curved? (`IsSegmentCurved`)
    pub fn is_segment_curved(&self, si: usize) -> bool {
        let c = &self.mesh.curved;
        let mut ndof = 2;
        if c.order > 1 {
            if let Some(e) = self.topology.segment_edge(si) {
                ndof += c.edgeorder[e] - 1;
            }
        }
        ndof > 2
    }

    /// Is element `ei` (1-based) of the mesh's dimension curved?
    /// (`Ng_IsElementCurved`)
    pub fn ng_is_element_curved(&self, ei: usize) -> bool {
        match self.mesh.dimension() {
            3 => self.is_element_curved(ei - 1),
            2 => self.is_surface_element_curved(ei - 1),
            _ => self.is_segment_curved(ei - 1),
        }
    }

    /// Sets the (strong) refinement flags of element `ei` (1-based)
    /// (`Ng_SetRefinementFlag`).
    pub fn ng_set_refinement_flag(&mut self, ei: usize, flag: i32) {
        if self.mesh.dimension() == 3 {
            let el = self.mesh.volume_element_mut(ElementIndex::from_usize(ei - 1)).expect("element");
            el.set_refinement_flag(flag != 0);
            el.flags.strongrefflag = flag >= 10;
        } else {
            let el = self.mesh.surface_element_mut(SurfaceElementIndex::from_usize(ei - 1)).expect("element");
            el.set_refinement_flag(flag != 0);
            el.flags.strongrefflag = flag >= 10;
        }
    }

    /// The 1-based segment numbers of segment `si` (0-based) around vertex
    /// `vnr` in 2D (`Ng_GetVertex_SurfaceElements` for 2D meshes).
    pub fn ng_vertex_surface_elements(&self, vnr: usize) -> Vec<usize> {
        let v = PointIndex::from_usize(vnr - 1);
        match self.mesh.dimension() {
            3 => self.topology.vertex_surface_elements(v).iter().map(|e| e + 1).collect(),
            2 => self
                .mesh
                .segments()
                .iter()
                .enumerate()
                .filter(|(_, s)| s[0] == v || s[1] == v)
                .map(|(i, _)| i + 1)
                .collect(),
            1 => self.mesh.pointelements.iter().enumerate().filter(|(_, p)| p.pnum == v).map(|(i, _)| i + 1).collect(),
            _ => Vec::new(),
        }
    }
}
