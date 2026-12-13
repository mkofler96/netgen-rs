//! The tables of `MeshTopology` (`topology.cpp`): the edges and faces of
//! each element in local order, vertex to element tables, surface element
//! to volume element, face to surface element, edge to segment, the
//! orientation queries and the refinement hierarchy of edges and faces
//! (parent edges and faces).
//!
//! Edges and faces are numbered from 0 here (upstream's `EdgeIndex::Nr0`);
//! the functions with upstream's old 1-based conventions say so.

use netgen_gprim::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};

use crate::element::Element2d;
use crate::index::PointIndex;
use crate::mesh::Mesh;
use crate::ElementType;

/// Which tables to build (`SetBuildEdges`, `SetBuildFaces`,
/// `SetBuildVertex2Element`, `SetBuildParentEdges`, `SetBuildParentFaces`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TopologyOptions {
    /// Edges.
    pub edges: bool,
    /// Faces.
    pub faces: bool,
    /// Vertex to element tables.
    pub vertex2element: bool,
    /// The parent edges of refined edges.
    pub parent_edges: bool,
    /// The parent faces of refined faces (and the intermediate faces).
    pub parent_faces: bool,
}

impl Default for TopologyOptions {
    /// Edges, faces and vertex tables, no hierarchy, like upstream.
    fn default() -> Self {
        Self { edges: true, faces: true, vertex2element: true, parent_edges: false, parent_faces: false }
    }
}

/// The parent of an edge: a class number and up to three parent edges
/// (`GetParentEdges`): -1 for none, 0/1 the half of a split edge (with its
/// orientation), 0..7 a bisection edge, 8..15 an edge inside a red-refined
/// triangle.
pub type ParentEdges = (i32, [Option<usize>; 3]);

/// The parent of a face: a class number and up to four parent faces
/// (`GetParentFaces`).
pub type ParentFaces = (i32, [Option<usize>; 4]);

/// The topology tables of a mesh (`MeshTopology`).
#[derive(Clone, Debug, Default)]
pub struct MeshTopology {
    options: TopologyOptions,
    edge2vert: Vec<[PointIndex; 2]>,
    face2vert: Vec<[PointIndex; 4]>,
    edges: Vec<Vec<Option<usize>>>,
    faces: Vec<Vec<Option<usize>>>,
    surfedges: Vec<Vec<Option<usize>>>,
    segedges: Vec<Option<usize>>,
    surffaces: Vec<Option<usize>>,
    surf2volelement: Vec<[Option<usize>; 2]>,
    face2surfel: Vec<Option<usize>>,
    edge2segment: Vec<Option<usize>>,
    vert2element: Vec<Vec<usize>>,
    vert2surfelement: Vec<Vec<usize>>,
    vert2segment: Vec<Vec<usize>>,
    vert2pointelement: Vec<Vec<usize>>,
    parent_edges: Vec<ParentEdges>,
    parent_faces: Vec<ParentFaces>,
}

fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

fn sorted3(mut f: [PointIndex; 3]) -> [PointIndex; 3] {
    f.sort();
    f
}

/// A triangle face sorted, with its orientation class (`facedir`).
fn trig_dir(mut f: [PointIndex; 3]) -> ([PointIndex; 3], i32) {
    let mut dir = 0;
    if f[0] > f[1] {
        f.swap(0, 1);
        dir += 1;
    }
    if f[1] > f[2] {
        f.swap(1, 2);
        dir += 2;
    }
    if f[0] > f[1] {
        f.swap(0, 1);
        dir += 4;
    }
    (f, dir)
}

/// A quad face normalized (smallest vertex first, then the smaller
/// neighbour), with its orientation class.
fn quad_dir(mut f: [PointIndex; 4]) -> ([PointIndex; 4], i32) {
    let min2 = |a: PointIndex, b: PointIndex| if a < b { a } else { b };
    let mut dir = 0;
    if min2(f[0], f[1]) > min2(f[3], f[2]) {
        dir += 1;
        f.swap(0, 3);
        f.swap(1, 2);
    }
    if min2(f[0], f[3]) > min2(f[1], f[2]) {
        dir += 2;
        f.swap(0, 1);
        f.swap(2, 3);
    }
    if f[1] > f[3] {
        dir += 4;
        f.swap(1, 3);
    }
    (f, dir)
}

/// The normalized face of local face `lf` of an element with points `p`
/// and its orientation class.
fn element_face(p: &[PointIndex], lf: [i32; 4]) -> ([PointIndex; 4], i32) {
    let q = |k: i32| p[k as usize];
    if lf[3] < 0 {
        let (f, d) = trig_dir([q(lf[0]), q(lf[1]), q(lf[2])]);
        ([f[0], f[1], f[2], PointIndex::INVALID], d)
    } else {
        quad_dir([q(lf[0]), q(lf[1]), q(lf[2]), q(lf[3])])
    }
}

impl Mesh {
    /// Updates the topology numbering with `options` and builds the
    /// topology tables (`MeshTopology::Update`).
    pub fn build_topology(&mut self, options: TopologyOptions) -> MeshTopology {
        self.topology_options = options;
        self.topology_numbering = self.updated_numbering(options.edges, options.faces, options.parent_faces);
        MeshTopology::from_mesh(self, options)
    }
}

impl MeshTopology {
    /// The tables of `mesh` with its current numbering.
    pub fn from_mesh(mesh: &Mesh, options: TopologyOptions) -> Self {
        let np = mesh.points().len();
        let t = mesh.topology_numbering();
        let mut top = Self { options, edge2vert: t.edges.clone(), face2vert: t.faces.clone(), ..Self::default() };
        let pidx = |p: PointIndex| p.idx().expect("invalid point");

        // vertex tables
        let vert2element: Vec<Vec<usize>> = mesh
            .point_to_element_table(None, 0)
            .into_iter()
            .map(|r| r.into_iter().map(|e| e.idx().expect("el")).collect())
            .collect();
        let mut vert2surfelement = vec![Vec::new(); np];
        for (i, el) in mesh.surface_elements().iter().enumerate() {
            for &p in el.pnums() {
                vert2surfelement[pidx(p)].push(i);
            }
        }
        let mut vert2segment = vec![Vec::new(); np];
        for (i, s) in mesh.segments().iter().enumerate() {
            vert2segment[pidx(s[0])].push(i);
            vert2segment[pidx(s[1])].push(i);
        }
        let mut vert2pointelement = vec![Vec::new(); np];
        for (i, pel) in mesh.pointelements.iter().enumerate() {
            vert2pointelement[pidx(pel.pnum)].push(i);
        }
        for t in vert2segment.iter_mut().chain(vert2pointelement.iter_mut()) {
            t.sort_unstable();
        }

        let ne = mesh.volume_elements().len();
        let nse = mesh.surface_elements().len();
        let nseg = mesh.segments().len();
        let in_tables: Vec<bool> = {
            let mut v = vec![false; ne];
            for row in &vert2element {
                for &e in row {
                    v[e] = true;
                }
            }
            v
        };

        if options.edges {
            let edge_of: HashMap<[PointIndex; 2], usize> =
                top.edge2vert.iter().enumerate().map(|(i, e)| (*e, i)).collect();
            top.edges = mesh
                .volume_elements()
                .iter()
                .enumerate()
                .map(|(ei, el)| {
                    el.typ()
                        .edges()
                        .iter()
                        .map(|e| {
                            if !in_tables[ei] {
                                return None;
                            }
                            edge_of.get(&sorted2(el[e[0] as usize], el[e[1] as usize])).copied()
                        })
                        .collect()
                })
                .collect();
            top.surfedges = mesh
                .surface_elements()
                .iter()
                .map(|el| {
                    el.typ()
                        .edges()
                        .iter()
                        .map(|e| edge_of.get(&sorted2(el[e[0] as usize], el[e[1] as usize])).copied())
                        .collect()
                })
                .collect();
            top.segedges = vec![None; nseg];
            top.edge2segment = vec![None; top.edge2vert.len()];
            for (si, s) in mesh.segments().iter().enumerate() {
                let e = edge_of.get(&sorted2(s[0], s[1])).copied();
                top.segedges[si] = e;
                if let Some(e) = e {
                    top.edge2segment[e] = Some(si);
                }
            }
            if options.parent_edges {
                top.build_parent_edges(mesh, &edge_of);
            }
        }

        if options.faces {
            let face_of: HashMap<[PointIndex; 3], usize> =
                top.face2vert.iter().enumerate().map(|(i, f)| ([f[0], f[1], f[2]], i)).collect();
            let key = |f: &[PointIndex; 4]| [f[0], f[1], f[2]];
            top.faces = mesh
                .volume_elements()
                .iter()
                .enumerate()
                .map(|(ei, el)| {
                    el.typ()
                        .faces()
                        .iter()
                        .map(|&lf| {
                            if !in_tables[ei] {
                                return None;
                            }
                            face_of.get(&key(&element_face(el.pnums(), lf).0)).copied()
                        })
                        .collect()
                })
                .collect();
            top.surffaces = mesh
                .surface_elements()
                .iter()
                .map(|el| {
                    let lf = el.typ().faces()[0];
                    face_of.get(&key(&element_face(el.pnums(), lf).0)).copied()
                })
                .collect();
            top.face2surfel = vec![None; top.face2vert.len()];
            for (sei, f) in top.surffaces.iter().enumerate() {
                if let Some(f) = f {
                    top.face2surfel[*f] = Some(sei);
                }
            }
            top.surf2volelement = vec![[None, None]; nse];
            let mut nvolel = vec![0; nse];
            for (i, row) in top.faces.iter().enumerate() {
                for &f in row.iter().flatten() {
                    if let Some(sel) = top.face2surfel[f] {
                        if nvolel[sel] < 2 {
                            top.surf2volelement[sel][nvolel[sel]] = Some(i);
                        }
                        nvolel[sel] += 1;
                    }
                }
            }
            for s2v in &mut top.surf2volelement {
                if let (Some(a), Some(b)) = (s2v[0], s2v[1]) {
                    if b > a {
                        s2v.swap(0, 1);
                    }
                }
            }
            if options.parent_faces {
                top.build_parent_faces(mesh);
            }
        }

        if options.vertex2element {
            top.vert2element = vert2element;
            top.vert2surfelement = vert2surfelement;
            top.vert2segment = vert2segment;
            top.vert2pointelement = vert2pointelement;
        }
        top
    }

    /// The edge `[a, b]` exactly in this order, as upstream finds it in
    /// its vertex-to-edge table.
    fn find_edge(edge_of: &HashMap<[PointIndex; 2], usize>, a: PointIndex, b: PointIndex) -> Option<usize> {
        if !a.is_valid() {
            return None;
        }
        edge_of.get(&[a, b]).copied()
    }

    fn build_parent_edges(&mut self, mesh: &Mesh, edge_of: &HashMap<[PointIndex; 2], usize>) {
        let ml = &mesh.mlbetweennodes;
        self.parent_edges = vec![(-1, [None; 3]); self.edge2vert.len()];
        for i in 0..self.edge2vert.len() {
            let verts = self.edge2vert[i];
            let (Some(i0), Some(i1)) = (verts[0].idx(), verts[1].idx()) else { continue };
            if i0 >= ml.len() || i1 >= ml.len() {
                continue;
            }
            let (pa0, pa1) = (ml[i0], ml[i1]);
            if !pa0[0].is_valid() && !pa1[0].is_valid() {
                continue;
            }
            let mut issplitedge = 0;
            if pa0[0] == verts[1] || pa0[1] == verts[1] {
                issplitedge = 1;
            }
            if pa1[0] == verts[0] || pa1[1] == verts[0] {
                issplitedge = 2;
            }
            if issplitedge != 0 {
                let mut paedge = if issplitedge == 1 { pa0 } else { pa1 };
                if paedge[0] > paedge[1] {
                    paedge.swap(0, 1);
                }
                if let Some(ednr) = Self::find_edge(edge_of, paedge[0], paedge[1]) {
                    let orient = i32::from(paedge[0] == verts[0] || paedge[1] == verts[1]);
                    self.parent_edges[i] = (orient, [Some(ednr), None, None]);
                }
                continue;
            }
            let mut bisect_edge = false;
            for j in 1..=2 {
                let (mut e1, mut e2, mut e3, orient_inner) = if j == 1 {
                    ([pa0[0], verts[1]], [pa0[1], verts[1]], [pa0[0], pa0[1]], 0)
                } else {
                    ([pa1[0], verts[0]], [pa1[1], verts[0]], [pa1[0], pa1[1]], 1)
                };
                for e in [&mut e1, &mut e2, &mut e3] {
                    if e[0] > e[1] {
                        e.swap(0, 1);
                    }
                }
                if !e1[0].is_valid() || !e2[0].is_valid() {
                    continue;
                }
                let n1 = Self::find_edge(edge_of, e1[0], e1[1]);
                let n2 = Self::find_edge(edge_of, e2[0], e2[1]);
                let n3 = Self::find_edge(edge_of, e3[0], e3[1]);
                let orient1 = i32::from(n1.is_some() && (e1[0] == verts[0] || e1[1] == verts[1]));
                let orient2 = i32::from(n2.is_some() && (e2[0] == verts[0] || e2[1] == verts[1]));
                if n1.is_some() && n2.is_some() {
                    bisect_edge = true;
                    self.parent_edges[i] = (orient1 + 2 * orient2 + 4 * orient_inner, [n1, n2, n3]);
                }
            }
            if !bisect_edge {
                // a red edge
                let (mut orient1, mut orient2, mut orient3) = (0, 0, 0);
                let paedge1 = [pa0[0], pa0[1]];
                let paedge2 = [pa1[0], pa1[1]];
                let mut paedge3 = None;
                let ordered = |a: PointIndex, b: PointIndex, o3: &mut i32| {
                    if a < b {
                        *o3 = 1;
                        Some([a, b])
                    } else {
                        Some([b, a])
                    }
                };
                if pa0[0] == pa1[0] {
                    orient2 = 1;
                    paedge3 = ordered(pa0[1], pa1[1], &mut orient3);
                } else if pa0[0] == pa1[1] {
                    paedge3 = ordered(pa0[1], pa1[0], &mut orient3);
                } else if pa0[1] == pa1[0] {
                    orient1 = 1;
                    orient2 = 1;
                    paedge3 = ordered(pa0[0], pa1[1], &mut orient3);
                } else if pa0[1] == pa1[1] {
                    orient1 = 1;
                    paedge3 = ordered(pa0[0], pa1[0], &mut orient3);
                }
                let n1 = Self::find_edge(edge_of, paedge1[0], paedge1[1]);
                let n2 = Self::find_edge(edge_of, paedge2[0], paedge2[1]);
                let n3 = paedge3.and_then(|e| Self::find_edge(edge_of, e[0], e[1]));
                self.parent_edges[i] = (8 + orient1 + 2 * orient2 + 4 * orient3, [n1, n2, n3]);
            }
        }
    }

    fn build_parent_faces(&mut self, mesh: &Mesh) {
        let ml = &mesh.mlbetweennodes;
        let parents = |v: PointIndex| -> Option<[PointIndex; 2]> { v.idx().and_then(|i| ml.get(i)).copied() };
        let v2e: HashSet<[PointIndex; 2]> = self.edge2vert.iter().map(|e| sorted2(e[0], e[1])).collect();
        // upstream's hash table: a lookup of a missing key creates it
        let mut v2f: HashMap<[PointIndex; 3], Option<usize>> = HashMap::default();
        for (i, f) in self.face2vert.iter().enumerate() {
            v2f.insert(sorted3([f[0], f[1], f[2]]), Some(i));
        }
        self.parent_faces = vec![(-1, [None; 4]); self.face2vert.len()];
        for i in 0..self.face2vert.len() {
            let f3 = [self.face2vert[i][0], self.face2vert[i][1], self.face2vert[i][2]];
            let all_vert_coarse = f3.iter().all(|&vb| parents(vb).is_none_or(|p| !p[0].is_valid()));
            if all_vert_coarse {
                continue;
            }
            let mut issplit = false;
            for &vb in &f3 {
                let Some(pa) = parents(vb) else { continue };
                for j in 0..2 {
                    if !f3.contains(&pa[j]) {
                        continue;
                    }
                    let mut v0 = pa[j];
                    let mut v1 = pa[1 - j];
                    let mut v2 = PointIndex::from_nr1(f3[0].nr1() - v0.nr1() + f3[1].nr1() - vb.nr1() + f3[2].nr1());
                    if !v2e.contains(&sorted2(v1, v2)) {
                        continue;
                    }
                    let parentverts = sorted3([v0, v1, v2]);
                    let mut vbm = vb;
                    let mut classnr = 0;
                    if v2 > vbm {
                        std::mem::swap(&mut v2, &mut vbm);
                        classnr += 1;
                    }
                    if v0 > v1 {
                        std::mem::swap(&mut v0, &mut v1);
                        classnr += 2;
                    }
                    if v1 > v2 {
                        std::mem::swap(&mut v1, &mut v2);
                        classnr += 4;
                    }
                    if v0 > v1 {
                        classnr += 8;
                    }
                    if let Some(&pafacenr) = v2f.get(&parentverts) {
                        self.parent_faces[i] = (classnr, [pafacenr, None, None, None]);
                    }
                    issplit = true;
                    break;
                }
            }
            if !issplit {
                for k in 0..3 {
                    let vb = f3[k];
                    let Some(pa) = parents(vb) else { continue };
                    let (v0, v1) = (pa[0], pa[1]);
                    let (v2, v3) = (f3[(k + 1) % 3], f3[(k + 2) % 3]);
                    if v2e.contains(&sorted2(v0, v2))
                        && v2e.contains(&sorted2(v0, v3))
                        && v2e.contains(&sorted2(v1, v2))
                        && v2e.contains(&sorted2(v1, v3))
                    {
                        let mut verts = [v0, v1, v2, v3, vb];
                        let mut classnr = 0;
                        for j in 0..4 {
                            let mut maxk = 0;
                            for kk in 0..5 - j {
                                if verts[kk] > verts[maxk] {
                                    maxk = kk;
                                }
                            }
                            for kk in maxk..4 - j {
                                verts[kk] = verts[kk + 1];
                            }
                            classnr = maxk as i32 + (5 - j as i32) * classnr;
                        }
                        let pv = [
                            sorted3([v1, v2, v3]),
                            sorted3([v0, v2, v3]),
                            sorted3([v0, v1, v3]),
                            sorted3([v0, v1, v2]),
                        ];
                        if pv.iter().any(|p| !v2f.contains_key(p)) {
                            continue;
                        }
                        self.parent_faces[i] = (classnr, pv.map(|p| v2f[&p]));
                        break;
                    }
                }
            }
            if self.parent_faces[i].1[0].is_none() {
                let none = [PointIndex::INVALID; 2];
                let v0 = f3[0];
                let pa0 = parents(v0).unwrap_or(none);
                let pa1 = parents(f3[1]).unwrap_or(none);
                let pa2 = parents(f3[2]).unwrap_or(none);
                let mut lookup = |k: [PointIndex; 3]| *v2f.entry(k).or_insert(None);
                if v0 == pa1[0] || v0 == pa1[1] {
                    if pa1[0] == v0 {
                        // bottom left corner
                        self.parent_faces[i] = (16, [lookup([v0, pa1[1], pa2[1]]), None, None, None]);
                    } else if pa2[0] == v0 {
                        // bottom right corner
                        self.parent_faces[i] = (17, [lookup([pa1[0], v0, pa2[1]]), None, None, None]);
                    } else if pa1[1] == v0 {
                        // top left corner
                        self.parent_faces[i] = (18, [lookup([pa1[0], pa2[0], v0]), None, None, None]);
                    }
                } else if pa0[0] == pa1[0] && pa0[1] == pa2[0] && pa1[1] == pa2[1] {
                    // boundary face, all vertices on the fine level
                    self.parent_faces[i] = (19, [lookup([pa0[0], pa0[1], pa1[1]]), None, None, None]);
                } else {
                    // an interior face
                    self.parent_faces[i] = (20, [None; 4]);
                }
            }
        }
    }

    /// The options the tables were built with.
    pub fn options(&self) -> TopologyOptions {
        self.options
    }

    /// Number of edges (`GetNEdges`).
    pub fn n_edges(&self) -> usize {
        self.edge2vert.len()
    }

    /// Number of faces (`GetNFaces`).
    pub fn n_faces(&self) -> usize {
        self.face2vert.len()
    }

    /// The vertices of edge `e`, the smaller first (`GetEdgeVertices`).
    pub fn edge_vertices(&self, e: usize) -> [PointIndex; 2] {
        self.edge2vert[e]
    }

    /// The vertices of face `f`, three or four (`GetFaceVertices`).
    pub fn face_vertices(&self, f: usize) -> &[PointIndex] {
        let fv = &self.face2vert[f];
        &fv[..if fv[3].is_valid() { 4 } else { 3 }]
    }

    /// The type of face `f` (`GetFaceType0`).
    pub fn face_type(&self, f: usize) -> ElementType {
        if self.face2vert[f][3].is_valid() {
            ElementType::Quad
        } else {
            ElementType::Trig
        }
    }

    /// The edges of volume element `ei` in local order (`GetEdges`); none
    /// for deleted elements.
    pub fn element_edges(&self, ei: usize) -> &[Option<usize>] {
        &self.edges[ei]
    }

    /// The faces of volume element `ei` in local order (`GetFaces`).
    pub fn element_faces(&self, ei: usize) -> &[Option<usize>] {
        &self.faces[ei]
    }

    /// The edges of surface element `sei` (`GetEdges(SurfaceElementIndex)`).
    pub fn surface_element_edges(&self, sei: usize) -> &[Option<usize>] {
        &self.surfedges[sei]
    }

    /// The face of surface element `sei` (`GetFace`).
    pub fn surface_element_face(&self, sei: usize) -> Option<usize> {
        self.surffaces[sei]
    }

    /// The edge of segment `si` (`GetEdge(SegmentIndex)`).
    pub fn segment_edge(&self, si: usize) -> Option<usize> {
        self.segedges[si]
    }

    /// The volume elements of surface element `sei`, the larger number
    /// first (`GetSurface2VolumeElement`).
    pub fn surface_to_volume_elements(&self, sei: usize) -> [Option<usize>; 2] {
        self.surf2volelement[sei]
    }

    /// The last surface element with face `f` (`GetFace2SurfaceElement`).
    pub fn face_to_surface_element(&self, f: usize) -> Option<usize> {
        self.face2surfel[f]
    }

    /// The segment with the largest number on edge `e`
    /// (`GetSegmentOfEdge`).
    pub fn segment_of_edge(&self, e: usize) -> Option<usize> {
        self.edge2segment[e]
    }

    /// The (non-deleted) volume elements with point `v`
    /// (`GetVertexElements`).
    pub fn vertex_elements(&self, v: PointIndex) -> &[usize] {
        &self.vert2element[v.idx().expect("point")]
    }

    /// The surface elements with point `v` (`GetVertexSurfaceElements`).
    pub fn vertex_surface_elements(&self, v: PointIndex) -> &[usize] {
        &self.vert2surfelement[v.idx().expect("point")]
    }

    /// The segments with end point `v` (`GetVertexSegments`).
    pub fn vertex_segments(&self, v: PointIndex) -> &[usize] {
        &self.vert2segment[v.idx().expect("point")]
    }

    /// The point elements at `v` (`GetVertexPointElements`).
    pub fn vertex_point_elements(&self, v: PointIndex) -> &[usize] {
        &self.vert2pointelement[v.idx().expect("point")]
    }

    /// Is local edge `k` of volume element `ei` oriented against the
    /// topology edge? (`GetElementEdgeOrientation`)
    pub fn element_edge_orientation(mesh: &Mesh, ei: usize, k: usize) -> bool {
        let el = &mesh.volume_elements()[ei];
        let e = el.typ().edges()[k];
        el[e[0] as usize] > el[e[1] as usize]
    }

    /// The orientation class of local face `j` of volume element `ei`
    /// (`GetElementFaceOrientation`).
    pub fn element_face_orientation(mesh: &Mesh, ei: usize, j: usize) -> i32 {
        let el = &mesh.volume_elements()[ei];
        element_face(el.pnums(), el.typ().faces()[j]).1
    }

    /// Is local edge `k` of surface element `sei` oriented against the
    /// topology edge? (`GetSurfaceElementEdgeOrientation`, 0-based `sei`)
    pub fn surface_element_edge_orientation(mesh: &Mesh, sei: usize, k: usize) -> bool {
        let el = &mesh.surface_elements()[sei];
        let e = el.typ().edges()[k];
        el[e[0] as usize] > el[e[1] as usize]
    }

    /// The orientation class of surface element `sei`'s face
    /// (`GetSurfaceElementFaceOrientation2`, 0-based `sei`).
    pub fn surface_element_face_orientation(mesh: &Mesh, sei: usize) -> i32 {
        let el: &Element2d = &mesh.surface_elements()[sei];
        element_face(el.pnums(), el.typ().faces()[0]).1
    }

    /// Is segment `si` oriented against its edge?
    /// (`GetSegmentEdgeOrientation`)
    pub fn segment_edge_orientation(mesh: &Mesh, si: usize) -> bool {
        let s = &mesh.segments()[si];
        s[0] > s[1]
    }

    /// The 1-based faces of volume element `ei`, negated for triangles of
    /// odd orientation class (`GetElementFaces(elnr, faces, true)`).
    pub fn element_faces_oriented(&self, ei: usize) -> Vec<i64> {
        self.faces[ei]
            .iter()
            .map(|f| {
                let nr = f.map_or(0, |f| f as i64 + 1);
                let Some(f) = f else { return nr };
                let v = self.face2vert[*f];
                let mut classnr = 0;
                if v[0] > v[1] {
                    classnr += 1;
                }
                if v[1] > v[2] {
                    classnr += 1;
                }
                if v[2] > v[0] {
                    classnr += 1;
                }
                if classnr == 1 {
                    -nr
                } else {
                    nr
                }
            })
            .collect()
    }

    /// The edges of face `f` in the order of its reference face's edges,
    /// from the first volume element with the face, else from its surface
    /// element (`GetFaceEdges`). With `oriented`, upstream's 1-based
    /// numbers: `nr0 + 1` along the reference edge, `1 - nr0` against it.
    pub fn face_edges(&self, mesh: &Mesh, f: usize, oriented: bool) -> Vec<i64> {
        let pi = self.face_vertices(f).to_vec();
        let face_type = self.face_type(f);
        let nfa_ref_edges = face_type.edges().len();
        for &ei in &self.vert2element[pi[0].idx().expect("point")] {
            let el = &mesh.volume_elements()[ei];
            let ref_faces = el.typ().faces();
            let mut fa = None;
            for (m, rf) in ref_faces.iter().enumerate() {
                let mut cntv = 0;
                let mut j = 0;
                while j < nfa_ref_edges && rf[j] >= 0 {
                    for &p in &pi {
                        if el[rf[j] as usize] == p {
                            cntv += 1;
                        }
                    }
                    j += 1;
                }
                if cntv == pi.len() {
                    fa = Some(m);
                    break;
                }
            }
            let Some(fa) = fa else { continue };
            let fa_ref_edges = face_type.edges();
            let mut fedges = vec![0i64; nfa_ref_edges];
            for e in self.edges[ei].iter().flatten() {
                let [vi1, vi2] = self.edge2vert[*e];
                if pi.contains(&vi1) && pi.contains(&vi2) {
                    for k in 0..nfa_ref_edges {
                        let w1 = el[ref_faces[fa][fa_ref_edges[k][0] as usize] as usize];
                        let w2 = el[ref_faces[fa][fa_ref_edges[k][1] as usize] as usize];
                        if oriented {
                            if w1 == vi1 && w2 == vi2 {
                                fedges[k] = *e as i64 + 1;
                            }
                            if w1 == vi2 && w2 == vi1 {
                                fedges[k] = 1 - *e as i64;
                            }
                        } else if (w1 == vi1 && w2 == vi2) || (w1 == vi2 && w2 == vi1) {
                            fedges[k] = *e as i64 + 1;
                        }
                    }
                }
            }
            return fedges;
        }
        if let Some(sei) = self.face2surfel[f] {
            return self.surfedges[sei].iter().map(|e| e.map_or(0, |e| e as i64 + 1)).collect();
        }
        Vec::new()
    }

    /// The edge from `v1` to `v2` among the edges of the elements at `v1`
    /// (`GetVerticesEdge`).
    pub fn vertices_edge(&self, v1: PointIndex, v2: PointIndex) -> Option<usize> {
        let iv = v1.idx()?;
        let matches = |e: &usize| {
            let [a, b] = self.edge2vert[*e];
            (a == v1 && b == v2) || (a == v2 && b == v1)
        };
        if !self.vert2element.is_empty() {
            for &ei in &self.vert2element[iv] {
                if let Some(e) = self.edges[ei].iter().flatten().find(|e| matches(e)) {
                    return Some(*e);
                }
            }
        }
        if !self.vert2surfelement.is_empty() {
            for &sei in &self.vert2surfelement[iv] {
                if let Some(e) = self.surfedges[sei].iter().flatten().find(|e| matches(e)) {
                    return Some(*e);
                }
            }
        }
        None
    }

    /// The volume elements with both end points of segment `si`'s edge
    /// (`GetSegmentVolumeElements`).
    pub fn segment_volume_elements(&self, si: usize) -> Vec<usize> {
        let [v1, v2] = self.edge2vert[self.segedges[si].expect("segment edge")];
        let els2 = self.vertex_elements(v2);
        self.vertex_elements(v1).iter().copied().filter(|e| els2.contains(e)).collect()
    }

    /// The surface elements with both end points of segment `si`'s edge
    /// (`GetSegmentSurfaceElements`).
    pub fn segment_surface_elements(&self, si: usize) -> Vec<usize> {
        let [v1, v2] = self.edge2vert[self.segedges[si].expect("segment edge")];
        let els2 = self.vertex_surface_elements(v2);
        self.vertex_surface_elements(v1).iter().copied().filter(|e| els2.contains(e)).collect()
    }

    /// The parents of edge `e` (`GetParentEdges`).
    pub fn parent_edges(&self, e: usize) -> ParentEdges {
        self.parent_edges[e]
    }

    /// The parents of face `f` (`GetParentFaces`).
    pub fn parent_faces(&self, f: usize) -> ParentFaces {
        self.parent_faces[f]
    }

    /// Do the tables fit the mesh's element counts? (`MatchesElements`)
    pub fn matches_elements(&self, mesh: &Mesh) -> bool {
        let (ne, nse, nseg) = (mesh.volume_elements().len(), mesh.surface_elements().len(), mesh.segments().len());
        if self.options.edges && (self.edges.len() != ne || self.surfedges.len() != nse || self.segedges.len() != nseg)
        {
            return false;
        }
        if self.options.faces && (self.faces.len() != ne || self.surffaces.len() != nse) {
            return false;
        }
        true
    }
}
