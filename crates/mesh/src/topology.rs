//! The edge and face numbering of `MeshTopology` (`topology.cpp`): what
//! `Update` assigns and `Mesh::Save` writes when it is not canonical.
//!
//! Upstream's numbering is incremental. `Update` keeps every existing edge
//! and face (used or not) with its number and appends the new ones, per
//! smallest vertex in vertex order and sorted within a vertex. `Mesh::Load`
//! numbers the loaded mesh, `Compress` clears the numbering, and `Save`
//! updates it first. A numbering is canonical if it is sorted and every
//! entry is used; only then does `Save` leave it out.
//!
//! Only the numbering is ported: the element-to-edge/face tables and the
//! parent tables of refinement come with the users that need them.

use netgen_gprim::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};

use crate::index::PointIndex;
use crate::mesh::{Mesh, TopologyNumbering};

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

/// The face key of a triangle: its sorted vertices, no fourth.
fn trig_face(a: PointIndex, b: PointIndex, c: PointIndex) -> [PointIndex; 4] {
    let mut f = [a, b, c, PointIndex::INVALID];
    if f[0] > f[1] {
        f.swap(0, 1);
    }
    if f[1] > f[2] {
        f.swap(1, 2);
    }
    if f[0] > f[1] {
        f.swap(0, 1);
    }
    f
}

/// The normalized quad: smallest vertex first, then the smaller neighbour.
fn quad_face(mut f: [PointIndex; 4]) -> [PointIndex; 4] {
    let min2 = |a: PointIndex, b: PointIndex| if a < b { a } else { b };
    if min2(f[0], f[1]) > min2(f[3], f[2]) {
        f.swap(0, 3);
        f.swap(1, 2);
    }
    if min2(f[0], f[3]) > min2(f[1], f[2]) {
        f.swap(0, 1);
        f.swap(2, 3);
    }
    if f[1] > f[3] {
        f.swap(1, 3);
    }
    f
}

fn face_of(pnums: &[PointIndex], lf: [i32; 4]) -> [PointIndex; 4] {
    let p = |k: i32| pnums[k as usize];
    if lf[3] < 0 {
        trig_face(p(lf[0]), p(lf[1]), p(lf[2]))
    } else {
        quad_face([p(lf[0]), p(lf[1]), p(lf[2]), p(lf[3])])
    }
}

/// Per point, the numbers of the elements containing it.
type PointTable = Vec<Vec<usize>>;

fn face_key(f: &[PointIndex; 4]) -> [PointIndex; 3] {
    [f[0], f[1], f[2]]
}

impl Mesh {
    /// Number of vertices (`GetNV`): one more than the largest vertex of
    /// any element or segment.
    pub fn nv(&self) -> usize {
        self.n_vertices()
    }

    /// Number of vertices (`ComputeNVertices` / `GetNV`): one more than the
    /// largest vertex of any volume element, surface element or segment.
    fn n_vertices(&self) -> usize {
        let mut nv: i32 = -1;
        for el in &self.volelements {
            for &v in el.vertices() {
                nv = nv.max(v.nr0());
            }
        }
        for el in &self.surfelements {
            for &v in el.vertices() {
                nv = nv.max(v.nr0());
            }
        }
        for seg in &self.segments {
            for &v in seg.vertices() {
                nv = nv.max(v.nr0());
            }
        }
        (nv + 1) as usize
    }

    /// Point to (live) volume elements, surface elements and segments.
    fn vertex_tables(&self) -> (PointTable, PointTable, PointTable) {
        let np = self.points.len();
        let mut vol = vec![Vec::new(); np];
        let mut surf = vec![Vec::new(); np];
        let mut seg = vec![Vec::new(); np];
        for (i, el) in self.volelements.iter().enumerate() {
            if !el.is_deleted() {
                for &pi in el.pnums() {
                    vol[pidx(pi)].push(i);
                }
            }
        }
        for (i, el) in self.surfelements.iter().enumerate() {
            for &pi in el.pnums() {
                surf[pidx(pi)].push(i);
            }
        }
        for (i, s) in self.segments.iter().enumerate() {
            seg[pidx(s[0])].push(i);
            seg[pidx(s[1])].push(i);
        }
        (vol, surf, seg)
    }

    /// The edges `(v, w)`, `v < w`, of the elements at `v` (`LoopOverEdges`).
    fn edges_at(&self, v: PointIndex, vol: &[usize], surf: &[usize], seg: &[usize], out: &mut Vec<PointIndex>) {
        let mut add = |a: PointIndex, b: PointIndex| {
            let (a, b) = if a > b { (b, a) } else { (a, b) };
            if a == v {
                out.push(b);
            }
        };
        for &i in vol {
            let el = &self.volelements[i];
            for e in el.typ().edges() {
                add(el[e[0] as usize], el[e[1] as usize]);
            }
        }
        for &i in surf {
            let el = &self.surfelements[i];
            for e in el.typ().edges() {
                add(el[e[0] as usize], el[e[1] as usize]);
            }
        }
        for &i in seg {
            let s = &self.segments[i];
            add(s[0], s[1]);
        }
    }

    /// The normalized faces of the elements at `v` with `v` first
    /// (`LoopOverFaces`).
    fn faces_at(&self, v: PointIndex, vol: &[usize], surf: &[usize], out: &mut Vec<[PointIndex; 4]>) {
        for &i in vol {
            let el = &self.volelements[i];
            for &lf in el.typ().faces() {
                let f = face_of(el.pnums(), lf);
                if f[0] == v {
                    out.push(f);
                }
            }
        }
        for &i in surf {
            let el = &self.surfelements[i];
            let typ = el.typ();
            if let Some(&lf) = typ.faces().first() {
                let f = face_of(el.pnums(), lf);
                if f[0] == v {
                    out.push(f);
                }
            }
        }
    }

    /// The numbering after `MeshTopology::Update`: the current one with the
    /// edges and faces of new elements appended.
    pub fn updated_topology(&self) -> TopologyNumbering {
        self.updated_numbering(true, true, false)
    }

    /// The numbering after `MeshTopology::Update` with the edge and face
    /// tables switched on or off (`SetBuildEdges`, `SetBuildFaces`); with
    /// `parent_faces` (`SetBuildParentFaces`) the faces of the coarser
    /// levels that refined faces are split from ("intermediate faces")
    /// are numbered too.
    pub fn updated_numbering(&self, build_edges: bool, build_faces: bool, parent_faces: bool) -> TopologyNumbering {
        let nv = self.n_vertices();
        let (vol, surf, seg) = self.vertex_tables();
        let mut t = self.topology_numbering.clone();
        if !build_edges {
            if build_faces {
                self.update_faces(&mut t, nv, &vol, &surf, parent_faces);
            }
            return t;
        }

        let mut old_edges: Vec<HashMap<PointIndex, usize>> = vec![HashMap::default(); nv];
        for (i, e) in t.edges.iter().enumerate() {
            if let Some(m) = e[0].idx().and_then(|v| old_edges.get_mut(v)) {
                m.insert(e[1], i);
            }
        }
        // the parent pairs of refined points stay edges ("coarse grid and
        // intermediate level edges")
        let mut coarse: Vec<Vec<PointIndex>> = vec![Vec::new(); nv];
        for p in &self.mlbetweennodes {
            let parents = if p[1] < p[0] { [p[1], p[0]] } else { *p };
            if let Some(c) = parents[0].idx().and_then(|v| coarse.get_mut(v)) {
                c.push(parents[1]);
            }
        }
        let mut found = Vec::new();
        for v in 0..nv {
            let pv = PointIndex::from_usize(v);
            found.clear();
            self.edges_at(pv, &vol[v], &surf[v], &seg[v], &mut found);
            found.extend_from_slice(&coarse[v]);
            found.sort();
            found.dedup();
            for &w in &found {
                if !old_edges[v].contains_key(&w) {
                    t.edges.push([pv, w]);
                }
            }
        }

        if build_faces {
            self.update_faces(&mut t, nv, &vol, &surf, parent_faces);
        }
        t
    }

    /// The faces of `MeshTopology::Update`: per smallest vertex the new
    /// intermediate faces (with `parent_faces`) and element faces, sorted.
    fn update_faces(
        &self,
        t: &mut TopologyNumbering,
        nv: usize,
        vol: &PointTable,
        surf: &PointTable,
        parent_faces: bool,
    ) {
        let mut intermediate: Vec<Vec<[PointIndex; 4]>> = vec![Vec::new(); nv];
        if parent_faces {
            let edgeset: HashSet<[PointIndex; 2]> =
                t.edges.iter().map(|e| if e[0] < e[1] { *e } else { [e[1], e[0]] }).collect();
            let mut add = |f3: [PointIndex; 3]| {
                for &v in &f3 {
                    let Some(pa) = v.idx().and_then(|i| self.mlbetweennodes.get(i)) else { continue };
                    for k in 0..2 {
                        if f3.contains(&pa[k]) {
                            let (v0, v1) = (pa[k], pa[1 - k]);
                            let v2 = PointIndex::from_nr1(f3[0].nr1() - v.nr1() + f3[1].nr1() - v0.nr1() + f3[2].nr1());
                            let pe = if v1 < v2 { [v1, v2] } else { [v2, v1] };
                            if edgeset.contains(&pe) {
                                let mut cf = [v0, v1, v2];
                                cf.sort();
                                if let Some(row) = cf[0].idx().and_then(|i| intermediate.get_mut(i)) {
                                    row.push([cf[0], cf[1], cf[2], PointIndex::INVALID]);
                                }
                            }
                        }
                    }
                }
            };
            let mut face = crate::element::Element2d::default();
            for el in &self.volelements {
                for i in 0..4 {
                    el.get_face(i + 1, &mut face);
                    add([face[0], face[1], face[2]]);
                }
            }
            for sel in &self.surfelements {
                add([sel[0], sel[1], sel[2]]);
            }
        }
        let mut old_faces: Vec<HashSet<[PointIndex; 3]>> = vec![HashSet::default(); nv];
        for f in &t.faces {
            if let Some(s) = f[0].idx().and_then(|v| old_faces.get_mut(v)) {
                s.insert(face_key(f));
            }
        }
        let mut found = Vec::new();
        let mut new = Vec::new();
        for v in 0..nv {
            let pv = PointIndex::from_usize(v);
            found.clear();
            new.clear();
            found.extend_from_slice(&intermediate[v]);
            self.faces_at(pv, &vol[v], &surf[v], &mut found);
            let mut seen = HashSet::default();
            for f in &found {
                let k = face_key(f);
                if !old_faces[v].contains(&k) && seen.insert(k) {
                    new.push(*f);
                }
            }
            new.sort();
            t.faces.extend_from_slice(&new);
        }
    }

    /// Discards the edge numbering (`MeshTopology::ClearEdges`), so that the
    /// next update numbers the edges afresh.
    pub fn clear_topology_edges(&mut self) {
        self.topology_numbering.edges.clear();
    }

    /// Updates the topology numbering (`MeshTopology::Update`) with the
    /// mesh's topology options (see [`Mesh::set_topology_options`]).
    pub fn update_topology(&mut self) {
        let o = self.topology_options;
        self.topology_numbering = self.updated_numbering(o.edges, o.faces, o.parent_faces);
    }

    /// The tables topology updates build (`MeshTopology`'s flags).
    pub fn topology_options(&self) -> crate::meshtopology::TopologyOptions {
        self.topology_options
    }

    /// Sets the tables topology updates build (`SetBuildEdges`,
    /// `SetBuildParentFaces`, ...); the parent faces change the numbering.
    pub fn set_topology_options(&mut self, options: crate::meshtopology::TopologyOptions) {
        self.topology_options = options;
    }

    /// Is `t` (an updated numbering of this mesh) canonical: sorted, and
    /// every edge and face used by an element (`HasCanonicalNumbering`)?
    pub fn is_canonical_numbering(&self, t: &TopologyNumbering) -> bool {
        if t.edges.windows(2).any(|w| w[0] >= w[1]) || t.faces.windows(2).any(|w| w[0] >= w[1]) {
            return false;
        }
        // sorted without duplicates: every entry is used iff the elements
        // produce as many distinct edges / faces
        let nv = self.n_vertices();
        let (vol, surf, seg) = self.vertex_tables();
        let mut nedges = 0;
        let mut nfaces = 0;
        let mut found = Vec::new();
        let mut ffound = Vec::new();
        for v in 0..nv {
            let pv = PointIndex::from_usize(v);
            found.clear();
            self.edges_at(pv, &vol[v], &surf[v], &seg[v], &mut found);
            found.sort();
            found.dedup();
            nedges += found.len();
            ffound.clear();
            self.faces_at(pv, &vol[v], &surf[v], &mut ffound);
            let keys: HashSet<[PointIndex; 3]> = ffound.iter().map(face_key).collect();
            nfaces += keys.len();
        }
        nedges == t.edges.len() && nfaces == t.faces.len()
    }

    /// Clears the numbering (`ClearEdges` / `ClearFaces`).
    pub fn clear_topology(&mut self) {
        self.topology_numbering = TopologyNumbering::default();
    }
}
