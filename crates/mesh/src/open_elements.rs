//! Open elements and related bookkeeping of [`Mesh`] (`meshclass.cpp`):
//! the boundary faces of a domain not yet covered by volume elements
//! (`FindOpenElements`), boundary edges, `FreeOpenElementsEnvironment` and
//! `Compress`.

use netgen_gprim::fxhash::FxHashMap as HashMap;

use crate::element::{Element2d, ElementType, PointType, Segment};
use crate::hashtable::ClosedHashTable;
use crate::index::{FaceRegionIndex, PointIndex};
use crate::mesh::Mesh;

fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

/// Domain number of a face and its fourth point (`tval` in
/// `FindOpenElements`); domain 0 marks a face covered from both sides.
#[derive(Clone, Copy, Debug)]
struct TVal {
    index: i32,
    p4: PointIndex,
}

impl Default for TVal {
    fn default() -> Self {
        Self { index: 0, p4: PointIndex::INVALID }
    }
}

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

impl Mesh {
    /// Number of open elements (`GetNOpenElements`).
    pub fn n_open_elements(&self) -> usize {
        self.openelements.len()
    }

    /// Open element `i`, 1-based (`OpenElement`).
    pub fn open_element(&self, i: usize) -> &Element2d {
        &self.openelements[i - 1]
    }

    /// The open elements (`OpenElements`).
    pub fn open_elements(&self) -> &[Element2d] {
        &self.openelements
    }

    /// The open elements, mutable.
    pub fn open_elements_mut(&mut self) -> &mut Vec<Element2d> {
        &mut self.openelements
    }

    /// Are there open quadrilaterals? (`HasOpenQuads`)
    pub fn has_open_quads(&self) -> bool {
        self.openelements.iter().any(|el| el.np() == 4)
    }

    /// Finds the faces of domain `dom` (all domains for 0) not covered by
    /// volume elements of that domain, oriented towards the uncovered side
    /// (`FindOpenElements`). Their points become fixed points; boundary
    /// edges are rebuilt.
    ///
    /// The faces are collected point by point through a hash table walk,
    /// like upstream, which fixes their order.
    pub fn find_open_elements(&mut self, dom: i32) {
        let np = self.points().len();

        // per point the elements that list it first (tets: their two
        // smallest points), ascending, as flat rows
        let in_dom = |el: &crate::element::Element| !el.is_deleted() && (dom == 0 || dom == el.index().nr1());
        let tet_keys = |el: &crate::element::Element| {
            let mut i4 = [el[0], el[1], el[2], el[3]];
            i4.sort();
            [i4[0], i4[1]]
        };
        let mut el_start = vec![0usize; np + 1];
        for el in self.volume_elements() {
            if in_dom(el) {
                if el.np() == 4 {
                    for pi in tet_keys(el) {
                        el_start[pidx(pi) + 1] += 1;
                    }
                } else {
                    for &pi in el.pnums() {
                        el_start[pidx(pi) + 1] += 1;
                    }
                }
            }
        }
        for i in 0..np {
            el_start[i + 1] += el_start[i];
        }
        let mut el_rows = vec![0usize; el_start[np]];
        {
            let mut fill = el_start.clone();
            let mut put = |pi: PointIndex, ei: usize| {
                el_rows[fill[pidx(pi)]] = ei;
                fill[pidx(pi)] += 1;
            };
            for (ei, el) in self.volume_elements().iter().enumerate() {
                if in_dom(el) {
                    if el.np() == 4 {
                        for pi in tet_keys(el) {
                            put(pi, ei);
                        }
                    } else {
                        for &pi in el.pnums() {
                            put(pi, ei);
                        }
                    }
                }
            }
        }

        let hasface: Vec<bool> = self
            .face_descriptors()
            .iter()
            .map(|fd| {
                let (din, dout) = (fd.domain_in(), fd.domain_out());
                (dom == 0 && (din != 0 || dout != 0)) || (dom != 0 && (din == dom || dout == dom))
            })
            .collect();

        // the surface elements by their smallest point
        let sel_first = |hel: &Element2d| {
            let mut mini = 0;
            for j in 1..hel.np() {
                if hel[j] < hel[mini] {
                    mini = j;
                }
            }
            hel[mini]
        };
        let sel_used = |hel: &Element2d| hasface[hel.index().idx().expect("surface element without face descriptor")];
        let mut sel_start = vec![0usize; np + 1];
        for hel in self.surface_elements() {
            if sel_used(hel) {
                sel_start[pidx(sel_first(hel)) + 1] += 1;
            }
        }
        for i in 0..np {
            sel_start[i + 1] += sel_start[i];
        }
        let mut sel_rows = vec![0usize; sel_start[np]];
        {
            let mut fill = sel_start.clone();
            for (sii, hel) in self.surface_elements().iter().enumerate() {
                if sel_used(hel) {
                    let p = pidx(sel_first(hel));
                    sel_rows[fill[p]] = sii;
                    fill[p] += 1;
                }
            }
        }

        // one table for all points, emptied through the slots it used: the
        // same slots and order as a new table per point
        let mut faceht = ClosedHashTable::<[PointIndex; 3], TVal>::new(16);
        let mut slots: Vec<usize> = Vec::new();
        let mut grown = false;
        let mut openelements = Vec::new();
        for p in 0..np {
            let sels = &sel_rows[sel_start[p]..sel_start[p + 1]];
            let els = &el_rows[el_start[p]..el_start[p + 1]];
            if sels.len() + els.len() == 0 {
                continue;
            }
            let pi = PointIndex::from_usize(p);
            faceht.reset(&slots, grown, 4 * sels.len() + 8 * els.len() + 16);
            slots.clear();
            let size = faceht.size();
            let mut set = |faceht: &mut ClosedHashTable<[PointIndex; 3], TVal>, k: [PointIndex; 3], v: TVal| {
                let (pos, created) = faceht.position_create(k);
                faceht.set_value_at(pos, v);
                if created {
                    slots.push(pos);
                }
            };

            for &sei in sels {
                let mut hel = self.surface_elements()[sei];
                if hel.typ() == ElementType::Trig6 {
                    hel.set_typ(ElementType::Trig).unwrap_or_else(|_| unreachable!());
                }
                let fd = self.face_descriptor(hel.index()).unwrap_or_else(|| unreachable!());
                let (din, dout) = (fd.domain_in(), fd.domain_out());
                let p4 = |h: &Element2d| if h.np() == 3 { PointIndex::INVALID } else { h[3] };
                if din != 0 && (dom == 0 || dom == din) {
                    hel.normalize_numbering();
                    if hel[0] == pi {
                        set(&mut faceht, [hel[0], hel[1], hel[2]], TVal { index: din, p4: p4(&hel) });
                    }
                }
                if dout != 0 && (dom == 0 || dom == dout) {
                    hel.invert();
                    hel.normalize_numbering();
                    if hel[0] == pi {
                        set(&mut faceht, [hel[0], hel[1], hel[2]], TVal { index: dout, p4: p4(&hel) });
                    }
                }
            }

            for &ei in els {
                let el = &self.volume_elements()[ei];
                if el.is_deleted() {
                    continue;
                }
                if (dom == 0 || el.index().nr1() == dom) && el.np() == 4 {
                    // the general path below with plain arrays: face j
                    // inverted and normalized
                    let index = el.index().nr1();
                    for f in TET_FACES {
                        let i3 = normalized3([el[f[0]], el[f[2]], el[f[1]]]);
                        if i3[0] != pi {
                            continue;
                        }
                        if let Some(mut i2) = faceht.get(&i3) {
                            if i2.index == index {
                                i2.index = 0;
                                set(&mut faceht, i3, i2);
                            }
                        } else {
                            let k = normalized3([i3[0], i3[2], i3[1]]);
                            set(&mut faceht, k, TVal { index, p4: PointIndex::INVALID });
                        }
                    }
                } else if dom == 0 || el.index().nr1() == dom {
                    for j in 1..=el.nfaces() {
                        let mut hel = Element2d::new(ElementType::Trig).unwrap_or_else(|_| unreachable!());
                        el.get_face(j, &mut hel);
                        hel.invert();
                        hel.normalize_numbering();
                        if hel[0] == pi {
                            let i3 = [hel[0], hel[1], hel[2]];
                            if let Some(mut i2) = faceht.get(&i3) {
                                if i2.index == el.index().nr1() {
                                    i2.index = 0;
                                    set(&mut faceht, i3, i2);
                                }
                                // upstream reports a third element on the
                                // face when i2.index == 0
                            } else {
                                hel.invert();
                                hel.normalize_numbering();
                                let p4 = if hel.np() == 3 { PointIndex::INVALID } else { hel[3] };
                                set(&mut faceht, [hel[0], hel[1], hel[2]], TVal { index: el.index().nr1(), p4 });
                            }
                        }
                    }
                }
            }

            let mut emit = |i3: [PointIndex; 3], i2: TVal| {
                if i2.index != 0 {
                    let typ = if i2.p4.is_valid() { ElementType::Quad } else { ElementType::Trig };
                    let mut tri = Element2d::new(typ).unwrap_or_else(|_| unreachable!());
                    tri[0] = i3[0];
                    tri[1] = i3[1];
                    tri[2] = i3[2];
                    tri[3] = i2.p4;
                    tri.set_index(FaceRegionIndex::from_nr1(i2.index));
                    openelements.push(tri);
                }
            };
            grown = faceht.size() != size;
            if grown {
                for (i3, i2) in faceht.iter() {
                    emit(i3, i2);
                }
            } else {
                // the used slots in slot order
                slots.sort_unstable();
                for &pos in &slots {
                    emit(faceht.key_at(pos), faceht.value_at(pos));
                }
            }
        }
        self.openelements = openelements;

        self.build_boundary_edges(true);

        let npoints = self.points().len();
        let mut fixed = Vec::new();
        for sel in &self.openelements {
            let be = self.boundaryedges.as_mut().unwrap_or_else(|| unreachable!());
            for j in 1..=sel.np() {
                let a = sel[(j - 1) % sel.np()];
                let b = sel[j % sel.np()];
                be.insert(sorted2(a, b), 1);
            }
            for j in 0..3 {
                let pi = sel[j];
                if pi.nr0() < npoints as i32 {
                    fixed.push(pi);
                }
            }
        }
        for pi in fixed {
            self.points_mut()[pidx(pi)].set_typ(PointType::Fixed);
        }
    }

    /// Builds the table of boundary edges: edges of surface elements and open
    /// elements (value 1) and segments (value 2) (`BuildBoundaryEdges`).
    /// Points of open elements become fixed points. Without `rebuild` an
    /// existing table is kept.
    pub fn build_boundary_edges(&mut self, rebuild: bool) {
        if !rebuild && self.boundaryedges.is_some() {
            return;
        }
        let mut be = HashMap::default();
        for sel in self.surface_elements() {
            if sel.is_deleted() {
                continue;
            }
            if sel.np() <= 4 {
                for j in 0..sel.np() {
                    be.insert(sorted2(sel[j % sel.np()], sel[(j + 1) % sel.np()]), 1);
                }
            } else if sel.typ() == ElementType::Trig6 {
                for j in 0..3 {
                    be.insert(sorted2(sel[j], sel[(j + 1) % 3]), 1);
                }
            }
        }
        let mut fixed = Vec::new();
        for sel in &self.openelements {
            for j in 0..sel.np() {
                be.insert(sorted2(sel[j % sel.np()], sel[(j + 1) % sel.np()]), 1);
                fixed.push(sel[j]);
            }
        }
        for seg in self.segments() {
            be.insert(sorted2(seg[0], seg[1]), 2);
        }
        for pi in fixed {
            self.points_mut()[pidx(pi)].set_typ(PointType::Fixed);
        }
        self.boundaryedges = Some(be);
    }

    /// Is the edge a boundary edge? Builds the table if needed
    /// (`BoundaryEdge`).
    pub fn boundary_edge(&mut self, pi1: PointIndex, pi2: PointIndex) -> bool {
        if self.boundaryedges.is_none() {
            self.build_boundary_edges(true);
        }
        self.boundaryedges.as_ref().unwrap_or_else(|| unreachable!()).contains_key(&sorted2(pi1, pi2))
    }

    /// Is the edge a boundary edge? `false` if the table was not built.
    pub fn boundary_edge_built(&self, pi1: PointIndex, pi2: PointIndex) -> Option<bool> {
        self.boundaryedges.as_ref().map(|be| be.contains_key(&sorted2(pi1, pi2)))
    }

    /// Drops the boundary edge table (`DeleteBoundaryEdges`).
    pub fn delete_boundary_edges(&mut self) {
        self.boundaryedges = None;
    }

    /// Fixes the volume elements farther than `layers` elements from the
    /// open elements (and their points), so optimization only touches the
    /// environment of the front (`FreeOpenElementsEnvironment`).
    pub fn free_open_elements_environment(&mut self, layers: i32) {
        const LARGE: i32 = 9999;
        let np = self.points().len();
        let mut dist = vec![LARGE; np];
        for face in &self.openelements {
            for &pi in face.pnums() {
                dist[pidx(pi)] = 1;
            }
        }
        for _ in 1..=layers {
            for el in self.volume_elements() {
                if !el[0].is_valid() || el.is_deleted() {
                    continue;
                }
                let elmin = el.pnums().iter().fold(LARGE, |m, &pi| if dist[pidx(pi)] < m { dist[pidx(pi)] } else { m });
                if elmin < LARGE {
                    for &pi in el.pnums() {
                        if dist[pidx(pi)] > elmin + 1 {
                            dist[pidx(pi)] = elmin + 1;
                        }
                    }
                }
            }
        }
        for ei in 0..self.volume_elements().len() {
            let el = self.volume_elements()[ei];
            if !el[0].is_valid() || el.is_deleted() {
                continue;
            }
            let elmin = el.pnums().iter().fold(LARGE, |m, &pi| if dist[pidx(pi)] < m { dist[pidx(pi)] } else { m });
            let e =
                self.volume_element_mut(crate::index::ElementIndex::from_usize(ei)).unwrap_or_else(|| unreachable!());
            e.flags.fixed = elmin > layers;
        }
        for (p, d) in dist.iter().enumerate() {
            if *d > layers + 1 {
                self.points_mut()[p].set_typ(PointType::Fixed);
            }
        }
    }

    /// Removes deleted elements and segments (moving the last element into
    /// each hole, like upstream) and unused points, renumbering everything
    /// (`Compress`). Open elements, locked points, point elements and
    /// identifications are renumbered too; the per-face lists and point
    /// classification are rebuilt.
    pub fn compress(&mut self) {
        // the side arrays follow the elements (`CompressSideArray`)
        use crate::hpinfo::size_side_array;
        size_side_array(&mut self.hp_volinfo, self.volelements.len());
        size_side_array(&mut self.hp_surfinfo, self.surfelements.len());
        size_side_array(&mut self.hp_seginfo, self.segments.len());
        let mut i = 0;
        while i < self.volelements.len() {
            let el = &self.volelements[i];
            if !el[0].is_valid() || el.is_deleted() {
                self.volelements.swap_remove(i);
                if !self.hp_volinfo.is_empty() {
                    self.hp_volinfo.swap_remove(i);
                }
            } else {
                i += 1;
            }
        }
        let mut i = 0;
        while i < self.surfelements.len() {
            if self.surfelements[i].is_deleted() {
                self.surfelements.swap_remove(i);
                if !self.hp_surfinfo.is_empty() {
                    self.hp_surfinfo.swap_remove(i);
                }
            } else {
                i += 1;
            }
        }
        let mut i = 0;
        while i < self.segments.len() {
            let s = &self.segments[i];
            if !s[0].is_valid() || !s.index().is_valid() {
                self.segments.swap_remove(i);
                if !self.hp_seginfo.is_empty() {
                    self.hp_seginfo.swap_remove(i);
                }
            } else {
                i += 1;
            }
        }

        let np = self.points.len();
        let mut pused = vec![false; np];
        for el in &self.volelements {
            for &pi in el.pnums() {
                pused[pidx(pi)] = true;
            }
        }
        for el in &self.surfelements {
            for &pi in el.pnums() {
                pused[pidx(pi)] = true;
            }
        }
        for seg in &self.segments {
            for &pi in seg.pnums() {
                pused[pidx(pi)] = true;
            }
        }
        for pe in &self.pointelements {
            pused[pidx(pe.pnum)] = true;
        }
        for el in &self.openelements {
            for &pi in el.pnums() {
                pused[pidx(pi)] = true;
            }
        }
        for &pi in &self.lockedpoints {
            pused[pidx(pi)] = true;
        }

        let mut op2np = vec![PointIndex::INVALID; np];
        let mut hpoints = Vec::new();
        for p in 0..np {
            if pused[p] {
                op2np[p] = PointIndex::from_usize(hpoints.len());
                hpoints.push(self.points[p]);
            }
        }
        self.points = hpoints;
        self.map_points(&op2np);
    }

    /// Renumbers the points: new point `k` is old point `order[k]`, a
    /// permutation. Every element, segment, open element, locked point,
    /// point element, identification, boundary edge and illegal triangle
    /// follows; the per-face lists and topology are rebuilt as by
    /// [`compress`](Self::compress).
    ///
    /// # Panics
    ///
    /// If `order` is not a permutation of the points.
    pub fn renumber_points(&mut self, order: &[PointIndex]) {
        let np = self.points.len();
        assert_eq!(order.len(), np, "not a permutation");
        let mut op2np = vec![PointIndex::INVALID; np];
        for (k, &old) in order.iter().enumerate() {
            let slot = &mut op2np[pidx(old)];
            assert!(!slot.is_valid(), "not a permutation");
            *slot = PointIndex::from_usize(k);
        }
        self.points = order.iter().map(|&old| self.points[pidx(old)]).collect();
        self.map_points(&op2np);
    }

    /// Renumbers the boundary edge table and the illegal triangles, which
    /// upstream's `Compress` leaves as they are. That is harmless there only
    /// because surface points come before inner points and only inner
    /// points are ever dropped, so the shift never reaches the tables; the
    /// check below keeps that case as cheap as before.
    fn map_point_tables(&mut self, op2np: &[PointIndex]) {
        let Some(first_moved) = op2np.iter().enumerate().position(|(i, pi)| pi.idx() != Some(i)) else {
            return;
        };
        let moved = |pi: &PointIndex| pidx(*pi) >= first_moved;
        if let Some(be) = &self.boundaryedges {
            if be.keys().any(|k| k.iter().any(moved)) {
                let be = self.boundaryedges.take().unwrap_or_else(|| unreachable!());
                self.boundaryedges = Some(
                    be.into_iter()
                        .filter_map(|([a, b], v)| {
                            let (na, nb) = (op2np[pidx(a)], op2np[pidx(b)]);
                            (na.is_valid() && nb.is_valid()).then(|| (sorted2(na, nb), v))
                        })
                        .collect(),
                );
            }
        }
        if let Some(trigs) = &self.illegal_trigs {
            if trigs.iter().any(|t| t.iter().any(moved)) {
                let trigs = self.illegal_trigs.take().unwrap_or_else(|| unreachable!());
                self.illegal_trigs = Some(
                    trigs
                        .into_iter()
                        .filter_map(|t| {
                            let mut m = t.map(|pi| op2np[pidx(pi)]);
                            m.sort();
                            m.iter().all(|pi| pi.is_valid()).then_some(m)
                        })
                        .collect(),
                );
            }
        }
    }

    /// Replaces every point index `pi` by `op2np[pi]` and rebuilds what
    /// depends on the numbering (the end of `Compress`).
    fn map_points(&mut self, op2np: &[PointIndex]) {
        self.map_point_tables(op2np);
        let map = |pi: &mut PointIndex| *pi = op2np[pidx(*pi)];
        for el in &mut self.volelements {
            el.pnums_mut().iter_mut().for_each(map);
        }
        for el in &mut self.surfelements {
            el.pnums_mut().iter_mut().for_each(map);
        }
        for seg in &mut self.segments {
            for j in 0..seg.np() {
                map(&mut seg[j]);
            }
        }
        for pe in &mut self.pointelements {
            map(&mut pe.pnum);
        }
        for el in &mut self.openelements {
            el.pnums_mut().iter_mut().for_each(map);
        }
        for pi in &mut self.lockedpoints {
            map(pi);
        }
        self.ident.map_points(op2np);
        self.rebuild_surface_element_lists();
        self.calc_surfaces_of_node();
        self.clear_topology();
    }
}

/// `pi3map` / `pi4map` of `LegalTet2`: for an edge `(i, j)` of a tet, the
/// other two vertices.
const PI3MAP: [[i32; 4]; 4] = [[-1, 2, 1, 1], [2, -1, 0, 0], [1, 0, -1, 0], [1, 0, 0, -1]];
const PI4MAP: [[i32; 4]; 4] = [[-1, 3, 3, 2], [3, -1, 3, 2], [3, 3, -1, 1], [2, 2, 1, -1]];
/// `gftetfacesa`: local vertices of the faces of a tet.
const TETFACES: [[usize; 3]; 4] = [[1, 2, 3], [2, 0, 3], [0, 1, 3], [1, 0, 2]];

impl Mesh {
    /// Is the tet legal, i.e. not touching the boundary in a way that cannot
    /// be meshed around (two boundary faces without a segment between them,
    /// three boundary edges at a surface point, ...)? Uses and sets the
    /// element's legality cache (`LegalTet` / `LegalTet2`). Non-tets are
    /// legal.
    pub fn legal_tet(&mut self, el: &mut crate::element::Element) -> bool {
        if let Some(illegal) = el.illegal() {
            return !illegal;
        }
        let legal = self.legal_tet2(el);
        el.set_illegal(!legal);
        legal
    }

    /// [`legal_tet`](Self::legal_tet) for volume element `ei`, caching the
    /// result in the mesh.
    pub fn legal_tet_at(&mut self, ei: crate::index::ElementIndex) -> bool {
        let mut el = *self.volume_element(ei).expect("no such element");
        let legal = self.legal_tet(&mut el);
        *self.volume_element_mut(ei).unwrap_or_else(|| unreachable!()) = el;
        legal
    }

    /// [`legal_tet`](Self::legal_tet) without writing a cache: `el`'s cached
    /// answer if it has one, else the computed one. Needs the boundary edges
    /// built (as by [`build_boundary_edges`](Self::build_boundary_edges)).
    ///
    /// # Panics
    ///
    /// If the boundary edges are not built.
    #[must_use]
    pub fn legal_tet_cached_or_computed(&self, el: &crate::element::Element) -> bool {
        assert!(self.boundaryedges.is_some(), "boundary edges not built");
        match el.illegal() {
            Some(illegal) => !illegal,
            None => self.legal_tet2_built(el),
        }
    }

    fn legal_tet2(&mut self, el: &crate::element::Element) -> bool {
        if self.boundaryedges.is_none() {
            self.build_boundary_edges(true);
        }
        self.legal_tet2_built(el)
    }

    fn legal_tet2_built(&self, el: &crate::element::Element) -> bool {
        if el.typ() != ElementType::Tet {
            return true;
        }
        let pointtype: [PointType; 4] = std::array::from_fn(|i| self.points()[pidx(el[i])].typ());
        let mut cnti = 0;
        for t in pointtype {
            if t == PointType::Inner {
                cnti += 1;
                if cnti >= 2 {
                    return true;
                }
            }
        }
        let bface: [bool; 4] = std::array::from_fn(|i| {
            self.surface_element_with([el[TETFACES[i][0]], el[TETFACES[i][1]], el[TETFACES[i][2]]]).is_some()
        });
        let be = self.boundaryedges.as_ref().unwrap_or_else(|| unreachable!());
        let mut bedge = [[false; 4]; 4];
        let mut segedge = [[false; 4]; 4];
        for i in 0..4 {
            for j in 0..i {
                let (b, s) = match be.get(&sorted2(el[i], el[j])) {
                    Some(&v) => (true, v == 2),
                    None => (false, false),
                };
                segedge[j][i] = s;
                segedge[i][j] = s;
                bedge[j][i] = b;
                bedge[i][j] = b;
            }
        }
        for i in 0..3 {
            for j in i + 1..4 {
                if bface[i] && bface[j] && !segedge[PI3MAP[i][j] as usize][PI4MAP[i][j] as usize] {
                    return false;
                }
            }
        }
        for i in 0..4 {
            if pointtype[i] == PointType::Surface && (0..4).all(|j| j == i || bedge[i][j]) {
                return false;
            }
        }
        for fnr in 0..4 {
            if !bface[fnr] {
                for i in 0..4 {
                    if i != fnr {
                        let pi1 = PI3MAP[i][fnr] as usize;
                        let pi2 = PI4MAP[i][fnr] as usize;
                        if pointtype[i] == PointType::Surface && bedge[i][pi1] && bedge[i][pi2] {
                            return false;
                        }
                        if pointtype[i] == PointType::Edge
                            && ((bedge[i][pi1] && segedge[i][pi2]) || (bedge[i][pi2] && segedge[i][pi1]))
                        {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    /// Evaluates (and caches in the elements) the legality of every volume
    /// element of domain `domain` (all for 0); returns the number of illegal
    /// ones (`MarkIllegalElements`).
    pub fn mark_illegal_elements(&mut self, domain: i32) -> usize {
        if self.boundaryedges.is_none() {
            self.build_boundary_edges(true);
        }
        let mut cnt = 0;
        for i in 0..self.volume_elements().len() {
            let idx = self.volume_elements()[i].index().nr1();
            if (domain == 0 || idx == domain) && !self.legal_tet_at(crate::index::ElementIndex::from_usize(i)) {
                cnt += 1;
            }
        }
        cnt
    }

    /// For every point the (live) volume elements containing it, in element
    /// order; with `free_points`, only for those points; with `domain`
    /// non-zero, only elements of that domain (`CreatePoint2ElementTable`).
    pub fn point_to_element_table(
        &self,
        free_points: Option<&[bool]>,
        domain: i32,
    ) -> Vec<Vec<crate::index::ElementIndex>> {
        let wanted = |el: &crate::element::Element| !el.is_deleted() && (domain == 0 || el.index().nr1() == domain);
        let free = |pi: PointIndex| free_points.is_none_or(|f| f[pidx(pi)]);
        // count first, so every row is allocated once
        let mut count = vec![0usize; self.points().len()];
        for el in self.volume_elements().iter().filter(|el| wanted(el)) {
            for &pi in el.pnums() {
                if free(pi) {
                    count[pidx(pi)] += 1;
                }
            }
        }
        let mut table: Vec<Vec<crate::index::ElementIndex>> = count.into_iter().map(Vec::with_capacity).collect();
        // elements go in by increasing number, so every row comes out sorted
        // (upstream sorts each row)
        for (ei, el) in self.volume_elements().iter().enumerate() {
            if !wanted(el) {
                continue;
            }
            for &pi in el.pnums() {
                if free(pi) {
                    table[pidx(pi)].push(crate::index::ElementIndex::from_usize(ei));
                }
            }
        }
        table
    }

    /// Normalizes the element numbering (`OrderElements`): triangles
    /// rotated to start with their smallest point, tets with the smallest
    /// point first and the smallest of the rest second, orientation kept.
    pub fn order_elements(&mut self) {
        for el in &mut self.surfelements {
            if el.typ() == ElementType::Trig {
                while el[0] > el[1] || el[0] > el[2] {
                    let hp = el[0];
                    el[0] = el[1];
                    el[1] = el[2];
                    el[2] = hp;
                    let g = el.geominfo_mut();
                    let hgi = g[0];
                    g[0] = g[1];
                    g[1] = g[2];
                    g[2] = hgi;
                }
            }
        }
        for el in &mut self.volelements {
            if el.typ() == ElementType::Tet {
                let mut mini = 0;
                for i in 1..4 {
                    if el[i] < el[mini] {
                        mini = i;
                    }
                }
                if mini != 0 {
                    let mut i3 = usize::MAX;
                    let mut i4 = usize::MAX;
                    for i in 1..4 {
                        if i != mini {
                            i4 = i3;
                            i3 = i;
                        }
                    }
                    let pn = el.pnums_mut();
                    pn.swap(0, mini);
                    pn.swap(i3, i4);
                }
                while el[1] > el[2] || el[1] > el[3] {
                    let hp = el[1];
                    el[1] = el[2];
                    el[2] = el[3];
                    el[3] = hp;
                }
            }
        }
    }
}

impl Mesh {
    /// The face of segment `s`, or -1 (`seg_fdi` of `FindOpenSegments`).
    fn segment_face(&self, s: &Segment) -> i32 {
        if self.has_edge_descriptor(s) {
            if let Some(ed) = self.edge_descriptor(s.index()) {
                if ed.index().is_valid() {
                    return ed.index().nr1();
                }
            }
        }
        -1
    }

    /// Finds the segments of face `surfnr` (all faces for 0) that no
    /// surface element covers, and the element edges not matched by another
    /// element or a segment (`FindOpenSegments`): oriented so that the
    /// missing element lies to their left, in hash table order, with the
    /// geometry information of the element or segment they come from.
    pub fn find_open_segments(&mut self, surfnr: i32) {
        let size = 2 * (4 * self.surface_elements().len() + self.segments().len()) + 8;
        let mut faceht: ClosedHashTable<([PointIndex; 2], i32), i32> = ClosedHashTable::new(size);
        for (i, seg) in self.segments().iter().enumerate() {
            let f = self.segment_face(seg);
            if surfnr == 0 || f == surfnr {
                // upstream prints an error for segments used twice
                faceht.set(([seg[0], seg[1]], f), -(i as i32 + 1));
            }
        }
        for (i, el) in self.surface_elements().iter().enumerate() {
            if el.is_deleted() {
                continue;
            }
            let f = el.index().nr1();
            if surfnr == 0 || f == surfnr {
                let np = el.np();
                for j in 0..np {
                    let (pi1, pi2) = (el[j], el[(j + 1) % np]);
                    if faceht.contains(&([pi1, pi2], f)) {
                        faceht.set(([pi1, pi2], f), 0);
                    } else {
                        faceht.set(([pi2, pi1], f), i as i32 + 1);
                    }
                }
            }
        }
        let mut opensegments = Vec::new();
        let mut faces = Vec::new();
        for (key, data) in faceht.iter() {
            if data == 0 {
                continue;
            }
            let ([p0, p1], face) = key;
            let mut seg = Segment::new(p0, p1);
            if data > 0 {
                let el = &self.surface_elements()[data as usize - 1];
                for k in 0..el.np() {
                    if seg[0] == el[k] {
                        seg.epgeominfo_mut(0).gi = el.geominfo()[k];
                    }
                    if seg[1] == el[k] {
                        seg.epgeominfo_mut(1).gi = el.geominfo()[k];
                    }
                }
            } else {
                let lseg = &self.segments()[(-data) as usize - 1];
                seg.epgeominfo_mut(0).gi = lseg.epgeominfo(0).gi;
                seg.epgeominfo_mut(1).gi = lseg.epgeominfo(1).gi;
            }
            opensegments.push(seg);
            faces.push(face);
        }
        self.opensegments = opensegments;
        self.opensegment_faces = faces;
    }

    /// Removes the surface elements touching an open segment, moving the
    /// last element into each freed slot (`RemoveOneLayerSurfaceElements`).
    pub fn remove_one_layer_surface_elements(&mut self) {
        let np = self.points().len();
        self.find_open_segments(0);
        let mut frontpoints = vec![false; np];
        for seg in &self.opensegments {
            frontpoints[seg[0].idx().expect("invalid point")] = true;
            frontpoints[seg[1].idx().expect("invalid point")] = true;
        }
        let remove: Vec<bool> = self
            .surface_elements()
            .iter()
            .map(|el| el.pnums().iter().any(|p| p.idx().is_some_and(|k| frontpoints[k])))
            .collect();
        let mut i = self.surfelements.len();
        while i >= 1 {
            if remove[i - 1] || !self.surfelements[i - 1][0].is_valid() {
                let last = self.surfelements.len() - 1;
                self.surfelements.swap(i - 1, last);
                self.surfelements.pop();
            }
            i -= 1;
        }
        self.rebuild_surface_element_lists();
    }
}

/// The points of the faces of a tet, 0-based, as `Element::get_face`
/// takes them.
const TET_FACES: [[usize; 3]; 4] = [[1, 2, 3], [2, 0, 3], [0, 1, 3], [1, 0, 2]];

/// `Element2d::normalize_numbering` of a triangle: rotated so the smallest
/// point comes first.
#[inline]
fn normalized3(p: [PointIndex; 3]) -> [PointIndex; 3] {
    if p[0] < p[1] && p[0] < p[2] {
        p
    } else if p[1] < p[2] {
        [p[1], p[2], p[0]]
    } else {
        [p[2], p[0], p[1]]
    }
}
