//! Volume mesh optimization (`MeshOptimize3d` in `improve3.hpp` /
//! `improve3.cpp`).
//!
//! Upstream evaluates candidate operations in parallel and applies them in
//! the order of their improvement (ties by candidate number); the port
//! evaluates sequentially, which gives the same candidates and order. The
//! total badness returned by [`MeshOptimize3d::update_badness`] is summed in
//! element order here, while upstream's parallel sum depends on the thread
//! split; upstream only uses the count of bad elements.

use std::collections::HashMap;

use netgen_mesh::{Element, Element2d, ElementIndex, ElementType, Mesh, PointIndex, VolumeRegionIndex};

use crate::meshtool::{calc_bad, wrong_orientation};
use crate::params::MeshingParameters;

/// What the optimizer aims for (`OPTIMIZEGOAL`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum OptimizeGoal {
    /// Element quality (`OPT_QUALITY`).
    Quality,
    /// Conformity with the open faces and boundary edges (`OPT_CONFORM`).
    Conform,
    /// Remaining elements (`OPT_REST`).
    Rest,
    /// Worst element (`OPT_WORSTCASE`).
    WorstCase,
    /// Legal elements (`OPT_LEGAL`).
    Legal,
}

/// `IMPROVEMENT_CONFORMING_EDGE` (an `int` upstream).
const IMPROVEMENT_CONFORMING_EDGE: f64 = -1e6;

/// `NotTooBad`
fn not_too_bad(bad1: f64, bad2: f64) -> bool {
    (bad2 <= bad1) || (bad2 <= 100.0 * bad1 && bad2 <= 1e18) || (bad2 <= 1e8)
}

fn sorted3(mut a: [PointIndex; 3]) -> [PointIndex; 3] {
    a.sort();
    a
}

#[inline]
fn eidx(ei: ElementIndex) -> usize {
    ei.idx().expect("invalid element")
}

/// The edges of the free elements, each once: per point (in point order)
/// the sorted edges starting there (`BuildEdgeList` with `AppendEdges`).
/// Fixed elements contribute nothing; non-tets contribute the edges of their
/// first four points, like upstream.
pub fn build_edge_list(mesh: &Mesh, elementsonnode: &[Vec<ElementIndex>]) -> Vec<(PointIndex, PointIndex)> {
    const TETEDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
    let mut edges = Vec::new();
    let mut local: Vec<(PointIndex, PointIndex)> = Vec::new();
    for (p, row) in elementsonnode.iter().enumerate() {
        let pi = PointIndex::from_usize(p);
        local.clear();
        for &ei in row {
            let elem = &mesh.volume_elements()[eidx(ei)];
            if elem.is_deleted() || elem.flags.fixed {
                continue;
            }
            for e in TETEDGES {
                let (mut pi0, mut pi1) = (elem[e[0]], elem[e[1]]);
                if pi1 < pi0 {
                    std::mem::swap(&mut pi0, &mut pi1);
                }
                if pi0 == pi {
                    local.push((pi0, pi1));
                }
            }
        }
        local.sort();
        local.dedup();
        edges.extend_from_slice(&local);
    }
    edges
}

/// The volume optimizer (`MeshOptimize3d`).
pub struct MeshOptimize3d<'a> {
    mesh: &'a mut Mesh,
    mp: &'a MeshingParameters,
    goal: OptimizeGoal,
    min_badness: f64,
    /// element badness during a pass; NaN = not computed
    badness: Vec<f32>,
}

impl<'a> MeshOptimize3d<'a> {
    /// An optimizer for `mesh` (`MeshOptimize3d(mesh, mp, goal)`).
    pub fn new(mesh: &'a mut Mesh, mp: &'a MeshingParameters, goal: OptimizeGoal) -> Self {
        Self { mesh, mp, goal, min_badness: 0.0, badness: Vec::new() }
    }

    /// The mesh.
    pub fn mesh(&mut self) -> &mut Mesh {
        self.mesh
    }

    /// Sets the goal (`SetGoal`).
    pub fn set_goal(&mut self, goal: OptimizeGoal) {
        self.goal = goal;
    }

    /// Only elements worse than this are optimized (`SetMinBadness`).
    pub fn set_min_badness(&mut self, b: f64) {
        self.min_badness = b;
    }

    fn ensure_badness_size(&mut self) {
        let ne = self.mesh.volume_elements().len();
        if self.badness.len() < ne {
            self.badness.resize(ne, f32::NAN);
        }
    }

    fn get_badness(&mut self, ei: ElementIndex) -> f32 {
        self.ensure_badness_size();
        let i = eidx(ei);
        if self.badness[i].is_nan() {
            self.badness[i] = calc_bad(self.mesh.points(), &self.mesh.volume_elements()[i], 0.0, self.mp) as f32;
        }
        self.badness[i]
    }

    /// `Mesh::Compress` keeping the badness cache aligned (`CompressMesh`).
    fn compress_mesh(&mut self) {
        self.ensure_badness_size();
        let mut old_of_new: Vec<usize> = (0..self.badness.len()).collect();
        let mut n = old_of_new.len();
        let mut i = 0;
        while i < n {
            let el = &self.mesh.volume_elements()[old_of_new[i]];
            if !el[0].is_valid() || el.is_deleted() {
                n -= 1;
                old_of_new[i] = old_of_new[n];
            } else {
                i += 1;
            }
        }
        self.badness = (0..n).map(|i| self.badness[old_of_new[i]]).collect();
        self.mesh.compress();
    }

    /// Computes missing badness values; returns the total and maximal
    /// badness and the number of elements worse than the minimal badness
    /// (`UpdateBadness`).
    pub fn update_badness(&mut self) -> (f64, f64, i32) {
        self.ensure_badness_size();
        let mut total = 0.0;
        let mut maxbad: f64 = 0.0;
        let mut bad_elements = 0;
        for i in 0..self.mesh.volume_elements().len() {
            let el = self.mesh.volume_elements()[i];
            let dom = self.mp.only3d_domain_nr;
            if dom != 0 && dom != el.index().nr1() {
                continue;
            }
            if self.badness[i].is_nan() {
                self.badness[i] = calc_bad(self.mesh.points(), &el, 0.0, self.mp) as f32;
            }
            let bad = f64::from(self.badness[i]);
            total += bad;
            maxbad = if maxbad < bad { bad } else { maxbad };
            if bad > self.min_badness {
                bad_elements += 1;
            }
        }
        (total, maxbad, bad_elements)
    }

    fn has_bad_element(&mut self, els: &[ElementIndex]) -> bool {
        els.iter().any(|&ei| f64::from(self.get_badness(ei)) > self.min_badness)
    }

    fn has_illegal_element(&mut self, els: &[ElementIndex]) -> bool {
        els.iter().any(|&ei| !self.mesh.legal_tet_at(ei))
    }

    fn needs_optimization(&mut self, els: &[ElementIndex]) -> bool {
        match self.goal {
            OptimizeGoal::Legal => self.has_illegal_element(els),
            OptimizeGoal::Quality => self.has_bad_element(els),
            _ => true,
        }
    }

    fn legal_penalty(&self) -> f64 {
        if self.goal == OptimizeGoal::Legal {
            1e15
        } else {
            1e6
        }
    }

    /// Sum of the badness of `els`, plus the legality penalty if one of them
    /// is illegal (and `apply_illegal_penalty`).
    fn combined_badness(&mut self, els: &[Element], apply_illegal_penalty: bool) -> f64 {
        let mut bad = 0.0;
        let mut have_illegal = false;
        for el in els {
            bad += calc_bad(self.mesh.points(), el, 0.0, self.mp);
            if apply_illegal_penalty && !have_illegal {
                let mut e = *el;
                e.touch();
                have_illegal = !self.mesh.legal_tet(&mut e);
            }
        }
        if have_illegal && apply_illegal_penalty {
            bad += self.legal_penalty();
        }
        bad
    }

    /// Tries to swap the edge `pi1 pi2`: replaces the ring of tets around it
    /// by a better triangulation of the ring (3 -> 2, 4 -> 4, n -> 2n - 4).
    /// Returns the change in badness (negative if improving); with
    /// `check_only` nothing is changed (`SwapImproveEdge`).
    ///
    /// # Panics
    ///
    /// On an inconsistent ring of three tets (upstream throws "Illegal state
    /// observed in SwapImprove").
    pub fn swap_improve_edge(
        &mut self,
        working_elements: Option<&[bool]>,
        elementsonnode: &[Vec<ElementIndex>],
        faces: &HashMap<[PointIndex; 3], i32>,
        pi1: PointIndex,
        pi2: PointIndex,
        check_only: bool,
    ) -> f64 {
        let (mut pi1, mut pi2) = (pi1, pi2);
        let mut d_badness = 0.0;
        if pi2 < pi1 {
            std::mem::swap(&mut pi1, &mut pi2);
        }
        if self.mesh.boundary_edge(pi1, pi2) {
            return 0.0;
        }

        let mut hasbothpoints: Vec<ElementIndex> = Vec::new();
        for &elnr in &elementsonnode[pi1.idx().expect("invalid point")] {
            let elem = &self.mesh.volume_elements()[eidx(elnr)];
            if elem.is_deleted() {
                return 0.0;
            }
            let has1 = elem.pnums().contains(&pi1);
            let has2 = elem.pnums().contains(&pi2);
            if has1 && has2 && !hasbothpoints.contains(&elnr) {
                hasbothpoints.push(elnr);
            }
        }

        for &ei in &hasbothpoints {
            let el = &self.mesh.volume_elements()[eidx(ei)];
            if el.typ() != ElementType::Tet {
                return 0.0;
            }
            let dom = self.mp.only3d_domain_nr;
            if dom != 0 && dom != el.index().nr1() {
                return 0.0;
            }
            if el.flags.fixed {
                return 0.0;
            }
            if let Some(w) = working_elements {
                if eidx(ei) < w.len() && !w[eidx(ei)] {
                    return 0.0;
                }
            }
            if el.is_deleted() {
                return 0.0;
            }
            if wrong_orientation(self.mesh.points(), el) {
                return 0.0;
            }
        }

        if !self.needs_optimization(&hasbothpoints) {
            return 0.0;
        }

        let nsuround = hasbothpoints.len();
        let mattyp = self.mesh.volume_elements()[eidx(hasbothpoints[0])].index().nr1();
        let el_of = |a: PointIndex, b: PointIndex, c: PointIndex, d: PointIndex| -> Element {
            let mut el = Element::tet([a, b, c, d]);
            el.set_index(VolumeRegionIndex::from_nr1(mattyp));
            el
        };
        let vol = |m: &Mesh, ei: ElementIndex| m.volume_elements()[eidx(ei)];

        if nsuround == 3 {
            let mut pi3 = PointIndex::INVALID;
            let mut pi4 = PointIndex::INVALID;
            let elem = vol(self.mesh, hasbothpoints[0]);
            for l in 0..4 {
                if elem[l] != pi1 && elem[l] != pi2 {
                    pi4 = pi3;
                    pi3 = elem[l];
                }
            }
            let mut el31 = el_of(pi1, pi2, pi3, pi4);
            if wrong_orientation(self.mesh.points(), &el31) {
                std::mem::swap(&mut pi3, &mut pi4);
                el31[2] = pi3;
                el31[3] = pi4;
            }
            let mut pi5 = PointIndex::INVALID;
            for k in 0..3 {
                let elemk = vol(self.mesh, hasbothpoints[k]);
                if elemk.pnums()[..4].contains(&pi4) {
                    for l in 0..4 {
                        if elemk[l] != pi1 && elemk[l] != pi2 && elemk[l] != pi4 {
                            pi5 = elemk[l];
                        }
                    }
                }
            }
            assert!(pi5.is_valid(), "Illegal state observed in SwapImprove");

            let el32 = el_of(pi1, pi2, pi4, pi5);
            let el33 = el_of(pi1, pi2, pi5, pi3);
            let el21 = el_of(pi3, pi4, pi5, pi2);
            let el22 = el_of(pi5, pi4, pi3, pi1);

            let bad1 = self.combined_badness(&[el31, el32, el33], true);
            let mut bad2 = self.combined_badness(&[el21, el22], true);

            if self.goal == OptimizeGoal::Conform
                && not_too_bad(bad1, bad2)
                && faces.contains_key(&sorted3([pi3, pi4, pi5]))
            {
                bad2 = bad1 + IMPROVEMENT_CONFORMING_EDGE;
            }

            if bad2 < bad1 {
                d_badness = bad2 - bad1;
                if check_only {
                    return d_badness;
                }
                for k in 0..3 {
                    self.mesh.volume_element_mut(hasbothpoints[k]).unwrap_or_else(|| unreachable!()).delete();
                }
                self.mesh.add_volume_element(el21);
                self.mesh.add_volume_element(el22);
            }
        }

        if nsuround == 4 {
            let mut pi3 = PointIndex::INVALID;
            let mut pi4 = PointIndex::INVALID;
            let elem1 = vol(self.mesh, hasbothpoints[0]);
            for l in 0..4 {
                if elem1[l] != pi1 && elem1[l] != pi2 {
                    pi4 = pi3;
                    pi3 = elem1[l];
                }
            }
            let el1 = el_of(pi1, pi2, pi3, pi4);
            if wrong_orientation(self.mesh.points(), &el1) {
                std::mem::swap(&mut pi3, &mut pi4);
            }
            let mut pi5 = PointIndex::INVALID;
            for k in 0..4 {
                let elem = vol(self.mesh, hasbothpoints[k]);
                if elem.pnums().contains(&pi4) {
                    for l in 0..4 {
                        if elem[l] != pi1 && elem[l] != pi2 && elem[l] != pi4 {
                            pi5 = elem[l];
                        }
                    }
                }
            }
            let mut pi6 = PointIndex::INVALID;
            for k in 0..4 {
                let elem = vol(self.mesh, hasbothpoints[k]);
                if elem.pnums().contains(&pi3) {
                    for l in 0..4 {
                        if elem[l] != pi1 && elem[l] != pi2 && elem[l] != pi3 {
                            pi6 = elem[l];
                        }
                    }
                }
            }

            let pen = self.goal != OptimizeGoal::Conform;
            let a = [
                el_of(pi1, pi2, pi3, pi4),
                el_of(pi1, pi2, pi4, pi5),
                el_of(pi1, pi2, pi5, pi6),
                el_of(pi1, pi2, pi6, pi3),
            ];
            let bad1 = self.combined_badness(&a, pen);
            let b = [
                el_of(pi3, pi5, pi2, pi4),
                el_of(pi3, pi5, pi4, pi1),
                el_of(pi3, pi5, pi1, pi6),
                el_of(pi3, pi5, pi6, pi2),
            ];
            let bad2 = self.combined_badness(&b, pen);
            let c = [
                el_of(pi4, pi6, pi3, pi2),
                el_of(pi4, pi6, pi2, pi5),
                el_of(pi4, pi6, pi5, pi1),
                el_of(pi4, pi6, pi1, pi3),
            ];
            let bad3 = self.combined_badness(&c, pen);

            let mut swap2 = false;
            let mut swap3 = false;
            if self.goal == OptimizeGoal::Conform {
                swap2 = self.mesh.boundary_edge(pi3, pi5) && not_too_bad(bad1, bad2);
                swap3 = self.mesh.boundary_edge(pi4, pi6) && not_too_bad(bad1, bad3);
                if swap2 || swap3 {
                    d_badness = IMPROVEMENT_CONFORMING_EDGE;
                }
            }
            if self.goal != OptimizeGoal::Conform || (!swap2 && !swap3) {
                swap2 = (bad2 < bad1) && (bad2 < bad3);
                swap3 = !swap2 && (bad3 < bad1);
                d_badness = if swap2 { bad2 - bad1 } else { bad3 - bad1 };
            }
            if check_only {
                return d_badness;
            }
            let new = if swap2 {
                Some(b)
            } else if swap3 {
                Some(c)
            } else {
                None
            };
            if let Some(new) = new {
                for &ei in &hasbothpoints {
                    self.mesh.volume_element_mut(ei).unwrap_or_else(|| unreachable!()).delete();
                }
                for el in new {
                    self.mesh.add_volume_element(el);
                }
            }
        }

        if nsuround >= 5 {
            let mut pi3 = PointIndex::INVALID;
            let mut pi4 = PointIndex::INVALID;
            let elem = vol(self.mesh, hasbothpoints[0]);
            for l in 0..4 {
                if elem[l] != pi1 && elem[l] != pi2 {
                    pi4 = pi3;
                    pi3 = elem[l];
                }
            }
            if wrong_orientation(self.mesh.points(), &el_of(pi1, pi2, pi3, pi4)) {
                std::mem::swap(&mut pi3, &mut pi4);
            }
            let mut suroundpts = vec![PointIndex::INVALID; nsuround];
            let mut tetused = vec![false; nsuround];
            suroundpts[0] = pi3;
            suroundpts[1] = pi4;
            tetused[0] = true;
            for l in 2..nsuround {
                let oldpi = suroundpts[l - 1];
                let mut newpi = PointIndex::INVALID;
                for k in 0..nsuround {
                    if newpi.is_valid() {
                        break;
                    }
                    if !tetused[k] {
                        let nel = vol(self.mesh, hasbothpoints[k]);
                        for k2 in 0..4 {
                            if newpi.is_valid() {
                                break;
                            }
                            if nel[k2] == oldpi {
                                let s = nel[0].nr0() + nel[1].nr0() + nel[2].nr0() + nel[3].nr0();
                                newpi = PointIndex::from_nr0(s - pi1.nr0() - pi2.nr0() - oldpi.nr0());
                                tetused[k] = true;
                                suroundpts[l] = newpi;
                            }
                        }
                    }
                }
            }

            let mut bad1 = 0.0;
            for k in 0..nsuround {
                let el = el_of(pi1, pi2, suroundpts[k], suroundpts[(k + 1) % nsuround]);
                bad1 += calc_bad(self.mesh.points(), &el, 0.0, self.mp);
            }

            let mut bestl: i32 = -1;
            let mut confface: i32 = -1;
            let mut confedge: i32 = -1;
            let mut badopt = bad1;
            for l in 0..nsuround {
                let mut bad2 = 0.0;
                for k in l + 1..=nsuround + l - 2 {
                    let pil = suroundpts[l];
                    let pik0 = suroundpts[k % nsuround];
                    let pik1 = suroundpts[(k + 1) % nsuround];
                    bad2 += self.combined_badness(&[el_of(pil, pik0, pik1, pi2)], true);
                    bad2 += self.combined_badness(&[el_of(pil, pik1, pik0, pi1)], true);
                }
                if bad2 < badopt {
                    bestl = l as i32;
                    badopt = bad2;
                }
                if self.goal == OptimizeGoal::Conform {
                    let nottoobad = not_too_bad(bad1, bad2);
                    for k in l + 1..=nsuround + l - 2 {
                        let hi3 = sorted3([suroundpts[l], suroundpts[k % nsuround], suroundpts[(k + 1) % nsuround]]);
                        if faces.contains_key(&hi3) && nottoobad {
                            confface = l as i32;
                        }
                    }
                    for k in l + 2..=nsuround + l - 2 {
                        if self.mesh.boundary_edge(suroundpts[l], suroundpts[k % nsuround]) && nottoobad {
                            confedge = l as i32;
                        }
                    }
                }
            }
            if confedge != -1 {
                bestl = confedge;
            }
            if confface != -1 {
                bestl = confface;
            }
            if confface != -1 || confedge != -1 {
                badopt = bad1 + IMPROVEMENT_CONFORMING_EDGE;
            }

            if bestl != -1 {
                d_badness = badopt - bad1;
                if check_only {
                    return d_badness;
                }
                let bestl = bestl as usize;
                for k in bestl + 1..=nsuround + bestl - 2 {
                    let pi = suroundpts[bestl];
                    let pik0 = suroundpts[k % nsuround];
                    let pik1 = suroundpts[(k + 1) % nsuround];
                    self.mesh.add_volume_element(el_of(pi, pik0, pik1, pi2));
                    self.mesh.add_volume_element(el_of(pi, pik1, pik0, pi1));
                }
                for &ei in &hasbothpoints {
                    let rel = self.mesh.volume_element_mut(ei).unwrap_or_else(|| unreachable!());
                    rel.delete();
                    for k1 in 0..4 {
                        rel[k1].invalidate();
                    }
                }
            }
        }
        d_badness
    }

    /// Edge swapping over the whole mesh (`SwapImprove`): candidate edges
    /// are evaluated on the current mesh, then applied from the best
    /// improvement on. With the conformity goal, open elements closed by new
    /// tets are removed. Ends with `Compress`.
    pub fn swap_improve(&mut self, working_elements: Option<&[bool]>) {
        self.mesh.build_boundary_edges(false);
        let np = self.mesh.points().len();
        let mut free_points = vec![false; np];
        for el in self.mesh.volume_elements() {
            if el.flags.fixed || el.typ() != ElementType::Tet {
                continue;
            }
            let dom = self.mp.only3d_domain_nr;
            if dom != 0 && dom != el.index().nr1() {
                continue;
            }
            for &pi in el.pnums() {
                free_points[pi.idx().expect("invalid point")] = true;
            }
        }
        let elementsonnode = self.mesh.point_to_element_table(Some(&free_points), self.mp.only3d_domain_nr);

        let mut faces: HashMap<[PointIndex; 3], i32> = HashMap::new();
        if self.goal == OptimizeGoal::Conform {
            for (i, hel) in self.mesh.open_elements().iter().enumerate() {
                faces.insert(sorted3([hel[0], hel[1], hel[2]]), i as i32 + 1);
            }
        }

        let edges = build_edge_list(self.mesh, &elementsonnode);
        self.update_badness();
        let num_elements_before = self.mesh.volume_elements().len();

        let mut candidates: Vec<(f64, usize)> = Vec::new();
        for (i, &(pi0, pi1)) in edges.iter().enumerate() {
            let d = self.swap_improve_edge(working_elements, &elementsonnode, &faces, pi0, pi1, true);
            if d < 0.0 {
                candidates.push((d, i));
            }
        }
        candidates.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or_else(|| unreachable!()).then(a.1.cmp(&b.1)));
        for &(_, i) in &candidates {
            let (pi0, pi1) = edges[i];
            self.swap_improve_edge(working_elements, &elementsonnode, &faces, pi0, pi1, false);
        }

        if self.goal == OptimizeGoal::Conform {
            let ne = self.mesh.volume_elements().len();
            let mut closed = Vec::new();
            for ei in num_elements_before..ne {
                let el = self.mesh.volume_elements()[ei];
                for i in 1..=4 {
                    let mut sel = Element2d::default();
                    el.get_face(i, &mut sel);
                    if let Some(&f) = faces.get(&sorted3([sel[0], sel[1], sel[2]])) {
                        closed.push((f - 1) as usize);
                    }
                }
            }
            let open = self.mesh.open_elements_mut();
            for i in closed {
                open[i].delete();
            }
            let mut i = open.len();
            while i > 0 {
                i -= 1;
                if open[i].is_deleted() {
                    open.swap_remove(i);
                }
            }
            self.mesh.delete_boundary_edges();
        }
        self.compress_mesh();
    }
}
