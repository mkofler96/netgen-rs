//! Volume mesh optimization (`MeshOptimize3d` in `improve3.hpp` /
//! `improve3.cpp`).
//!
//! Upstream evaluates candidate operations in parallel and applies them in
//! the order of their improvement (ties by candidate number); the port
//! evaluates sequentially, which gives the same candidates and order. The
//! total badness returned by [`MeshOptimize3d::update_badness`] is summed in
//! element order here, while upstream's parallel sum depends on the thread
//! split; upstream only uses the count of bad elements.

use netgen_gprim::fxhash::FxHashMap as HashMap;
use std::collections::BTreeSet;

use netgen_gprim::geomtest3d::min_dist_ll2;
use netgen_gprim::point::center2;
use netgen_gprim::Point3;
use netgen_mesh::{
    Element, Element2d, ElementIndex, ElementType, Mesh, MeshPoint, PointIndex, PointType, VolumeRegionIndex,
};

use crate::findip::find_inner_point;
use crate::meshtool::{calc_bad, calc_tet_badness, wrong_orientation, wrong_orientation_pts};
use crate::opti::{bfgs, MinFunction, OptiParameters};
use crate::params::MeshingParameters;
use crate::smoothing3::PointFunction1;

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

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

const TETEDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];

/// Badness of tet `elem` with the points `pi1` and `pi2` moved to `pnew`;
/// 0 for other element types (`CalcBadReplacePoints`).
fn calc_bad_replace_points(
    points: &[MeshPoint],
    mp: &MeshingParameters,
    elem: &Element,
    h: f64,
    pi1: PointIndex,
    pi2: PointIndex,
    pnew: &Point3,
) -> f64 {
    if elem.typ() != ElementType::Tet {
        return 0.0;
    }
    let p: [Point3; 4] =
        std::array::from_fn(|i| if elem[i] == pi1 || elem[i] == pi2 { *pnew } else { *points[pidx(elem[i])].point() });
    calc_tet_badness(&p[0], &p[1], &p[2], &p[3], h, mp)
}

/// Splits `old` by cutting its edge `pi0 pi1` at `pinew`: a tet into two
/// tets, a pyramid into a pyramid and two tets (`SplitElement`).
fn split_element(mut old: Element, pi0: PointIndex, pi1: PointIndex, pinew: PointIndex) -> Vec<Element> {
    let mut new_elements = Vec::new();
    let np = old.np();
    old.touch();
    if np == 4 {
        let mut newel0 = old;
        let mut newel1 = old;
        for i in 0..4 {
            if newel0[i] == pi0 {
                newel0[i] = pinew;
            }
            if newel1[i] == pi1 {
                newel1[i] = pinew;
            }
        }
        new_elements.push(newel0);
        new_elements.push(newel1);
    } else if np == 5 {
        let mut new_pyramid = old;
        new_pyramid[4] = pinew;
        new_elements.push(new_pyramid);

        let pibase = if pi0 == old[4] { pi1 } else { pi0 };
        let pitop = if pi0 == old[4] { pi0 } else { pi1 };
        let mut new_tet0 = old;
        let mut new_tet1 = old;
        new_tet0.set_typ(ElementType::Tet).unwrap_or_else(|_| unreachable!());
        new_tet1.set_typ(ElementType::Tet).unwrap_or_else(|_| unreachable!());
        let mut pibase_index = 0;
        for i in 0..4 {
            if old[i] == pibase {
                pibase_index = i;
            }
        }
        new_tet0[0] = old[(pibase_index + 1) % 4];
        new_tet0[1] = old[(pibase_index + 2) % 4];
        new_tet0[2] = pinew;
        new_tet0[3] = pitop;
        new_elements.push(new_tet0);
        new_tet1[0] = old[(pibase_index + 2) % 4];
        new_tet1[1] = old[(pibase_index + 3) % 4];
        new_tet1[2] = pinew;
        new_tet1[3] = pitop;
        new_elements.push(new_tet1);
    }
    new_elements
}

/// Summed badness of the elements [`split_element`] would create, with the
/// new point at `pnew` (`SplitElementBadness`). Quirk kept from upstream: for
/// a pyramid the remaining pyramid counts 0.
fn split_element_badness(
    points: &[MeshPoint],
    mp: &MeshingParameters,
    old: &Element,
    pi0: PointIndex,
    pi1: PointIndex,
    pnew: &Point3,
) -> f64 {
    let mut badness = 0.0;
    let np = old.np();
    let dummy = PointIndex::INVALID;
    let pt = |pi: PointIndex| *points[pidx(pi)].point();
    if np == 4 {
        badness += calc_bad_replace_points(points, mp, old, 0.0, pi0, dummy, pnew);
        badness += calc_bad_replace_points(points, mp, old, 0.0, pi1, dummy, pnew);
    } else if np == 5 {
        let pibase = if pi0 == old[4] { pi1 } else { pi0 };
        let pitop = if pi0 == old[4] { pi0 } else { pi1 };
        badness += calc_bad_replace_points(points, mp, old, 0.0, pitop, dummy, pnew);
        let mut pibase_index = 0;
        for i in 0..4 {
            if old[i] == pibase {
                pibase_index = i;
            }
        }
        let p0 = pt(old[(pibase_index + 1) % 4]);
        let p1 = pt(old[(pibase_index + 2) % 4]);
        badness += calc_tet_badness(&p0, &p1, pnew, &pt(pitop), 0.0, mp);
        let p0 = pt(old[(pibase_index + 2) % 4]);
        let p1 = pt(old[(pibase_index + 3) % 4]);
        badness += calc_tet_badness(&p0, &p1, pnew, &pt(pitop), 0.0, mp);
    }
    badness
}

/// Sorts improvement candidates by gain, ties by candidate.
fn sort_candidates<T: Ord>(c: &mut [(f64, T)]) {
    c.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or_else(|| unreachable!()).then(a.1.cmp(&b.1)));
}

/// The edges of the free elements, each once: per point (in point order)
/// the sorted edges starting there (`BuildEdgeList` with `AppendEdges`).
/// Fixed elements contribute nothing; non-tets contribute the edges of their
/// The points of face `face` of a tet as `SwapImprove2` numbers them: the
/// three face points, then the opposite one.
fn swap2_face(el: &Element, face: usize) -> [PointIndex; 4] {
    match face {
        0 => [el[0], el[1], el[2], el[3]],
        1 => [el[0], el[3], el[1], el[2]],
        2 => [el[0], el[2], el[3], el[1]],
        _ => [el[1], el[3], el[2], el[0]],
    }
}

/// No other tet has the face.
const NO_PARTNER: u32 = u32::MAX;
/// More than one other tet has the face.
const MANY_PARTNERS: u32 = u32::MAX - 1;

/// For every face of every tet in `elementsonnode` (entry `4 * element +
/// face`, faces as in [`swap2_face`]), the one other tet there with the same
/// three points, or [`NO_PARTNER`] / [`MANY_PARTNERS`]. One pass with a local
/// sort per point (each face is found at its smallest point), instead of
/// scanning all tets at a point for every face. `None` if some tet repeats a
/// point: then "the same three points" isn't what `SwapImprove2` tests.
fn face_partners(mesh: &Mesh, elementsonnode: &[Vec<ElementIndex>]) -> Option<Vec<u32>> {
    let els = mesh.volume_elements();
    if els.len() >= (MANY_PARTNERS / 4) as usize {
        return None;
    }
    let mut partners = vec![NO_PARTNER; 4 * els.len()];
    let mut local: Vec<([PointIndex; 2], u32)> = Vec::new();
    for (p, row) in elementsonnode.iter().enumerate() {
        let pi = PointIndex::from_usize(p);
        local.clear();
        for &ei in row {
            let el = &els[eidx(ei)];
            if el.typ() != ElementType::Tet {
                continue;
            }
            if (0..4).any(|i| (0..i).any(|j| el[i] == el[j])) {
                return None;
            }
            for face in 0..4 {
                let [a, b, c, _] = swap2_face(el, face);
                let mut f = [a, b, c];
                f.sort_unstable();
                if f[0] == pi {
                    local.push(([f[1], f[2]], (4 * eidx(ei) + face) as u32));
                }
            }
        }
        local.sort_unstable();
        let mut i = 0;
        while i < local.len() {
            let k = i + local[i..].iter().take_while(|e| e.0 == local[i].0).count();
            match k - i {
                1 => {}
                2 => {
                    partners[local[i].1 as usize] = local[i + 1].1 / 4;
                    partners[local[i + 1].1 as usize] = local[i].1 / 4;
                }
                _ => {
                    for e in &local[i..k] {
                        partners[e.1 as usize] = MANY_PARTNERS;
                    }
                }
            }
            i = k;
        }
    }
    Some(partners)
}

/// first four points, like upstream.
pub fn build_edge_list(mesh: &Mesh, elementsonnode: &[Vec<ElementIndex>]) -> Vec<(PointIndex, PointIndex)> {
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
        // all pairs start with `pi`, and equal pairs are merged, so the
        // unstable sort gives upstream's order
        local.sort_unstable_by_key(|&(_, b)| b);
        local.dedup();
        edges.extend_from_slice(&local);
    }
    edges
}

/// The edges of [`build_edge_list`] in its order that some illegal live tet
/// has: with goal [`OptimizeGoal::Legal`] every other edge is rejected
/// before it is looked at (no illegal tet around it), so the candidates
/// and their order stay the same. Caches the legality of every tet, which
/// those checks read.
fn illegal_edge_list(mesh: &mut Mesh, elementsonnode: &[Vec<ElementIndex>]) -> Vec<(PointIndex, PointIndex)> {
    let mut wanted: Vec<(PointIndex, PointIndex)> = Vec::new();
    for i in 0..mesh.volume_elements().len() {
        let el = mesh.volume_elements()[i];
        if el.is_deleted() || el.typ() != ElementType::Tet {
            continue;
        }
        if !mesh.legal_tet_at(ElementIndex::from_usize(i)) {
            for e in TETEDGES {
                let (a, b) = (el[e[0]], el[e[1]]);
                wanted.push(if b < a { (b, a) } else { (a, b) });
            }
        }
    }
    wanted.sort();
    wanted.dedup();
    let mut edges = Vec::new();
    let mut local: Vec<(PointIndex, PointIndex)> = Vec::new();
    let mut k = 0;
    while k < wanted.len() {
        let pi = wanted[k].0;
        let end = k + wanted[k..].iter().take_while(|e| e.0 == pi).count();
        local.clear();
        for &ei in &elementsonnode[pidx(pi)] {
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
        edges.extend(local.iter().filter(|e| wanted[k..end].binary_search(e).is_ok()));
        k = end;
    }
    edges
}

/// What the edge and face steps of [`MeshOptimize3d`] do to the mesh besides
/// reading it: the legality and boundary queries, which cache, and the
/// changes of an applied step.
pub trait OptMesh: std::ops::Deref<Target = Mesh> {
    /// [`Mesh::legal_tet`].
    fn legal_tet(&mut self, el: &mut Element) -> bool;
    /// [`Mesh::legal_tet_at`].
    fn legal_tet_at(&mut self, ei: ElementIndex) -> bool;
    /// [`Mesh::boundary_edge`].
    fn boundary_edge(&mut self, pi1: PointIndex, pi2: PointIndex) -> bool;
    /// [`Mesh::volume_element_mut`].
    fn volume_element_mut(&mut self, ei: ElementIndex) -> Option<&mut Element>;
    /// [`Mesh::add_volume_element`].
    fn add_volume_element(&mut self, el: Element) -> ElementIndex;
    /// [`Mesh::add_point`].
    fn add_point(&mut self, p: Point3) -> PointIndex;
    /// [`Mesh::points_mut`].
    fn points_mut(&mut self) -> &mut [MeshPoint];
}

impl OptMesh for &mut Mesh {
    fn legal_tet(&mut self, el: &mut Element) -> bool {
        Mesh::legal_tet(self, el)
    }
    fn legal_tet_at(&mut self, ei: ElementIndex) -> bool {
        Mesh::legal_tet_at(self, ei)
    }
    fn boundary_edge(&mut self, pi1: PointIndex, pi2: PointIndex) -> bool {
        Mesh::boundary_edge(self, pi1, pi2)
    }
    fn volume_element_mut(&mut self, ei: ElementIndex) -> Option<&mut Element> {
        Mesh::volume_element_mut(self, ei)
    }
    fn add_volume_element(&mut self, el: Element) -> ElementIndex {
        Mesh::add_volume_element(self, el)
    }
    fn add_point(&mut self, p: Point3) -> PointIndex {
        Mesh::add_point(self, p)
    }
    fn points_mut(&mut self) -> &mut [MeshPoint] {
        Mesh::points_mut(self)
    }
}

/// The mesh as a check pass sees it: queries answer without caching (the
/// answers don't depend on when they are asked: no point moves and the
/// boundary stays during a pass), and nothing may change it.
struct MeshView<'m>(&'m Mesh);

impl std::ops::Deref for MeshView<'_> {
    type Target = Mesh;
    fn deref(&self) -> &Mesh {
        self.0
    }
}

impl OptMesh for MeshView<'_> {
    fn legal_tet(&mut self, el: &mut Element) -> bool {
        // like `Mesh::legal_tet`: the element is the caller's copy
        let legal = self.0.legal_tet_cached_or_computed(el);
        el.set_illegal(!legal);
        legal
    }
    fn legal_tet_at(&mut self, ei: ElementIndex) -> bool {
        self.0.legal_tet_cached_or_computed(&self.0.volume_elements()[eidx(ei)])
    }
    fn boundary_edge(&mut self, pi1: PointIndex, pi2: PointIndex) -> bool {
        self.0.boundary_edge_built(pi1, pi2).expect("boundary edges not built")
    }
    fn volume_element_mut(&mut self, _: ElementIndex) -> Option<&mut Element> {
        unreachable!("a check pass changes no element")
    }
    fn add_volume_element(&mut self, _: Element) -> ElementIndex {
        unreachable!("a check pass adds no element")
    }
    fn add_point(&mut self, _: Point3) -> PointIndex {
        unreachable!("a check pass adds no point")
    }
    fn points_mut(&mut self) -> &mut [MeshPoint] {
        unreachable!("a check pass moves no point")
    }
}

/// The volume optimizer (`MeshOptimize3d`). `M` is how it holds the mesh:
/// `&mut Mesh` normally, a read-only view for the check passes that run on
/// several threads.
pub struct MeshOptimize3d<'a, M = &'a mut Mesh> {
    mesh: M,
    mp: &'a MeshingParameters,
    goal: OptimizeGoal,
    min_badness: f64,
    /// element badness during a pass; NaN = not computed
    badness: Vec<f32>,
    /// reused by `combine_improve_edge`, which runs for every edge
    combine_bufs: CombineBufs,
}

/// The lists `combine_improve_edge` builds for one edge, kept between calls
/// so they are allocated once.
#[derive(Default)]
struct CombineBufs {
    one: Vec<ElementIndex>,
    both: Vec<ElementIndex>,
    bad: Vec<f64>,
}

impl<'a> MeshOptimize3d<'a, &'a mut Mesh> {
    /// The check pass of a step: `eval(optimizer, scratch, i, out)` for every
    /// `i < n`, on a read-only optimizer, pushing candidates to `out`; the
    /// candidates in order of `i`. Upstream runs it in parallel as well. The
    /// optimizers see the mesh through a [`MeshView`] and each has its own
    /// copy of the badness cache; nothing they cache would differ from what
    /// a sequential pass caches, so the candidates are the same. Contiguous
    /// chunks on scoped threads where there are any (not on wasm32).
    fn check_pass<S, T>(
        &mut self,
        n: usize,
        scratch: S,
        eval: impl Fn(&mut MeshOptimize3d<'_, MeshView<'_>>, &mut S, usize, &mut Vec<(f64, T)>) + Sync,
    ) -> Vec<(f64, T)>
    where
        S: Clone + Send,
        T: Send,
    {
        self.ensure_badness_size();
        let (mesh, mp, goal, min_badness, badness) = (&*self.mesh, self.mp, self.goal, self.min_badness, &self.badness);
        let run = |range: std::ops::Range<usize>, mut scratch: S| {
            let mut opt = MeshOptimize3d {
                mesh: MeshView(mesh),
                mp,
                goal,
                min_badness,
                badness: badness.clone(),
                combine_bufs: CombineBufs::default(),
            };
            let mut out = Vec::new();
            for i in range {
                eval(&mut opt, &mut scratch, i, &mut out);
            }
            out
        };
        #[cfg(not(target_arch = "wasm32"))]
        {
            let threads = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
            if threads > 1 && n >= 1024 {
                let chunk = n.div_ceil(threads);
                return std::thread::scope(|scope| {
                    let run = &run;
                    let handles: Vec<_> = (0..n)
                        .step_by(chunk)
                        .map(|lo| {
                            let scratch = scratch.clone();
                            scope.spawn(move || run(lo..(lo + chunk).min(n), scratch))
                        })
                        .collect();
                    handles.into_iter().flat_map(|h| h.join().expect("check pass thread panicked")).collect()
                });
            }
        }
        run(0..n, scratch)
    }

    /// An optimizer for `mesh` (`MeshOptimize3d(mesh, mp, goal)`).
    pub fn new(mesh: &'a mut Mesh, mp: &'a MeshingParameters, goal: OptimizeGoal) -> Self {
        Self { mesh, mp, goal, min_badness: 0.0, badness: Vec::new(), combine_bufs: CombineBufs::default() }
    }

    /// The mesh.
    pub fn mesh(&mut self) -> &mut Mesh {
        self.mesh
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

        let mut faces: HashMap<[PointIndex; 3], i32> = HashMap::default();
        if self.goal == OptimizeGoal::Conform {
            for (i, hel) in self.mesh.open_elements().iter().enumerate() {
                faces.insert(sorted3([hel[0], hel[1], hel[2]]), i as i32 + 1);
            }
        }

        let edges = if self.goal == OptimizeGoal::Legal {
            illegal_edge_list(self.mesh, &elementsonnode)
        } else {
            build_edge_list(self.mesh, &elementsonnode)
        };
        self.update_badness();
        let num_elements_before = self.mesh.volume_elements().len();

        let mut candidates = self.check_pass(edges.len(), (), |o, (), i, out| {
            let (pi0, pi1) = edges[i];
            let d = o.swap_improve_edge(working_elements, &elementsonnode, &faces, pi0, pi1, true);
            if d < 0.0 {
                out.push((d, i));
            }
        });
        sort_candidates(&mut candidates);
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

    /// Edge collapsing over the whole mesh (`CombineImprove`); ends with
    /// `Compress` and `MarkIllegalElements`.
    pub fn combine_improve(&mut self) {
        self.mesh.build_boundary_edges(false);
        let np = self.mesh.points().len();
        let mut is_point_removed = vec![false; np];
        self.update_badness();
        let elementsonnode = self.mesh.point_to_element_table(None, self.mp.only3d_domain_nr);
        let edges = build_edge_list(self.mesh, &elementsonnode);

        let mut candidates = self.check_pass(edges.len(), vec![false; np], |o, removed, i, out| {
            let (p0, p1) = edges[i];
            let d = o.combine_improve_edge(&elementsonnode, p0, p1, removed, true);
            if d < 0.0 {
                out.push((d, i));
            }
        });
        sort_candidates(&mut candidates);
        for &(_, i) in &candidates {
            let (p0, p1) = edges[i];
            self.combine_improve_edge(&elementsonnode, p0, p1, &mut is_point_removed, false);
        }
        self.compress_mesh();
        self.mesh.mark_illegal_elements(0);
    }

    /// Edge splitting over the whole mesh (`SplitImprove`); ends with
    /// `Compress` (which drops the placeholder point again).
    pub fn split_improve(&mut self) {
        let badmax = 0.0;
        let elementsonnode = self.mesh.point_to_element_table(None, self.mp.only3d_domain_nr);
        self.mesh.build_boundary_edges(false);
        self.update_badness();
        let edges = if self.goal == OptimizeGoal::Legal {
            illegal_edge_list(self.mesh, &elementsonnode)
        } else {
            build_edge_list(self.mesh, &elementsonnode)
        };
        let ptmp = self.mesh.add_point(Point3::new(0.0, 0.0, 0.0));

        let mut candidates = self.check_pass(edges.len(), Vec::new(), |o, locfaces, i, out| {
            let (p0, p1) = edges[i];
            let d = o.split_improve_edge(&elementsonnode, locfaces, badmax, p0, p1, ptmp, true);
            if d < 0.0 {
                out.push((d, i));
            }
        });
        let mut locfaces = Vec::new();
        sort_candidates(&mut candidates);
        for &(_, i) in &candidates {
            let (p0, p1) = edges[i];
            self.split_improve_edge(&elementsonnode, &mut locfaces, badmax, p0, p1, ptmp, false);
        }
        self.compress_mesh();
        if self.goal == OptimizeGoal::Quality {
            for i in 0..self.mesh.volume_elements().len() {
                self.mesh.legal_tet_at(ElementIndex::from_usize(i));
            }
        }
    }

    /// 2 -> 3 face swapping over the whole mesh (`SwapImprove2`); ends with
    /// `Compress`.
    pub fn swap_improve2(&mut self, conform_segments: bool) {
        if !conform_segments && self.goal == OptimizeGoal::Conform {
            return;
        }
        self.mesh.build_boundary_edges(false);
        let np = self.mesh.points().len();
        let elementsonnode = self.mesh.point_to_element_table(None, self.mp.only3d_domain_nr);
        let partners = face_partners(self.mesh, &elementsonnode);
        let partners = partners.as_deref();
        let mut belementsonnode: Vec<Vec<usize>> = vec![Vec::new(); np];
        for (sei, sel) in self.mesh.surface_elements().iter().enumerate() {
            for j in 0..3 {
                belementsonnode[pidx(sel[j])].push(sei);
            }
        }
        self.update_badness();

        let ne = self.mesh.volume_elements().len();
        let mut candidates = self.check_pass(ne, (), |o, (), i, out| {
            let eli1 = ElementIndex::from_usize(i);
            let el = &o.mesh.volume_elements()[i];
            if el.flags.fixed || el.typ() != ElementType::Tet {
                return;
            }
            let idx = el.index().nr1();
            if o.goal == OptimizeGoal::Legal && o.mesh.legal_tet_at(eli1) {
                return;
            }
            let dom = o.mp.only3d_domain_nr;
            if dom != 0 && dom != idx {
                return;
            }
            for j in 0..4 {
                let d =
                    o.swap_improve2_face(eli1, j, &elementsonnode, &belementsonnode, partners, conform_segments, true);
                if d < 0.0 {
                    out.push((d, (eli1, j)));
                }
            }
        });
        sort_candidates(&mut candidates);
        for &(_, (eli, j)) in &candidates {
            if self.mesh.volume_elements()[eidx(eli)].is_deleted() {
                continue;
            }
            self.swap_improve2_face(eli, j, &elementsonnode, &belementsonnode, partners, conform_segments, false);
        }
        self.compress_mesh();
    }

    /// Removes a very flat tet whose two opposite edges nearly cross by
    /// splitting both edges at a common new point (`SplitImprove2Element`).
    fn split_improve2_element(
        &mut self,
        ei: ElementIndex,
        elements_of_point: &[Vec<ElementIndex>],
        check_only: bool,
    ) -> f64 {
        let el = self.mesh.volume_elements()[eidx(ei)];
        if el.typ() != ElementType::Tet {
            return 0.0;
        }
        if self.get_badness(ei) < 100.0 {
            return 0.0;
        }
        let pt = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();

        let mut minedge: i32 = -1;
        let mut mindist = 1e99;
        let mut minlam0 = 0.0;
        let mut minlam1 = 0.0;
        for i in 0..3 {
            let pi0 = el[TETEDGES[i][0]];
            let pi1 = el[TETEDGES[i][1]];
            let pi2 = el[TETEDGES[5 - i][0]];
            let pi3 = el[TETEDGES[5 - i][1]];
            let (dist, lam0, lam1) =
                min_dist_ll2(&pt(self.mesh, pi0), &pt(self.mesh, pi1), &pt(self.mesh, pi2), &pt(self.mesh, pi3));
            if dist < mindist {
                mindist = dist;
                minedge = i as i32;
                minlam0 = lam0;
                minlam1 = lam1;
            }
        }
        if minedge == -1 {
            return 0.0;
        }
        let me = minedge as usize;
        let pi0 = el[TETEDGES[me][0]];
        let pi1 = el[TETEDGES[me][1]];
        let pi2 = el[TETEDGES[5 - me][0]];
        let pi3 = el[TETEDGES[5 - me][1]];
        if self.mesh.boundary_edge(pi0, pi1) || self.mesh.boundary_edge(pi2, pi3) {
            return 0.0;
        }

        // Quirk kept from upstream: the parameters of edge `minedge` are
        // applied to the edges 0-1 and 2-3 of the element.
        let p: [Point3; 4] = std::array::from_fn(|i| pt(self.mesh, el[i]));
        let center = center2(&(p[0] + (p[1] - p[0]) * minlam0), &(p[2] + (p[3] - p[2]) * minlam1));

        let mut has_both_points0: Vec<ElementIndex> = Vec::new();
        let mut has_both_points1: Vec<ElementIndex> = Vec::new();
        for (row, other, list) in [(pi0, pi1, &mut has_both_points0), (pi2, pi3, &mut has_both_points1)] {
            for &e in &elements_of_point[pidx(row)] {
                let elem = &self.mesh.volume_elements()[eidx(e)];
                if elem.is_deleted() {
                    return 0.0;
                }
                if e == ei {
                    continue;
                }
                if elem.typ() != ElementType::Tet {
                    return 0.0;
                }
                if (elem.pnums()[..4].contains(&other) || (elem.np() == 5 && elem[4] == other)) && !list.contains(&e) {
                    list.push(e);
                }
            }
        }

        let mut badness_before = f64::from(self.get_badness(ei));
        let mut badness_after = 0.0;
        for (list, a, b) in [(&has_both_points0, pi0, pi1), (&has_both_points1, pi2, pi3)] {
            for &e in list {
                let elem = self.mesh.volume_elements()[eidx(e)];
                if elem.typ() != ElementType::Tet {
                    return 0.0;
                }
                badness_before += f64::from(self.get_badness(e));
                badness_after += split_element_badness(self.mesh.points(), self.mp, &elem, a, b, &center);
            }
        }
        if check_only {
            return badness_after - badness_before;
        }
        if badness_after < badness_before {
            let pinew = self.mesh.add_point(center);
            let o = self.mesh.volume_element_mut(ei).unwrap_or_else(|| unreachable!());
            o.touch();
            o.delete();
            for (list, a, b) in [(&has_both_points0, pi0, pi1), (&has_both_points1, pi2, pi3)] {
                for &e in list {
                    let old = self.mesh.volume_elements()[eidx(e)];
                    for nel in split_element(old, a, b, pinew) {
                        self.mesh.add_volume_element(nel);
                    }
                    self.mesh.volume_element_mut(e).unwrap_or_else(|| unreachable!()).delete();
                }
            }
        }
        badness_after - badness_before
    }

    /// Splits very flat tets over the whole mesh (`SplitImprove2`); ends
    /// with `Compress` if anything changed.
    pub fn split_improve2(&mut self) {
        let ne = self.mesh.volume_elements().len();
        let elements_of_point = self.mesh.point_to_element_table(None, self.mp.only3d_domain_nr);
        self.update_badness();
        self.mesh.build_boundary_edges(false);

        let mut candidates: Vec<(f64, ElementIndex)> = Vec::new();
        for i in 0..ne {
            let ei = ElementIndex::from_usize(i);
            let dom = self.mp.only3d_domain_nr;
            if dom != 0 && dom != self.mesh.volume_elements()[i].index().nr1() {
                continue;
            }
            let d = self.split_improve2_element(ei, &elements_of_point, true);
            if d < 0.0 {
                candidates.push((d, ei));
            }
        }
        sort_candidates(&mut candidates);
        let mut cnt = 0;
        for &(_, ei) in &candidates {
            if self.split_improve2_element(ei, &elements_of_point, false) < 0.0 {
                cnt += 1;
            }
        }
        if cnt > 0 {
            self.compress_mesh();
        }
    }

    /// Smooths the inner points (`ImproveMesh`).
    pub fn improve_mesh(&mut self) {
        crate::smoothing3::improve_mesh(self.mesh, self.mp, self.goal);
    }
}

impl<M: OptMesh> MeshOptimize3d<'_, M> {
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

    fn set_badness(&mut self, ei: ElementIndex, bad: f32) {
        self.ensure_badness_size();
        self.badness[eidx(ei)] = bad;
    }

    fn invalidate_badness(&mut self, ei: ElementIndex) {
        if let Some(b) = self.badness.get_mut(eidx(ei)) {
            *b = f32::NAN;
        }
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
            let elem = vol(&self.mesh, hasbothpoints[0]);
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
                let elemk = vol(&self.mesh, hasbothpoints[k]);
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
            let elem1 = vol(&self.mesh, hasbothpoints[0]);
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
                let elem = vol(&self.mesh, hasbothpoints[k]);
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
                let elem = vol(&self.mesh, hasbothpoints[k]);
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
            let elem = vol(&self.mesh, hasbothpoints[0]);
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
                        let nel = vol(&self.mesh, hasbothpoints[k]);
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

            // The ring of tets around the edge is not closed (only possible
            // next to open faces): upstream then reads `points[INVALID]` out
            // of bounds, which is undefined behaviour; the port leaves the
            // edge alone.
            if suroundpts.iter().any(|p| !p.is_valid()) {
                return 0.0;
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

    /// Tries to collapse the edge `pi0 pi1` (the larger index must be an
    /// inner point): moves it into the other point, or both to their center
    /// if both are inner. Returns the change of the mean badness of the
    /// affected tets (`CombineImproveEdge`).
    pub fn combine_improve_edge(
        &mut self,
        elements_of_point: &[Vec<ElementIndex>],
        pi0: PointIndex,
        pi1: PointIndex,
        is_point_removed: &mut [bool],
        check_only: bool,
    ) -> f64 {
        let mut bufs = std::mem::take(&mut self.combine_bufs);
        let d = self.combine_improve_edge_with(&mut bufs, elements_of_point, pi0, pi1, is_point_removed, check_only);
        self.combine_bufs = bufs;
        d
    }

    fn combine_improve_edge_with(
        &mut self,
        bufs: &mut CombineBufs,
        elements_of_point: &[Vec<ElementIndex>],
        pi0: PointIndex,
        pi1: PointIndex,
        is_point_removed: &mut [bool],
        check_only: bool,
    ) -> f64 {
        let (mut pi0, mut pi1) = (pi0, pi1);
        if pi1 < pi0 {
            std::mem::swap(&mut pi0, &mut pi1);
        }
        if is_point_removed[pidx(pi0)] || is_point_removed[pidx(pi1)] {
            return 0.0;
        }
        let p0 = self.mesh.points()[pidx(pi0)];
        let p1 = self.mesh.points()[pidx(pi1)];
        if p1.typ() != PointType::Inner {
            return 0.0;
        }

        let CombineBufs { one: has_one_point, both: has_both_points, bad: one_point_badness } = bufs;
        has_one_point.clear();
        has_both_points.clear();
        one_point_badness.clear();
        // Upstream skips tets already in the lists with a linear search. The
        // rows are sorted, so a tet repeats only right after itself; and every
        // tet in the row of a point not yet removed still has that point (a
        // collapse only replaces the removed one), so a tet from `pi1`'s row
        // without `pi0` is never in `pi0`'s row.
        let mut prev = None;
        for &ei in &elements_of_point[pidx(pi0)] {
            let elem = &self.mesh.volume_elements()[eidx(ei)];
            if elem.is_deleted() || elem.typ() != ElementType::Tet {
                return 0.0;
            }
            if prev == Some(ei) {
                continue;
            }
            prev = Some(ei);
            if elem.pnums()[..4].contains(&pi1) {
                has_both_points.push(ei);
            } else {
                has_one_point.push(ei);
            }
        }
        let mut prev = None;
        for &ei in &elements_of_point[pidx(pi1)] {
            let elem = &self.mesh.volume_elements()[eidx(ei)];
            if elem.is_deleted() || elem.typ() != ElementType::Tet {
                return 0.0;
            }
            if prev == Some(ei) {
                continue;
            }
            prev = Some(ei);
            if !elem.pnums()[..4].contains(&pi0) {
                has_one_point.push(ei);
            }
        }

        let mut badness_old = 0.0;
        for i in 0..has_one_point.len() {
            badness_old += f64::from(self.get_badness(has_one_point[i]));
        }
        for i in 0..has_both_points.len() {
            badness_old += f64::from(self.get_badness(has_both_points[i]));
        }

        if self.goal == OptimizeGoal::Conform && p0.typ() <= PointType::Edge {
            let mut edges_before = BTreeSet::new();
            let mut edges_after = BTreeSet::new();
            for &ei in has_one_point.iter() {
                let el = self.mesh.volume_elements()[eidx(ei)];
                for e in TETEDGES {
                    let (e0, e1) = (el[e[0]], el[e[1]]);
                    if e0 == pi0 || e1 == pi0 {
                        edges_before.insert(if e0 == pi0 { e1 } else { e0 });
                    }
                    if e0 == pi1 || e1 == pi1 {
                        edges_after.insert(if e0 == pi1 { e1 } else { e0 });
                    }
                }
            }
            for new_edge in edges_after {
                if !edges_before.contains(&new_edge)
                    && self.mesh.points()[pidx(new_edge)].typ() <= PointType::Edge
                    && self.mesh.boundary_edge(new_edge, pi0)
                {
                    badness_old += self.legal_penalty();
                }
            }
        }

        let mut pnew = p0;
        if p0.typ() == PointType::Inner {
            // assigning a Point<3> to a MeshPoint goes through its converting
            // constructor
            pnew = MeshPoint::new(center2(p0.point(), p1.point()), 1, PointType::Inner);
        }

        let mut badness_new = 0.0;
        for &ei in has_one_point.iter() {
            let elem = &self.mesh.volume_elements()[eidx(ei)];
            let badness = calc_bad_replace_points(self.mesh.points(), self.mp, elem, 0.0, pi0, pi1, pnew.point());
            badness_new += badness;
            one_point_badness.push(badness);
        }

        if p0.typ() != PointType::Inner {
            for &ei in has_one_point.iter() {
                let mut elem = self.mesh.volume_elements()[eidx(ei)];
                for l in 0..4 {
                    if elem[l] == pi1 {
                        elem[l] = pi0;
                        break;
                    }
                }
                elem.touch();
                if !self.mesh.legal_tet(&mut elem) {
                    badness_new += self.legal_penalty();
                }
            }
        }

        let d_badness = badness_new / has_one_point.len() as f64
            - badness_old / (has_one_point.len() + has_both_points.len()) as f64;

        if d_badness < 0.0 && !check_only {
            is_point_removed[pidx(pi1)] = true;
            self.mesh.points_mut()[pidx(pi0)] = pnew;
            for &ei in &elements_of_point[pidx(pi1)] {
                let elem = self.mesh.volume_element_mut(ei).unwrap_or_else(|| unreachable!());
                if elem.is_deleted() {
                    continue;
                }
                for l in 0..elem.np() {
                    if elem[l] == pi1 {
                        elem[l] = pi0;
                    }
                }
                elem.touch();
                self.invalidate_badness(ei);
                self.mesh.legal_tet_at(ei);
            }
            for i in 0..has_one_point.len() {
                self.set_badness(has_one_point[i], one_point_badness[i] as f32);
            }
            for &ei in has_both_points.iter() {
                let el = self.mesh.volume_element_mut(ei).unwrap_or_else(|| unreachable!());
                el.touch();
                el.delete();
            }
        }
        d_badness
    }

    /// Tries to split the edge `pi1 pi2` at an optimized new point; the
    /// placeholder point `ptmp` stands for the new point in the legality
    /// checks (`SplitImproveEdge`).
    #[allow(clippy::too_many_arguments)]
    fn split_improve_edge(
        &mut self,
        elementsonnode: &[Vec<ElementIndex>],
        locfaces: &mut Vec<[PointIndex; 3]>,
        badmax: f64,
        pi1: PointIndex,
        pi2: PointIndex,
        ptmp: PointIndex,
        check_only: bool,
    ) -> f64 {
        if self.mesh.boundary_edge(pi1, pi2) {
            return 0.0;
        }
        let mut hasbothpoints: Vec<ElementIndex> = Vec::new();
        for &ei in &elementsonnode[pidx(pi1)] {
            let el = &self.mesh.volume_elements()[eidx(ei)];
            if el.is_deleted() {
                return 0.0;
            }
            let has1 = el.pnums().contains(&pi1);
            let has2 = el.pnums().contains(&pi2);
            if el.typ() != ElementType::Tet {
                if has1 && has2 {
                    return 0.0;
                }
                continue;
            }
            if has1 && has2 && !hasbothpoints.contains(&ei) {
                hasbothpoints.push(ei);
            }
        }
        let dom = self.mp.only3d_domain_nr;
        if dom != 0 {
            for &ei in &hasbothpoints {
                if dom != self.mesh.volume_elements()[eidx(ei)].index().nr1() {
                    return 0.0;
                }
            }
        }
        if !self.needs_optimization(&hasbothpoints) {
            return 0.0;
        }

        let mut bad1 = 0.0;
        let mut bad1_max: f64 = 0.0;
        for i in 0..hasbothpoints.len() {
            let bad = f64::from(self.get_badness(hasbothpoints[i]));
            bad1 += bad;
            bad1_max = if bad1_max < bad { bad } else { bad1_max };
        }
        if bad1_max < 100.0 {
            return 0.0;
        }

        let p1 = *self.mesh.points()[pidx(pi1)].point();
        let p2 = *self.mesh.points()[pidx(pi2)].point();

        locfaces.clear();
        for &ei in &hasbothpoints {
            let el = &self.mesh.volume_elements()[eidx(ei)];
            for l in 0..4 {
                if el[l] == pi1 || el[l] == pi2 {
                    let mut face = Element2d::default();
                    el.get_face(l + 1, &mut face);
                    locfaces.push([face[0], face[1], face[2]]);
                }
            }
        }

        let par = OptiParameters { maxit_linsearch: 50, maxit_bfgs: 20, ..OptiParameters::default() };
        let mut pnew = center2(&p1, &p2);
        let mut px = [pnew[0], pnew[1], pnew[2]];
        let bad2 = {
            let pf = PointFunction1 { points: self.mesh.points(), faces: locfaces, mp: self.mp, h: -1.0 };
            if bad1_max > 0.1 * badmax {
                let mut pok = pf.func(&px) < 1e10;
                if !pok {
                    let pt = |pi: PointIndex| *self.mesh.points()[pidx(pi)].point();
                    let faces: Vec<[Point3; 3]> = locfaces.iter().map(|f| [pt(f[0]), pt(f[1]), pt(f[2])]).collect();
                    // the point is set even if the search fails
                    (pok, pnew) = find_inner_point(&faces);
                }
                if pok {
                    px = [pnew[0], pnew[1], pnew[2]];
                    bfgs(&mut px, &pf, &par, 1e-8);
                    pnew = Point3::new(px[0], px[1], px[2]);
                }
            }
            pf.func(&px)
        };

        for &ei in &hasbothpoints {
            let oldel = self.mesh.volume_elements()[eidx(ei)];
            let mut newel1 = oldel;
            let mut newel2 = oldel;
            newel1.touch();
            newel2.touch();
            let mut pel1 = [Point3::default(); 4];
            let mut pel2 = [Point3::default(); 4];
            for l in 0..4 {
                pel1[l] = *self.mesh.points()[pidx(oldel[l])].point();
                pel2[l] = pel1[l];
                if newel1[l] == pi2 {
                    newel1[l] = ptmp;
                    pel1[l] = pnew;
                }
                if newel2[l] == pi1 {
                    newel2[l] = ptmp;
                    pel2[l] = pnew;
                }
            }
            if !self.mesh.legal_tet(&mut newel1) || !self.mesh.legal_tet(&mut newel2) {
                return 0.0;
            }
            if wrong_orientation_pts(&pel1) || wrong_orientation_pts(&pel2) {
                return 0.0;
            }
        }

        if bad2 >= 1e24 {
            return 0.0;
        }
        let d_badness = bad2 - bad1;
        if check_only {
            return d_badness;
        }
        if d_badness < 0.0 {
            let pinew = self.mesh.add_point(pnew);
            for &ei in &hasbothpoints {
                let oldel = self.mesh.volume_elements()[eidx(ei)];
                let mut newel1 = oldel;
                let mut newel2 = oldel;
                newel1.touch();
                newel2.touch();
                for l in 0..4 {
                    if newel1[l] == pi2 {
                        newel1[l] = pinew;
                    }
                    if newel2[l] == pi1 {
                        newel2[l] = pinew;
                    }
                }
                let o = self.mesh.volume_element_mut(ei).unwrap_or_else(|| unreachable!());
                o.touch();
                o.delete();
                self.mesh.add_volume_element(newel1);
                self.mesh.add_volume_element(newel2);
            }
        }
        d_badness
    }

    /// Tries the 2 -> 3 swap of tet `eli1` and its neighbour across face
    /// `face` (`SwapImprove2`).
    fn swap_improve2_face(
        &mut self,
        eli1: ElementIndex,
        face: usize,
        elementsonnode: &[Vec<ElementIndex>],
        belementsonnode: &[Vec<usize>],
        partners: Option<&[u32]>,
        conform_segments: bool,
        check_only: bool,
    ) -> f64 {
        let mut d_badness = 0.0;
        let elem = self.mesh.volume_elements()[eidx(eli1)];
        if elem.is_deleted() {
            return 0.0;
        }
        let mattyp = elem.index().nr1();
        let [pi1, pi2, pi3, pi4] = swap2_face(&elem, face);

        if !conform_segments {
            for &sei in &belementsonnode[pidx(pi1)] {
                let bel = &self.mesh.surface_elements()[sei];
                if (0..3).all(|l| bel[l] == pi1 || bel[l] == pi2 || bel[l] == pi3) {
                    return 0.0;
                }
            }
        }

        // `elementsonnode` holds no deleted tets and the check pass deletes
        // none, so only the apply pass can find one here
        if !check_only {
            for pi in [pi1, pi2, pi3, pi4] {
                for &ei in &elementsonnode[pidx(pi)] {
                    if self.mesh.volume_elements()[eidx(ei)].is_deleted() {
                        return 0.0;
                    }
                }
            }
        }

        let el_of = |a: PointIndex, b: PointIndex, c: PointIndex, d: PointIndex| -> Element {
            let mut el = Element::tet([a, b, c, d]);
            el.set_index(VolumeRegionIndex::from_nr1(mattyp));
            el
        };
        // upstream scans every tet at `pi1` for the first one on the face;
        // `partners` names it directly unless there is none or several
        let one;
        let row: &[ElementIndex] = match partners.map(|p| p[4 * eidx(eli1) + face]) {
            Some(NO_PARTNER) => &[],
            Some(MANY_PARTNERS) | None => &elementsonnode[pidx(pi1)],
            Some(e) => {
                one = [ElementIndex::from_usize(e as usize)];
                &one
            }
        };
        for &eli2 in row {
            if eli1 == eli2 {
                continue;
            }
            let elem2 = &self.mesh.volume_elements()[eidx(eli2)];
            if elem2.typ() != ElementType::Tet {
                continue;
            }
            // upstream asks `NeedsOptimization` first; it only fills caches
            // whose values don't depend on when they are filled, so the
            // cheaper test goes first
            let mut comnodes = 0;
            let mut pi5 = PointIndex::INVALID;
            for l in 0..4 {
                if elem2[l] == pi1 || elem2[l] == pi2 || elem2[l] == pi3 {
                    comnodes += 1;
                } else {
                    pi5 = elem2[l];
                }
            }
            if comnodes != 3 {
                continue;
            }
            if !self.needs_optimization(&[eli1, eli2]) {
                continue;
            }
            // float + float, like upstream
            let mut bad1 = f64::from(self.get_badness(eli1) + self.get_badness(eli2));
            if !self.mesh.legal_tet_at(eli1) || !self.mesh.legal_tet_at(eli2) {
                bad1 += self.legal_penalty();
            }
            if self.mesh.boundary_edge(pi4, pi5) {
                bad1 += self.legal_penalty();
            }
            let mut el31 = el_of(pi1, pi2, pi5, pi4);
            let mut el32 = el_of(pi2, pi3, pi5, pi4);
            let mut el33 = el_of(pi3, pi1, pi5, pi4);
            let pts = self.mesh.points();
            let mut bad2 = calc_bad(pts, &el31, 0.0, self.mp)
                + calc_bad(pts, &el32, 0.0, self.mp)
                + calc_bad(pts, &el33, 0.0, self.mp);
            el31.touch();
            el32.touch();
            el33.touch();
            if !self.mesh.legal_tet(&mut el31) || !self.mesh.legal_tet(&mut el32) || !self.mesh.legal_tet(&mut el33) {
                bad2 += self.legal_penalty();
            }
            d_badness = bad2 - bad1;
            if (bad2 < 1e6 || bad2 < 10.0 * bad1) && self.mesh.boundary_edge(pi4, pi5) {
                d_badness = -1e4;
            }
            if check_only {
                return d_badness;
            }
            if d_badness < 0.0 {
                self.mesh.volume_element_mut(eli1).unwrap_or_else(|| unreachable!()).delete();
                self.mesh.volume_element_mut(eli2).unwrap_or_else(|| unreachable!()).delete();
                self.mesh.add_volume_element(el31);
                self.mesh.add_volume_element(el32);
                self.mesh.add_volume_element(el33);
            }
            return d_badness;
        }
        d_badness
    }
}
