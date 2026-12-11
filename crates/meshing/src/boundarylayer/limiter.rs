//! Automatic reduction of the layer thickness where layers would intersect
//! (`GrowthVectorLimiter` of `boundarylayer_limiter.hpp`): every point gets
//! a limit factor on its growth vector, reduced until the grown segments
//! miss the original surface, the prisms do not intersect themselves or
//! each other, and the grown surface elements do not overlap.

use std::collections::BTreeSet;

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::geom3d::solve_linear_system;
use netgen_gprim::geomtest3d::intersect_triangle_triangle;
use netgen_gprim::{BBox, Point3, Vec3};
use netgen_mesh::{Element2d, PointIndex, SurfaceElementIndex};

use super::{err, pidx, BoundaryLayerError, BoundaryLayerTool};

type Seg = [Point3; 2];
type Trig = [Point3; 3];

/// A segment-plane intersection (`Intersection_`).
#[derive(Clone, Copy, Debug, Default)]
struct Intersection {
    is_intersecting: bool,
    lam0: f64,
}

/// `isIntersectingPlane`: `lam0` such that the intersection is
/// `seg[0] + lam0 (seg[1] - seg[0])`.
fn intersecting_plane(seg: &Seg, trig: &Trig) -> Intersection {
    let t1 = trig[1] - trig[0];
    let t2 = trig[2] - trig[0];
    let n = t1.cross(&t2);
    let v0n = (seg[0] - trig[0]) * n;
    let v1n = (seg[1] - trig[0]) * n;
    let lam0 = -v0n / (v1n - v0n);
    Intersection { is_intersecting: v0n * v1n < 0.0 && lam0 > -1e-8 && lam0 < 1.0 + 1e-8, lam0 }
}

/// `isIntersectingTrig`: the plane intersection, inside the triangle.
fn intersecting_trig(seg: &Seg, trig: &Trig) -> Intersection {
    let mut inter = intersecting_plane(seg, trig);
    if !inter.is_intersecting {
        return inter;
    }
    let p: Vec3 = seg[0] + inter.lam0 * (seg[1] - seg[0]) - trig[0];
    let col1 = trig[1] - trig[0];
    let col2 = trig[2] - trig[0];
    let col3 = col1.cross(&col2);
    let eps = 1e-4;
    match solve_linear_system(&col1, &col2, &col3, &p) {
        Some(bary) if bary[0] >= -eps && bary[1] >= -eps && bary[0] + bary[1] <= 1.0 + eps => {}
        _ => inter.is_intersecting = false,
    }
    inter
}

struct Limiter<'a, 'm> {
    tool: &'a mut BoundaryLayerTool<'m>,
    limits: Vec<f64>,
    map_from: Vec<PointIndex>,
    p2sel: Vec<Vec<usize>>,
    tree: Option<BoxTree<3, SurfaceElementIndex>>,
}

const INTERSECTION_SAFETY: f64 = 0.9;

impl Limiter<'_, '_> {
    fn n_sel(&self) -> usize {
        self.tool.nse + self.tool.new_sels.len()
    }

    fn get(&self, sei: SurfaceElementIndex) -> Element2d {
        let k = sei.idx().expect("element");
        if k < self.tool.nse {
            self.tool.mesh.surface_elements()[k]
        } else {
            self.tool.new_sels[k - self.tool.nse]
        }
    }

    fn limit_ref(&mut self, pi: PointIndex) -> &mut f64 {
        let k = if pi < self.tool.first_new_pi { pidx(pi) } else { pidx(self.map_from[pidx(pi)]) };
        &mut self.limits[k]
    }

    fn get_limit(&self, pi: PointIndex) -> f64 {
        if pi < self.tool.first_new_pi {
            self.limits[pidx(pi)]
        } else {
            self.limits[pidx(self.map_from[pidx(pi)])]
        }
    }

    fn set_limit(&mut self, pi: PointIndex, new_limit: f64) -> bool {
        let l = self.limit_ref(pi);
        if *l <= new_limit {
            return false;
        }
        *l = new_limit;
        true
    }

    fn scale_limit(&mut self, pi: PointIndex, factor: f64) -> bool {
        let l = *self.limit_ref(pi);
        self.set_limit(pi, l * factor)
    }

    fn min_max_limit(&self, sei: SurfaceElementIndex) -> (f64, f64) {
        let sel = self.get(sei);
        let mut lo = self.get_limit(sel[0]);
        let mut hi = lo;
        for i in 1..sel.np() {
            let l = self.get_limit(sel[i]);
            lo = lo.min(l);
            hi = hi.max(l);
        }
        (lo, hi)
    }

    fn get_vector(&self, pi_to: PointIndex, mut shift: f64, apply_limit: bool) -> Vec3 {
        let (g, height) = self.tool.growth_vector_map[&pi_to];
        if apply_limit {
            shift *= self.get_limit(pi_to);
        }
        shift * height * self.tool.gw(g)
    }

    fn get_point(&self, pi_to: PointIndex, shift: f64, apply_limit: bool) -> Point3 {
        let p = *self.tool.mesh.points()[pidx(pi_to)].point();
        if pi_to < self.tool.first_new_pi || !self.tool.growth_vector_map.contains_key(&pi_to) {
            return p;
        }
        p + self.get_vector(pi_to, shift, apply_limit)
    }

    fn get_mapped_point(&self, pi_from: PointIndex, shift: f64, apply_limit: bool) -> Point3 {
        let pi_to = *self.tool.mapto[pidx(pi_from)].last().expect("mapped point");
        self.get_point(pi_to, shift, apply_limit)
    }

    fn get_mapped_seg(&self, pi_from: PointIndex, shift: f64) -> Seg {
        [*self.tool.mesh.points()[pidx(pi_from)].point(), self.get_mapped_point(pi_from, shift, false)]
    }

    fn get_seg(&self, pi_to: PointIndex, shift: f64, apply_limit: bool) -> Seg {
        [self.get_point(pi_to, 0.0, false), self.get_point(pi_to, shift, apply_limit)]
    }

    fn get_trig(&self, sei: SurfaceElementIndex, shift: f64, apply_limit: bool) -> Trig {
        let sel = self.get(sei);
        [0, 1, 2].map(|i| self.get_point(sel[i], shift, apply_limit))
    }

    fn get_mapped_trig(&self, sei: SurfaceElementIndex, shift: f64) -> Trig {
        let sel = self.get(sei);
        [0, 1, 2].map(|i| self.get_mapped_point(sel[i], shift, false))
    }

    fn get_side_trig(&self, sei: SurfaceElementIndex, index: usize, shift: f64, grow_first_vertex: bool) -> Trig {
        let mut trig = self.get_mapped_trig(sei, 0.0);
        let sel = self.get(sei);
        let index1 = if grow_first_vertex { (index + 1) % 3 } else { (index + 2) % 3 };
        trig[index] = self.get_mapped_point(sel[index1], shift, true);
        trig
    }

    /// `GetSideTrigs`, including upstream's assignment of the third triangle
    /// twice (the fourth stays the unshifted one).
    fn get_side_trigs(&self, sei: SurfaceElementIndex, i0: usize, shift: f64) -> [Trig; 4] {
        let trig = self.get_mapped_trig(sei, 0.0);
        let mut trigs = [trig; 4];
        let sel = self.get(sei);
        let (i1, i2) = ((i0 + 1) % 3, (i0 + 2) % 3);
        let p1 = self.get_mapped_point(sel[i1], shift, true);
        let p2 = self.get_mapped_point(sel[i2], shift, true);
        trigs[0][i0] = p1;
        trigs[1][i0] = p2;
        trigs[2][i0] = p1;
        trigs[2][i2] = p2;
        trigs[2][i0] = p2;
        trigs[2][i1] = p1;
        trigs
    }

    /// `LimitGrowthVector`.
    fn limit_growth_vector(
        &mut self,
        pi_to: PointIndex,
        sei: SurfaceElementIndex,
        trig_shift: f64,
        seg_shift: f64,
        check_prism_sides: bool,
    ) -> bool {
        let pi_from = self.map_from[pidx(pi_to)];
        if !pi_from.is_valid() {
            return false;
        }
        let sel = self.get(sei);
        for &pi in sel.pnums() {
            if pi == pi_from || self.map_from[pidx(pi)] == pi_from {
                return false;
            }
        }
        if check_prism_sides || trig_shift > 0.0 {
            let (trig_min_limit, trig_max_limit) = self.min_max_limit(sei);
            if self.get_limit(pi_to) < trig_min_limit {
                return false;
            }
            let get_trigs = |s: &Self, scaling: f64| -> Vec<Trig> {
                if check_prism_sides {
                    let mut v = Vec::new();
                    for i in 0..3 {
                        v.extend(s.get_side_trigs(sei, i, scaling * trig_shift));
                    }
                    v
                } else {
                    vec![s.get_trig(sei, scaling * trig_shift, true)]
                }
            };
            if !check_prism_sides {
                let seg = self.get_seg(pi_to, 1.0, false);
                let gw = seg[1] - seg[0];
                let mut same = true;
                for &pi in sel.pnums() {
                    let ps = self.get_seg(pi, 1.0, false);
                    same &= gw * (ps[1] - ps[0]) > 0.0;
                }
                if same {
                    return false;
                }
            }
            let mut scaling = 1.0;
            loop {
                let seg = self.get_seg(pi_to, scaling * seg_shift, true);
                let mut have = false;
                for trig in get_trigs(self, scaling) {
                    have |= intersecting_trig(&seg, &trig).is_intersecting;
                }
                if !have {
                    break;
                }
                scaling *= INTERSECTION_SAFETY;
            }
            if scaling == 1.0 {
                return false;
            }
            let new_limit = scaling * self.get_limit(pi_to).max(trig_max_limit);
            self.set_limit(pi_to, new_limit);
            for &pi in sel.pnums() {
                self.set_limit(pi, new_limit);
            }
            true
        } else {
            let seg = self.get_seg(pi_to, seg_shift, false);
            let trig = self.get_trig(sei, 0.0, false);
            let inter = intersecting_trig(&seg, &trig);
            let new_seg_limit = 0.40 * inter.lam0 * seg_shift;
            if inter.is_intersecting && new_seg_limit < self.get_limit(pi_from) {
                return self.set_limit(pi_from, new_seg_limit);
            }
            false
        }
    }

    /// `EqualizeLimits`.
    fn equalize_limits(&mut self, factor: f64) {
        if factor == 0.0 {
            return;
        }
        for k in self.tool.np..self.tool.mesh.points().len() {
            let pi = PointIndex::from_usize(k);
            let mut pis: BTreeSet<PointIndex> = BTreeSet::new();
            for &sei in &self.p2sel[k] {
                for &q in self.tool.new_sels[sei].pnums() {
                    pis.insert(q);
                }
            }
            let mut limits = Vec::new();
            for &p in &pis {
                if self.get_limit(p) > 0.0 {
                    limits.push(self.get_limit(p));
                }
            }
            if limits.is_empty() {
                continue;
            }
            let mut average = 0.0;
            for l in &limits {
                average += l;
            }
            average /= limits.len() as f64;
            let v = factor * average + (1.0 - factor) * self.get_limit(pi);
            self.set_limit(pi, v);
        }
    }

    /// `LimitSelfIntersection`.
    fn limit_self_intersection(&mut self, safety: f64) {
        let is_intersecting = |s: &Self, sei: SurfaceElementIndex, shift: f64| -> bool {
            if sei.idx().expect("element") >= s.tool.nse {
                return false;
            }
            let sel = s.get(sei);
            let np = sel.np();
            for i in 0..np {
                if sel[i] >= s.tool.first_new_pi || s.tool.mapto[pidx(sel[i])].is_empty() {
                    return false;
                }
            }
            for i in 0..np {
                let seg = s.get_mapped_seg(sel[i], shift * s.limits[pidx(sel[i])]);
                for fi in 0..np - 2 {
                    for side in [true, false] {
                        let trig = s.get_side_trig(sei, i + fi, 1.0, side);
                        if intersecting_plane(&seg, &trig).is_intersecting {
                            return true;
                        }
                    }
                }
            }
            false
        };
        for k in 0..self.tool.mesh.surface_elements().len() {
            let sei = SurfaceElementIndex::from_usize(k);
            let sel = self.tool.mesh.surface_elements()[k];
            if k >= self.tool.nse || !super::test(&self.tool.moved_surfaces, sel.index().nr1()) || sel.np() == 4 {
                continue;
            }
            let np = sel.np();
            let mut shift = 1.0;
            let step_factor = 0.9;
            while is_intersecting(self, sei, shift * safety) {
                shift *= step_factor;
                let mut max_limit = 0.0f64;
                for i in 0..np {
                    max_limit = max_limit.max(self.limits[pidx(sel[i])]);
                }
                for i in 0..np {
                    if max_limit == self.limits[pidx(sel[i])] {
                        self.scale_limit(sel[i], step_factor);
                    }
                }
            }
        }
    }

    /// `BuildSearchTree`.
    fn build_search_tree(&mut self, trig_shift: f64) {
        let mut bbox = BBox::<3>::empty();
        for k in 0..self.tool.mesh.points().len() {
            let pi = PointIndex::from_usize(k);
            bbox.add(self.tool.mesh.points()[k].point());
            bbox.add(&self.get_point(pi, 1.1, false));
        }
        let mut tree = BoxTree::new(bbox.pmin(), bbox.pmax());
        for k in 0..self.n_sel() {
            let sei = SurfaceElementIndex::from_usize(k);
            let sel = self.get(sei);
            let mut b = BBox::<3>::empty();
            for &pi in sel.pnums() {
                b.add(&self.get_point(pi, 0.0, false));
                b.add(&self.get_point(pi, trig_shift * self.get_limit(pi), false));
            }
            tree.insert(b.pmin(), b.pmax(), sei);
        }
        self.tree = Some(tree);
    }

    /// `FindTreeIntersections`: calls `f` for each grown segment and each
    /// surface element its box meets.
    fn find_tree_intersections(
        &mut self,
        trig_shift: f64,
        f: &mut dyn FnMut(&mut Self, PointIndex, SurfaceElementIndex),
        relevant: Option<&[bool]>,
    ) -> Result<(), BoundaryLayerError> {
        self.build_search_tree(trig_shift);
        let np_new = self.tool.mesh.points().len();
        for i in self.tool.np..np_new {
            let pi_to = PointIndex::from_usize(i);
            let pi_from = self.map_from[i];
            if !pi_from.is_valid() {
                return Err(err("Point not mapped"));
            }
            if let Some(r) = relevant {
                if !r[i] && !r[pidx(pi_from)] {
                    continue;
                }
            }
            let mut b = BBox::<3>::empty();
            b.add(&self.get_point(pi_to, 0.0, false));
            b.add(&self.get_point(pi_to, self.get_limit(pi_from), false));
            let found = self.tree.as_ref().expect("search tree").get_intersecting(b.pmin(), b.pmax());
            for sei in found {
                let sel = self.get(sei);
                if sel.pnums().contains(&pi_from) || sel.pnums().contains(&pi_to) {
                    continue;
                }
                f(self, pi_to, sei);
            }
        }
        Ok(())
    }

    /// `FixIntersectingSurfaceTrigs`.
    fn fix_intersecting_surface_trigs(&mut self) -> Result<(), BoundaryLayerError> {
        let mut changed = true;
        let mut special_points: BTreeSet<PointIndex> = BTreeSet::new();
        if self.tool.insert_only_volume_elements {
            for (&pi, sp) in &self.tool.special_boundary_points {
                special_points.insert(pi);
                for g in &sp.growth_groups {
                    special_points.insert(*g.new_points.last().expect("new point"));
                }
            }
        }
        let skip_trig = |s: &Self, tri: &Element2d| {
            s.tool.insert_only_volume_elements && tri.pnums().iter().any(|p| special_points.contains(p))
        };
        while changed {
            changed = false;
            let (pmin, pmax) = self.tool.mesh.get_box(-1);
            let mut setree: BoxTree<3, SurfaceElementIndex> = BoxTree::new(&pmin, &pmax);
            for k in 0..self.n_sel() {
                let sei = SurfaceElementIndex::from_usize(k);
                let tri = self.get(sei);
                if skip_trig(self, &tri) {
                    continue;
                }
                let mut b = BBox::<3>::empty();
                for &pi in tri.pnums() {
                    b.add(&self.get_point(pi, 1.0, true));
                }
                b.increase(1e-3 * b.diam());
                setree.insert(b.pmin(), b.pmax(), sei);
            }
            for k in 0..self.n_sel() {
                let sei = SurfaceElementIndex::from_usize(k);
                let tri = self.get(sei);
                if skip_trig(self, &tri) {
                    continue;
                }
                let mut b = BBox::<3>::empty();
                for &pi in tri.pnums() {
                    b.add(&self.get_point(pi, 1.0, true));
                }
                for sej in setree.get_intersecting(b.pmin(), b.pmax()) {
                    let tri2 = self.get(sej);
                    let layer = |pi: PointIndex| self.tool.mesh.points()[pidx(pi)].layer();
                    if layer(tri[0]) != layer(tri2[0]) {
                        continue;
                    }
                    let points = |s: &Self| {
                        (
                            [0, 1, 2].map(|i| s.get_point(tri[i], 1.0, true)),
                            [0, 1, 2].map(|i| s.get_point(tri2[i], 1.0, true)),
                        )
                    };
                    let (mut t1, mut t2) = points(self);
                    let mut counter = 0;
                    while intersect_triangle_triangle([&t1[0], &t1[1], &t1[2]], [&t2[0], &t2[1], &t2[2]]) {
                        changed = true;
                        let mut pi_max_limit = PointIndex::INVALID;
                        for pi in [tri[0], tri[1], tri[2], tri2[0], tri2[1], tri2[2]] {
                            if pi >= self.tool.first_new_pi
                                && (!pi_max_limit.is_valid() || self.get_limit(pi) > self.get_limit(pi_max_limit))
                            {
                                pi_max_limit = self.map_from[pidx(pi)];
                            }
                        }
                        if !pi_max_limit.is_valid() {
                            break;
                        }
                        self.scale_limit(pi_max_limit, 0.9);
                        (t1, t2) = points(self);
                        counter += 1;
                        if self.get_limit(pi_max_limit) < 1e-10 {
                            return Err(err(
                                "Stop meshing in boundary layer thickness limitation: overlapping regions detected",
                            ));
                        }
                        let _ = counter;
                    }
                }
            }
        }
        Ok(())
    }

    /// `LimitOriginalSurface`.
    fn limit_original_surface(&mut self, safety: f64) -> Result<(), BoundaryLayerError> {
        let (trig_shift, seg_shift) = (0.0, safety);
        let nse = self.tool.nse;
        self.find_tree_intersections(
            trig_shift,
            &mut |s, pi_to, sei| {
                if sei.idx().expect("element") >= nse {
                    return;
                }
                s.limit_growth_vector(pi_to, sei, trig_shift, seg_shift, false);
            },
            None,
        )
    }

    /// `LimitBoundaryLayer`.
    fn limit_boundary_layer(&mut self, safety: f64) -> Result<(), BoundaryLayerError> {
        let (trig_shift, seg_shift) = (safety, safety);
        let n = self.tool.mesh.points().len() + 1;
        let mut relevant = vec![true; n];
        let mut limit_counter = 1usize;
        while limit_counter > 0 {
            limit_counter = 0;
            let mut next = vec![false; n];
            let rel = relevant.clone();
            self.find_tree_intersections(
                trig_shift,
                &mut |s, pi_to, sei| {
                    let sel = s.get(sei);
                    if s.limit_growth_vector(pi_to, sei, trig_shift, seg_shift, false) {
                        limit_counter += 1;
                        next[pidx(pi_to)] = true;
                        next[pidx(s.map_from[pidx(pi_to)])] = true;
                        for &pi in sel.pnums() {
                            next[pidx(pi)] = true;
                            if pi >= s.tool.first_new_pi {
                                next[pidx(s.map_from[pidx(pi)])] = true;
                            }
                        }
                    }
                    for &pi in sel.pnums() {
                        if pi >= s.tool.first_new_pi || s.tool.mapto[pidx(pi)].is_empty() {
                            return;
                        }
                    }
                    if s.limit_growth_vector(pi_to, sei, trig_shift, seg_shift, true) {
                        limit_counter += 1;
                    }
                },
                Some(&rel),
            )?;
            relevant = next;
        }
        Ok(())
    }

    /// `CheckLimits`.
    fn check_limits(&self) -> Result<(), BoundaryLayerError> {
        let bad = |pi: usize| self.limits[pi] < 1e-8;
        for pi in 0..self.tool.growthvectors.len() {
            if bad(pi) {
                return Err(err(format!(
                    "Stop meshing in boundary layer thickness limitation: overlapping regions detected at point {}",
                    pi + 1
                )));
            }
        }
        if !self.tool.insert_only_volume_elements {
            for &pi in self.tool.special_boundary_points.keys() {
                if bad(pidx(pi)) {
                    return Err(err("Stop meshing in boundary layer thickness limitation: overlapping regions"));
                }
            }
        }
        Ok(())
    }

    /// `Perform`.
    fn perform(&mut self) -> Result<(), BoundaryLayerError> {
        self.limits = vec![1.0; self.tool.mesh.points().len()];
        if !self.tool.special_boundary_points.is_empty() {
            let point_to_sel = super::point2sel(self.tool.mesh);
            let specials: Vec<PointIndex> = self.tool.special_boundary_points.keys().copied().collect();
            for pi in specials {
                let p = *self.tool.mesh.points()[pidx(pi)].point();
                let maxh = self.tool.mesh.get_h(p, 1);
                let new_limit = (0.3 * maxh / self.tool.total_height).min(1.0);
                if new_limit < 1.0 {
                    self.limits[pidx(pi)] = new_limit;
                    for &sei in &point_to_sel[pidx(pi)] {
                        for &q in self.get(sei).pnums() {
                            self.limits[pidx(q)] = new_limit;
                        }
                    }
                }
            }
        }
        let safeties = [0.5, 1.1, 1.5, 1.5];
        let smoothing_factors = [0.8, 0.7, 0.5, 0.0];
        for i_pass in 0..safeties.len() {
            let safety = safeties[i_pass];
            self.check_limits()?;
            self.limit_original_surface(2.1)?;
            self.check_limits()?;
            self.limit_self_intersection(1.3 * safety);
            self.check_limits()?;
            self.limit_boundary_layer(safety)?;
            self.check_limits()?;
            for _ in 0..10 {
                self.equalize_limits(smoothing_factors[i_pass]);
            }
            self.check_limits()?;
            if i_pass == safeties.len() - 1 {
                self.fix_intersecting_surface_trigs()?;
            }
            self.check_limits()?;
        }
        for i in 0..self.tool.growthvectors.len() {
            self.tool.growthvectors[i] *= self.limits[i];
        }
        let specials: Vec<PointIndex> = self.tool.special_boundary_points.keys().copied().collect();
        for pi in specials {
            let l = self.limits[pidx(pi)];
            for g in &mut self.tool.special_boundary_points.get_mut(&pi).expect("special point").growth_groups {
                g.growth_vector *= l;
            }
        }
        Ok(())
    }
}

impl BoundaryLayerTool<'_> {
    /// `LimitGrowthVectorLengths`.
    pub(crate) fn limit_growth_vector_lengths(&mut self) -> Result<(), BoundaryLayerError> {
        let np = self.mesh.points().len();
        let mut map_from = self.mapfrom.clone();
        map_from.resize(np, PointIndex::INVALID);
        let mut p2sel = vec![Vec::new(); np];
        for (i, el) in self.new_sels.iter().enumerate() {
            for &pi in el.pnums() {
                p2sel[pidx(pi)].push(i);
            }
        }
        let mut limiter = Limiter { tool: self, limits: Vec::new(), map_from, p2sel, tree: None };
        limiter.perform()
    }
}
