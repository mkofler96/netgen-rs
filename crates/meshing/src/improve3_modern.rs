//! Volume optimization of [`MeshingParameters::modern`](crate::params::MeshingParameters::modern)
//! that targets the worst tets, after Klingner and Shewchuk, "Aggressive
//! Tetrahedral Mesh Improvement" (2007).
//!
//! Upstream's swaps minimize a sum of badness over the tets they touch, and
//! its edge swap handles rings of at most a few tets. Here every operation
//! must raise the minimum quality of the tets it replaces:
//!
//! * edge removal for rings of any size up to [`MAX_RING`]: the `m` tets
//!   around an interior edge `ab` become `2(m - 2)` tets, a triangulation of
//!   the ring polygon joined to `a` and to `b`, the triangulation chosen by
//!   dynamic programming to maximize its worst tet (Shewchuk, "Two Discrete
//!   Optimization Algorithms for the Topological Improvement of Tetrahedral
//!   Meshes", 2002);
//! * face removal: the two tets on an interior face become three around the
//!   edge joining their apexes (the 2-3 flip);
//! * max-min smoothing: an inner point moves along the gradient of the
//!   qualities of its worst tets while the worst of its star improves
//!   (after Freitag, Jones and Plassmann's non-smooth optimization).
//!
//! The quality is the volume-length ratio `6 sqrt(2) V / l_rms^3`, 1 for the
//! regular tet, scale-free and smooth. Edges and faces on the boundary
//! (surface elements, segments, domain interfaces) are never changed, so the
//! surface mesh stays as it is.

use netgen_gprim::fxhash::FxHashSet as HashSet;
use netgen_gprim::{Point3, Vec3};
use netgen_mesh::{Element, ElementIndex, ElementType, Mesh, PointIndex, PointType};

use crate::params::MeshingParameters;

/// The largest ring of tets around an edge that edge removal considers.
pub const MAX_RING: usize = 12;
/// Tets below this quality are worked on.
const TARGET: f64 = 0.35;
/// Passes over the bad tets at most.
const MAX_PASSES: usize = 8;

/// Six times the volume of `p0 p1 p2 p3`, positive for upstream's
/// orientation.
fn vol6(p: [&Point3; 4]) -> f64 {
    let v1 = *p[1] - *p[0];
    let v2 = *p[2] - *p[0];
    let v3 = *p[3] - *p[0];
    -(v1.cross(&v2) * v3)
}

/// The volume-length ratio, negative for inverted tets.
fn quality(p: [&Point3; 4]) -> f64 {
    let v = vol6(p);
    let mut l2 = 0.0;
    for i in 0..4 {
        for j in i + 1..4 {
            l2 += (*p[j] - *p[i]).length2();
        }
    }
    let m = l2 / 6.0;
    std::f64::consts::SQRT_2 * v / (m * m.sqrt())
}

/// The volume-length ratio of `p` and its gradient with respect to `p[k]`.
fn quality_grad(p: [Point3; 4], k: usize) -> (f64, Vec3) {
    let v1 = p[1] - p[0];
    let v2 = p[2] - p[0];
    let v3 = p[3] - p[0];
    let v = -(v1.cross(&v2) * v3);
    let d1 = -v2.cross(&v3);
    let d2 = -v3.cross(&v1);
    let d3 = -v1.cross(&v2);
    let dv = [-(d1 + d2 + d3), d1, d2, d3][k];
    let mut l2 = 0.0;
    let mut dm = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..4 {
        for j in i + 1..4 {
            l2 += (p[j] - p[i]).length2();
        }
        if i != k {
            dm += (p[k] - p[i]) * (1.0 / 3.0);
        }
    }
    let m = l2 / 6.0;
    let m15 = m * m.sqrt();
    let q = std::f64::consts::SQRT_2 * v / m15;
    let dq = (dv * (1.0 / m15) - dm * (1.5 * v / (m15 * m))) * std::f64::consts::SQRT_2;
    (q, dq)
}

/// What [`improve_worst`] did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WorstStats {
    /// Lowest tet quality before.
    pub min_before: f64,
    /// Lowest tet quality after.
    pub min_after: f64,
    /// Edge removals applied.
    pub edge_removals: usize,
    /// 2-3 flips applied.
    pub face_removals: usize,
    /// Points moved by max-min smoothing.
    pub smoothed: usize,
}

/// A change: tets to delete and their replacements.
struct Change {
    old: Vec<ElementIndex>,
    new: Vec<[PointIndex; 4]>,
    new_min: f64,
    edge: bool,
}

struct Improver<'m> {
    mesh: &'m mut Mesh,
    only_domain: i32,
    /// tets at each point, deleted ones removed
    p2t: Vec<Vec<ElementIndex>>,
    boundary_faces: HashSet<[PointIndex; 3]>,
}

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

fn eidx(ei: ElementIndex) -> usize {
    ei.idx().expect("invalid element")
}

fn sorted3(mut f: [PointIndex; 3]) -> [PointIndex; 3] {
    f.sort();
    f
}

impl Improver<'_> {
    fn pt(&self, pi: PointIndex) -> &Point3 {
        self.mesh.points()[pidx(pi)].point()
    }

    fn q4(&self, t: [PointIndex; 4]) -> f64 {
        quality([self.pt(t[0]), self.pt(t[1]), self.pt(t[2]), self.pt(t[3])])
    }

    fn tet(&self, ei: ElementIndex) -> [PointIndex; 4] {
        let el = &self.mesh.volume_elements()[eidx(ei)];
        [el[0], el[1], el[2], el[3]]
    }

    /// May the tet be replaced? Its material, or `None`.
    fn changeable(&self, ei: ElementIndex) -> Option<i32> {
        let el = &self.mesh.volume_elements()[eidx(ei)];
        let dom = el.index().nr1();
        let ok = !el.is_deleted()
            && el.typ() == ElementType::Tet
            && !el.flags.fixed
            && (self.only_domain == 0 || self.only_domain == dom);
        ok.then_some(dom)
    }

    fn tets_with(&self, a: PointIndex, b: PointIndex) -> Vec<ElementIndex> {
        self.p2t[pidx(a)].iter().copied().filter(|&ei| self.tet(ei).contains(&b)).collect()
    }

    /// Removing the edge `a b`: the best triangulation of its ring.
    fn edge_removal(&mut self, a: PointIndex, b: PointIndex) -> Option<Change> {
        if self.mesh.boundary_edge(a, b) {
            return None;
        }
        let ring_tets = self.tets_with(a, b);
        let m = ring_tets.len();
        if !(3..=MAX_RING).contains(&m) {
            return None;
        }
        let dom = self.changeable(ring_tets[0])?;
        let mut old_min = f64::INFINITY;
        let mut links: Vec<(PointIndex, [PointIndex; 2])> = Vec::with_capacity(m);
        for &ei in &ring_tets {
            if self.changeable(ei)? != dom {
                return None;
            }
            let t = self.tet(ei);
            old_min = old_min.min(self.q4(t));
            let mut others = t.iter().copied().filter(|&p| p != a && p != b);
            let (c, d) = (others.next()?, others.next()?);
            for (x, y) in [(c, d), (d, c)] {
                match links.iter_mut().find(|l| l.0 == x) {
                    Some(l) if l.1[1] == PointIndex::INVALID => l.1[1] = y,
                    Some(_) => return None,
                    None => links.push((x, [y, PointIndex::INVALID])),
                }
            }
        }
        // the ring in cyclic order; it must close
        if links.len() != m || links.iter().any(|l| l.1[1] == PointIndex::INVALID) {
            return None;
        }
        let mut ring = Vec::with_capacity(m);
        let (mut prev, mut cur) = (PointIndex::INVALID, links[0].0);
        for _ in 0..m {
            ring.push(cur);
            let l = links.iter().find(|l| l.0 == cur)?.1;
            let next = if l[0] != prev { l[0] } else { l[1] };
            prev = cur;
            cur = next;
        }
        if cur != ring[0] || {
            let mut s = ring.clone();
            s.sort();
            s.dedup();
            s.len() != m
        } {
            return None;
        }
        // tets on a triangle (i, j, k) of the ring, i < j < k: with `a`
        // oriented like (v0, v1, b, a), with `b` the other way
        let sigma = vol6([self.pt(ring[0]), self.pt(ring[1]), self.pt(b), self.pt(a)]);
        if sigma == 0.0 {
            return None;
        }
        let tets_of = |i: usize, j: usize, k: usize| -> [[PointIndex; 4]; 2] {
            let (vi, vj, vk) = (ring[i], ring[j], ring[k]);
            if sigma > 0.0 {
                [[vi, vj, vk, a], [vi, vk, vj, b]]
            } else {
                [[vi, vk, vj, a], [vi, vj, vk, b]]
            }
        };
        let mut tri_q = vec![f64::NAN; m * m * m];
        let mut best = vec![f64::INFINITY; m * m];
        let mut arg = vec![usize::MAX; m * m];
        for len in 2..m {
            for i in 0..m - len {
                let j = i + len;
                let mut bq = f64::NEG_INFINITY;
                for k in i + 1..j {
                    let qt = {
                        let slot = &mut tri_q[(i * m + k) * m + j];
                        if slot.is_nan() {
                            let [ta, tb] = tets_of(i, k, j);
                            *slot = self.q4(ta).min(self.q4(tb));
                        }
                        *slot
                    };
                    let q = qt.min(best[i * m + k]).min(best[k * m + j]);
                    if q > bq {
                        bq = q;
                        arg[i * m + j] = k;
                    }
                }
                best[i * m + j] = bq;
            }
        }
        let new_min = best[m - 1];
        if !(new_min > old_min && new_min > 0.0) {
            return None;
        }
        let old_low = ring_tets.iter().filter(|&&ei| self.q4(self.tet(ei)) < TARGET).count();
        let mut new = Vec::with_capacity(2 * (m - 2));
        let mut stack = vec![(0, m - 1)];
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let k = arg[i * m + j];
            new.extend(tets_of(i, k, j));
            stack.push((i, k));
            stack.push((k, j));
        }
        if new.iter().filter(|&&t| self.q4(t) < TARGET).count() > old_low {
            return None;
        }
        Some(Change { old: ring_tets, new, new_min, edge: true })
    }

    /// Removing face `face` of tet `ei` by a 2-3 flip.
    fn face_removal(&self, ei: ElementIndex, face: usize) -> Option<Change> {
        let t = self.tet(ei);
        let d = t[face];
        let f: Vec<PointIndex> = t.iter().copied().filter(|&p| p != d).collect();
        let (a, b, c) = (f[0], f[1], f[2]);
        if self.boundary_faces.contains(&sorted3([a, b, c])) {
            return None;
        }
        let dom = self.changeable(ei)?;
        let other = self.p2t[pidx(a)].iter().copied().find(|&o| {
            o != ei && {
                let u = self.tet(o);
                u.contains(&b) && u.contains(&c)
            }
        })?;
        if self.changeable(other)? != dom {
            return None;
        }
        let e = self.tet(other).into_iter().find(|&p| p != a && p != b && p != c)?;
        let old_min = self.q4(t).min(self.q4(self.tet(other)));
        let mut new = [[a, b, d, e], [b, c, d, e], [c, a, d, e]];
        let s: Vec<f64> = new.iter().map(|&n| vol6(n.map(|p| self.pt(p)))).collect();
        if s.iter().all(|&v| v < 0.0) {
            for n in &mut new {
                n.swap(0, 1);
            }
        } else if !s.iter().all(|&v| v > 0.0) {
            return None;
        }
        let new_min = new.iter().map(|&n| self.q4(n)).fold(f64::INFINITY, f64::min);
        let old_low = [t, self.tet(other)].iter().filter(|&&u| self.q4(u) < TARGET).count();
        let new_low = new.iter().filter(|&&n| self.q4(n) < TARGET).count();
        (new_min > old_min && new_min > 0.0 && new_low <= old_low).then(|| Change {
            old: vec![ei, other],
            new: new.to_vec(),
            new_min,
            edge: false,
        })
    }

    fn apply(&mut self, ch: &Change) {
        let dom = self.mesh.volume_elements()[eidx(ch.old[0])].index();
        for &ei in &ch.old {
            for p in self.tet(ei) {
                let list = &mut self.p2t[pidx(p)];
                if let Some(k) = list.iter().position(|&x| x == ei) {
                    list.swap_remove(k);
                }
            }
            if let Some(el) = self.mesh.volume_element_mut(ei) {
                el.delete();
            }
        }
        for &t in &ch.new {
            let mut el = Element::tet(t);
            el.set_index(dom);
            let ei = self.mesh.add_volume_element(el);
            for p in t {
                self.p2t[pidx(p)].push(ei);
            }
        }
    }

    /// Moves inner point `v` to raise the worst quality of its star;
    /// `false` if it stays.
    fn smooth(&mut self, v: PointIndex) -> bool {
        if self.mesh.points()[pidx(v)].typ() != PointType::Inner {
            return false;
        }
        let star = &self.p2t[pidx(v)];
        if star.is_empty() || star.iter().any(|&ei| self.changeable(ei).is_none()) {
            return false;
        }
        let slots: Vec<([Point3; 4], usize)> = star
            .iter()
            .map(|&ei| {
                let t = self.tet(ei);
                (t.map(|p| *self.pt(p)), t.iter().position(|&p| p == v).unwrap_or_else(|| unreachable!()))
            })
            .collect();
        // no tet may fall below its old quality or the target, whichever is
        // lower: raising the worst tet must not ruin its neighbours
        let floor: Vec<f64> = slots.iter().map(|(p, _)| quality([&p[0], &p[1], &p[2], &p[3]]).min(TARGET)).collect();
        let star_min = |pos: Point3| {
            let mut min = f64::INFINITY;
            for (&(mut p, k), &fl) in slots.iter().zip(&floor) {
                p[k] = pos;
                let q = quality([&p[0], &p[1], &p[2], &p[3]]);
                if q < fl {
                    return f64::NEG_INFINITY;
                }
                min = min.min(q);
            }
            min
        };
        let mut pos = *self.pt(v);
        let mut cur = star_min(pos);
        let reach = slots
            .iter()
            .flat_map(|(p, k)| (0..4).filter(move |&j| j != *k).map(move |j| (p[j] - p[*k]).length()))
            .fold(f64::INFINITY, f64::min);
        let mut moved = false;
        for _ in 0..10 {
            // ascend along the summed unit gradients of the nearly worst tets
            let mut g = Vec3::new(0.0, 0.0, 0.0);
            for &(mut p, k) in &slots {
                p[k] = pos;
                let (q, dq) = quality_grad(p, k);
                let len = dq.length();
                if q <= cur + 1e-3 * cur.abs() && len > 0.0 {
                    g += dq * (1.0 / len);
                }
            }
            let glen = g.length();
            if glen == 0.0 {
                break;
            }
            let mut step = 0.25 * reach / glen;
            let mut improved = false;
            for _ in 0..12 {
                let trial = pos + g * step;
                let q = star_min(trial);
                if q > cur {
                    pos = trial;
                    cur = q;
                    improved = true;
                    break;
                }
                step *= 0.5;
            }
            if !improved {
                break;
            }
            moved = true;
        }
        if moved {
            if let Some(mp) = self.mesh.point_mut(v) {
                mp.set_point(pos);
            }
        }
        moved
    }

    /// The best change that raises the worst quality around tet `ei`.
    fn best_change(&mut self, ei: ElementIndex) -> Option<Change> {
        let t = self.tet(ei);
        let mut best: Option<Change> = None;
        let consider = |c: Option<Change>, best: &mut Option<Change>| {
            if let Some(c) = c {
                if best.as_ref().is_none_or(|b| c.new_min > b.new_min) {
                    *best = Some(c);
                }
            }
        };
        for i in 0..4 {
            for j in i + 1..4 {
                let c = self.edge_removal(t[i], t[j]);
                consider(c, &mut best);
            }
        }
        for face in 0..4 {
            let c = self.face_removal(ei, face);
            consider(c, &mut best);
        }
        best
    }
}

/// Renumbers the points along the Hilbert curve, so that points near in
/// space are near in memory.
pub fn sort_points_hilbert(mesh: &mut Mesh) {
    use netgen_gprim::hilbert::hilbert_key;
    let pts = mesh.points();
    let Some(first) = pts.first() else {
        return;
    };
    let (mut pmin, mut pmax) = (*first.point(), *first.point());
    for p in pts {
        pmin.set_to_min(p.point());
        pmax.set_to_max(p.point());
    }
    let mut keyed: Vec<(u64, usize)> =
        pts.iter().enumerate().map(|(i, p)| (hilbert_key(p.point(), &pmin, &pmax), i)).collect();
    keyed.sort_unstable();
    let order: Vec<PointIndex> = keyed.iter().map(|&(_, i)| PointIndex::from_usize(i)).collect();
    mesh.renumber_points(&order);
}

/// Sorts the volume elements along the Hilbert curve through their
/// centroids, so that tets near in space are near in memory.
pub fn sort_tets_hilbert(mesh: &mut Mesh) {
    use netgen_gprim::hilbert::hilbert_key;
    let pts = mesh.points();
    let Some(first) = pts.first() else {
        return;
    };
    let (mut pmin, mut pmax) = (*first.point(), *first.point());
    for p in pts {
        pmin.set_to_min(p.point());
        pmax.set_to_max(p.point());
    }
    let mut keyed: Vec<(u64, usize)> = mesh
        .volume_elements()
        .iter()
        .enumerate()
        .map(|(i, el)| {
            let n = el.np();
            let mut c = [0.0; 3];
            for k in 0..n {
                let p = pts[pidx(el[k])].point();
                for (ci, x) in c.iter_mut().enumerate() {
                    *x += p[ci];
                }
            }
            let c = Point3::new(c[0] / n as f64, c[1] / n as f64, c[2] / n as f64);
            (hilbert_key(&c, &pmin, &pmax), i)
        })
        .collect();
    keyed.sort_unstable();
    let els = mesh.volume_elements_raw_mut();
    let sorted: Vec<Element> = keyed.iter().map(|&(_, i)| els[i]).collect();
    *els = sorted;
}

/// Raises the worst tet qualities by edge removal and 2-3 flips, and with
/// `smooth` by max-min smoothing (see the module documentation). Deleted
/// tets are compressed away.
pub fn improve_worst(mesh: &mut Mesh, mp: &MeshingParameters, smooth: bool) -> WorstStats {
    mesh.build_boundary_edges(false);
    let np = mesh.points().len();
    let mut p2t: Vec<Vec<ElementIndex>> = vec![Vec::new(); np];
    for (i, el) in mesh.volume_elements().iter().enumerate() {
        if !el.is_deleted() && el.typ() == ElementType::Tet {
            for k in 0..4 {
                p2t[pidx(el[k])].push(ElementIndex::from_usize(i));
            }
        }
    }
    let boundary_faces =
        mesh.surface_elements().iter().filter(|s| s.np() == 3).map(|s| sorted3([s[0], s[1], s[2]])).collect();
    let mut imp = Improver { mesh, only_domain: mp.only3d_domain_nr, p2t, boundary_faces };

    let min_q = |imp: &Improver| {
        imp.mesh
            .volume_elements()
            .iter()
            .enumerate()
            .filter(|(_, el)| !el.is_deleted() && el.typ() == ElementType::Tet)
            .map(|(i, _)| imp.q4(imp.tet(ElementIndex::from_usize(i))))
            .fold(f64::INFINITY, f64::min)
    };
    let mut stats = WorstStats { min_before: min_q(&imp), ..WorstStats::default() };

    for _ in 0..MAX_PASSES {
        let mut bad: Vec<(f64, usize)> = imp
            .mesh
            .volume_elements()
            .iter()
            .enumerate()
            .filter(|(_, el)| !el.is_deleted() && el.typ() == ElementType::Tet)
            .map(|(i, _)| (imp.q4(imp.tet(ElementIndex::from_usize(i))), i))
            .filter(|&(q, _)| q < TARGET)
            .collect();
        bad.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut changed = 0;
        for (_, i) in bad {
            let ei = ElementIndex::from_usize(i);
            if imp.mesh.volume_elements()[i].is_deleted() {
                continue;
            }
            if let Some(ch) = imp.best_change(ei) {
                if ch.edge {
                    stats.edge_removals += 1;
                } else {
                    stats.face_removals += 1;
                }
                imp.apply(&ch);
                changed += 1;
            } else if smooth {
                for v in imp.tet(ei) {
                    if imp.smooth(v) {
                        stats.smoothed += 1;
                        changed += 1;
                    }
                }
            }
        }
        if changed == 0 {
            break;
        }
    }
    stats.min_after = min_q(&imp);
    mesh.compress();
    stats
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regular_tet_has_quality_one() {
        let s = 0.5f64.sqrt();
        let p = [
            Point3::new(1.0, 0.0, -s),
            Point3::new(-1.0, 0.0, -s),
            Point3::new(0.0, 1.0, s),
            Point3::new(0.0, -1.0, s),
        ];
        let q = quality([&p[0], &p[1], &p[2], &p[3]]);
        let q2 = quality([&p[1], &p[0], &p[2], &p[3]]);
        assert!((q.abs() - 1.0).abs() < 1e-12, "{q}");
        assert!((q + q2).abs() < 1e-12);
    }

    #[test]
    fn quality_gradient_matches_differences() {
        let p = [
            Point3::new(0.1, 0.2, 0.0),
            Point3::new(1.3, -0.1, 0.2),
            Point3::new(0.4, 1.1, -0.3),
            Point3::new(0.5, 0.3, 0.9),
        ];
        let p = if quality([&p[0], &p[1], &p[2], &p[3]]) < 0.0 { [p[1], p[0], p[2], p[3]] } else { p };
        for k in 0..4 {
            let (q, g) = quality_grad(p, k);
            assert!((q - quality([&p[0], &p[1], &p[2], &p[3]])).abs() < 1e-14);
            for d in 0..3 {
                let h = 1e-6;
                let mut a = p;
                let mut b = p;
                a[k][d] += h;
                b[k][d] -= h;
                let fd = (quality([&a[0], &a[1], &a[2], &a[3]]) - quality([&b[0], &b[1], &b[2], &b[3]])) / (2.0 * h);
                assert!((fd - g[d]).abs() < 1e-6, "k {k} d {d}: {fd} vs {}", g[d]);
            }
        }
    }
}
