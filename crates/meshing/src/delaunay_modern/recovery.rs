//! Boundary recovery and inside/outside classification for the modern
//! Delaunay core, in place of upstream's cleanup (`DelaunayRemoveDegenerated`,
//! `DelaunayRemoveTwoTriaTets`, `DelaunayRemoveIntersecting`,
//! `DelaunayRemoveOuter` after a conforming swap pass).
//!
//! Upstream deletes every tet at a point of a nearly flat tet and every tet
//! that meets a front face the Delaunay mesh misses, and leaves the holes to
//! the advancing front. Here the missing front faces are first recovered by
//! flips (2-3 flips and edge removal, the ring triangulation chosen by
//! dynamic programming), each flip decided with exact predicates and
//! accepted only if it brings front faces or edges in, or takes away an
//! edge or face that blocks the face being recovered; no flip removes a
//! front face or edge that is there. Where no single flip gains, a pair
//! does: a neutral flip, tried and undone, then one that gains. Then the tets are split into the
//! connected groups between the front faces, and each group is inner or
//! outer by the side of the front faces it touches: no ray casting, no
//! tolerances. Only tets meeting a face that could not be recovered are cut
//! out for the advancing front.

use netgen_gprim::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};
use netgen_gprim::predicates::orient3d;
use netgen_gprim::Point3;

use super::{Tet, Tetrahedralization, NONE};

/// The largest ring of tets around an edge that edge removal takes.
const MAX_RING: usize = 12;
/// Flips spent on one missing face per round at most.
const MAX_FLIPS_PER_FACE: usize = 32;
/// Rounds over the missing faces at most.
const MAX_ROUNDS: usize = 8;
/// The score of a front face or edge a flip brings in; an edge or face that
/// blocks the face being recovered counts one.
const GAIN: i32 = 4;
/// First flips a lookahead tries at most.
const MAX_LOOKAHEAD: usize = 16;

/// What [`Tetrahedralization::recover`] and [`Tetrahedralization::classify`]
/// did (shown with `NG_DELAUNAY_STATS` set).
#[allow(dead_code)] // read through Debug
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct RecoveryStats {
    /// Points inserted without the Delaunay cavity (co-spherical cases).
    pub fallback_inserts: usize,
    /// Front faces.
    pub faces: usize,
    /// Front faces missing in the Delaunay mesh.
    pub missing_before: usize,
    /// Front faces still missing after the flips.
    pub missing_after: usize,
    /// 2-3 flips applied.
    pub flips23: usize,
    /// Edge removals applied.
    pub edge_removals: usize,
    /// Flip pairs found by lookahead (counted in the flips too).
    pub lookaheads: usize,
    /// Tets cut out at the faces still missing.
    pub cut: usize,
    /// Groups of tets touching front faces from both sides.
    pub mixed: usize,
}

/// Where a tet lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Side {
    /// inside the front
    Inner,
    /// outside the front
    Outer,
    /// meets a front face that is not recovered
    Cut,
}

fn sort2(a: u32, b: u32) -> [u32; 2] {
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

fn sort3(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// A planned flip: the tets it takes away and the ones it puts in.
struct Flip {
    old: Vec<u32>,
    new: Vec<[u32; 4]>,
    score: i32,
    quality: f64,
    edge: bool,
}

impl Flip {
    fn better_than(&self, other: &Option<Flip>) -> bool {
        other.as_ref().is_none_or(|o| (self.score, self.quality) > (o.score, o.quality))
    }
}

/// What the flips work towards: the front faces and edges, and the face
/// being recovered with its missing edges.
struct Target<'a> {
    cf: &'a HashSet<[u32; 3]>,
    ce: &'a HashSet<[u32; 2]>,
    face: [u32; 3],
    missing_edges: Vec<[u32; 2]>,
}

impl Tetrahedralization<'_> {
    fn o4(&self, t: [u32; 4]) -> f64 {
        orient3d(self.pt(t[0]), self.pt(t[1]), self.pt(t[2]), self.pt(t[3]))
    }

    /// The absolute volume-length ratio (1 for the regular tet).
    fn quality(&self, t: [u32; 4]) -> f64 {
        let p = t.map(|i| *self.pt(i));
        let d = |a: &[f64; 3], b: &[f64; 3]| [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let (v1, v2, v3) = (d(&p[0], &p[1]), d(&p[0], &p[2]), d(&p[0], &p[3]));
        let vol = v1[0] * (v2[1] * v3[2] - v2[2] * v3[1]) - v1[1] * (v2[0] * v3[2] - v2[2] * v3[0])
            + v1[2] * (v2[0] * v3[1] - v2[1] * v3[0]);
        let mut l2 = 0.0;
        for i in 0..4 {
            for j in i + 1..4 {
                let e = d(&p[i], &p[j]);
                l2 += e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
            }
        }
        let m = l2 / 6.0;
        (std::f64::consts::SQRT_2 * vol / (m * m.sqrt())).abs()
    }

    /// The live tets at point `u`, into `out`.
    fn star(&mut self, u: u32, out: &mut Vec<u32>) {
        out.clear();
        let t0 = self.pt_tet[u as usize];
        if t0 == NONE {
            return;
        }
        self.stamp += 1;
        let s = self.stamp;
        self.tet_mark[t0 as usize] = s;
        out.push(t0);
        let mut k = 0;
        while k < out.len() {
            let c = out[k];
            k += 1;
            let tet = self.tets[c as usize];
            for i in 0..4 {
                // face i holds u unless u is vertex i
                if tet.v[i] == u {
                    continue;
                }
                let n = tet.nb[i];
                if n != NONE && self.tet_mark[n as usize] != s {
                    self.tet_mark[n as usize] = s;
                    out.push(n);
                }
            }
        }
    }

    /// The live tet with the points of `q`.
    fn find_tet(&mut self, q: [u32; 4], buf: &mut Vec<u32>) -> Option<u32> {
        self.star(q[0], buf);
        buf.iter().copied().find(|&t| {
            let v = &self.tets[t as usize].v;
            q[1..].iter().all(|x| v.contains(x))
        })
    }

    /// Replaces the tets with the points `old` by `new`; `None` if one of
    /// them is not in the mesh.
    fn apply(&mut self, old: &[[u32; 4]], new: &[[u32; 4]], buf: &mut Vec<u32>) -> Option<Vec<u32>> {
        let ids: Option<Vec<u32>> = old.iter().map(|&q| self.find_tet(q, buf)).collect();
        Some(self.replace(&ids?, new))
    }

    fn has_face(&mut self, f: [u32; 3], buf: &mut Vec<u32>) -> bool {
        self.star(f[0], buf);
        buf.iter().any(|&t| {
            let v = &self.tets[t as usize].v;
            v.contains(&f[1]) && v.contains(&f[2])
        })
    }

    fn find_edge(&mut self, a: u32, b: u32, buf: &mut Vec<u32>) -> Option<u32> {
        self.star(a, buf);
        buf.iter().copied().find(|&t| self.tets[t as usize].v.contains(&b))
    }

    /// The tets around edge `a b` (with `t0` among them) and the ring of
    /// their other points, tet `k` holding ring points `k` and `k + 1`;
    /// `None` at the hull or for more than [`MAX_RING`] tets.
    fn edge_ring(&self, a: u32, b: u32, t0: u32) -> Option<(Vec<u32>, Vec<u32>)> {
        let others = |t: u32| {
            let v = self.tets[t as usize].v;
            let mut it = v.into_iter().filter(|&x| x != a && x != b);
            (it.next().unwrap_or(NONE), it.next().unwrap_or(NONE))
        };
        let (c, d) = others(t0);
        let mut tets = vec![t0];
        let mut ring = vec![c, d];
        let (mut cur, mut opp, mut keep) = (t0, c, d);
        loop {
            let tet = &self.tets[cur as usize];
            let i = tet.v.iter().position(|&x| x == opp)?;
            let n = tet.nb[i];
            if n == NONE {
                return None;
            }
            if n == t0 {
                break;
            }
            if tets.len() >= MAX_RING {
                return None;
            }
            let (x, y) = others(n);
            let e = if x == keep {
                y
            } else if y == keep {
                x
            } else {
                return None;
            };
            tets.push(n);
            ring.push(e);
            opp = keep;
            keep = e;
            cur = n;
        }
        // the walk ends where it started: the last point is the first again
        if ring.len() != tets.len() + 1 || ring.last() != ring.first() {
            return None;
        }
        ring.pop();
        Some((tets, ring))
    }

    /// The 2D orientation of three points projected along `axis`, as an
    /// exact sign (up to a sign fixed by the axis).
    fn o2(&self, axis: usize, a: u32, b: u32, c: u32) -> f64 {
        let (i, j) = match axis {
            0 => (1, 2),
            1 => (2, 0),
            _ => (0, 1),
        };
        let lift = |p: u32| {
            let q = self.pt(p);
            [q[i], q[j], 0.0]
        };
        orient3d(&lift(a), &lift(b), &lift(c), &[0.0, 0.0, 1.0])
    }

    /// The axis along which the plane of triangle `f` projects best.
    fn projection_axis(&self, f: [u32; 3]) -> usize {
        let (p, q, r) = (self.pt(f[0]), self.pt(f[1]), self.pt(f[2]));
        let u = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let v = [r[0] - p[0], r[1] - p[1], r[2] - p[2]];
        let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        let mut axis = 0;
        for k in 1..3 {
            if n[k].abs() > n[axis].abs() {
                axis = k;
            }
        }
        axis
    }

    /// Is point `c` on the closed segment `a b`, all three collinear in the
    /// projection?
    fn on_segment(&self, axis: usize, a: u32, b: u32, c: u32) -> bool {
        (0..3).filter(|&k| k != axis).all(|k| {
            let (x, y, z) = (self.pt(a)[k], self.pt(b)[k], self.pt(c)[k]);
            x.min(y) <= z && z <= x.max(y)
        })
    }

    /// Do the closed segments `a b` and `c d` meet in the projection?
    fn segments_meet_2d(&self, axis: usize, a: u32, b: u32, c: u32, d: u32) -> bool {
        let d1 = self.o2(axis, a, b, c);
        let d2 = self.o2(axis, a, b, d);
        let d3 = self.o2(axis, c, d, a);
        let d4 = self.o2(axis, c, d, b);
        if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
            return true;
        }
        (d1 == 0.0 && self.on_segment(axis, a, b, c))
            || (d2 == 0.0 && self.on_segment(axis, a, b, d))
            || (d3 == 0.0 && self.on_segment(axis, c, d, a))
            || (d4 == 0.0 && self.on_segment(axis, c, d, b))
    }

    /// Does the segment `p q` pass through the triangle `f` (closed, in
    /// its plane or across it)? A segment sharing a point with the triangle
    /// does only if it runs into its interior in the triangle's plane; a
    /// segment sharing an edge never does.
    fn seg_crosses_tri(&self, p: u32, q: u32, f: [u32; 3]) -> bool {
        let shared_p = f.iter().position(|&x| x == p);
        let shared_q = f.iter().position(|&x| x == q);
        match (shared_p, shared_q) {
            (Some(_), Some(_)) => false,
            (Some(i), None) | (None, Some(i)) => {
                let (s, o) = if shared_p.is_some() { (p, q) } else { (q, p) };
                if self.o4([f[0], f[1], f[2], o]) != 0.0 {
                    return false;
                }
                // in the plane: into the interior of the angle at `s`
                let axis = self.projection_axis(f);
                let (f1, f2) = (f[(i + 1) % 3], f[(i + 2) % 3]);
                let whole = self.o2(axis, s, f1, f2);
                self.o2(axis, s, f1, o) * whole > 0.0 && self.o2(axis, s, o, f2) * whole > 0.0
            }
            (None, None) => {
                let o1 = self.o4([f[0], f[1], f[2], p]);
                let o2 = self.o4([f[0], f[1], f[2], q]);
                if o1 == 0.0 && o2 == 0.0 {
                    let axis = self.projection_axis(f);
                    let inside = |x: u32| {
                        let a = self.o2(axis, f[0], f[1], x);
                        let b = self.o2(axis, f[1], f[2], x);
                        let c = self.o2(axis, f[2], f[0], x);
                        (a >= 0.0 && b >= 0.0 && c >= 0.0) || (a <= 0.0 && b <= 0.0 && c <= 0.0)
                    };
                    return inside(p)
                        || inside(q)
                        || (0..3).any(|k| self.segments_meet_2d(axis, p, q, f[k], f[(k + 1) % 3]));
                }
                if o1 * o2 >= 0.0 {
                    return false;
                }
                let s1 = self.o4([p, q, f[0], f[1]]);
                let s2 = self.o4([p, q, f[1], f[2]]);
                let s3 = self.o4([p, q, f[2], f[0]]);
                (s1 >= 0.0 && s2 >= 0.0 && s3 >= 0.0) || (s1 <= 0.0 && s2 <= 0.0 && s3 <= 0.0)
            }
        }
    }

    /// The score of a new edge: a front edge brought in, or an edge
    /// blocking the target face.
    fn edge_score(&self, tg: &Target, p: u32, q: u32) -> i32 {
        let mut s = 0;
        if tg.ce.contains(&sort2(p, q)) {
            s += GAIN;
        }
        if self.seg_crosses_tri(p, q, tg.face) {
            s -= 1;
        }
        s
    }

    /// The score of a new face: a front face brought in, or a face a
    /// missing edge of the target passes through.
    fn face_score(&self, tg: &Target, f: [u32; 3]) -> i32 {
        let mut s = 0;
        if tg.cf.contains(&sort3(f)) {
            s += GAIN;
        }
        for e in &tg.missing_edges {
            if self.seg_crosses_tri(e[0], e[1], f) {
                s -= 1;
            }
        }
        s
    }

    /// How much a face that goes away blocked the target: the missing
    /// edges through it.
    fn face_blocking(&self, tg: &Target, f: [u32; 3]) -> i32 {
        tg.missing_edges.iter().filter(|e| self.seg_crosses_tri(e[0], e[1], f)).count() as i32
    }

    /// The 2-3 flip of face `i` of tet `t`.
    fn plan_flip23(&self, t: u32, i: usize, tg: &Target) -> Option<Flip> {
        let f = self.face(t, i);
        let removed = self.face_blocking(tg, f);
        if tg.cf.contains(&sort3(f)) {
            return None;
        }
        let tet = &self.tets[t as usize];
        let n = tet.nb[i];
        if n == NONE {
            return None;
        }
        let a = tet.v[i];
        let b = self.tets[n as usize].v.into_iter().find(|x| !f.contains(x))?;
        let new = [[f[0], f[1], b, a], [f[1], f[2], b, a], [f[2], f[0], b, a]];
        let s0 = self.o4(new[0]);
        if s0 == 0.0 || new[1..].iter().any(|&x| self.o4(x) != s0) {
            return None;
        }
        let mut score = removed + self.edge_score(tg, a, b);
        for k in 0..3 {
            score += self.face_score(tg, [a, b, f[k]]);
        }
        let quality = new.iter().map(|&x| self.quality(x)).fold(f64::INFINITY, f64::min);
        Some(Flip { old: vec![t, n], new: new.to_vec(), score, quality, edge: false })
    }

    /// Removing edge `a b` (a tet with it is `t0`): the ring triangulation
    /// with the best score, then the best worst tet.
    fn plan_edge_removal(&self, a: u32, b: u32, t0: u32, tg: &Target) -> Option<Flip> {
        if tg.ce.contains(&sort2(a, b)) {
            return None;
        }
        let (tets, ring) = self.edge_ring(a, b, t0)?;
        let m = ring.len();
        if m < 3 {
            return None;
        }
        let sigma = self.o4([ring[0], ring[1], b, a]);
        if sigma == 0.0 {
            return None;
        }
        // the edge and the faces around it go away
        let removed = i32::from(self.seg_crosses_tri(a, b, tg.face))
            + if tg.missing_edges.is_empty() {
                0
            } else {
                ring.iter().map(|&r| self.face_blocking(tg, [a, b, r])).sum()
            };
        let tets_of = |i: usize, j: usize, k: usize| {
            let (vi, vj, vk) = (ring[i], ring[j], ring[k]);
            [[vi, vj, vk, a], [vi, vk, vj, b]]
        };
        // (score, worst quality) of the polygon i..j over its base i j
        const INVALID: (i32, f64) = (i32::MIN, f64::NEG_INFINITY);
        let mut best = vec![INVALID; m * m];
        let mut arg = vec![usize::MAX; m * m];
        let diag = |i: usize, j: usize| {
            self.edge_score(tg, ring[i], ring[j])
                + self.face_score(tg, [a, ring[i], ring[j]])
                + self.face_score(tg, [b, ring[i], ring[j]])
        };
        let sub = |best: &[(i32, f64)], i: usize, j: usize| {
            if j - i < 2 {
                (0, f64::INFINITY)
            } else {
                let (s, q) = best[i * m + j];
                if s == i32::MIN {
                    INVALID
                } else {
                    (s + diag(i, j), q)
                }
            }
        };
        for len in 2..m {
            for i in 0..m - len {
                let j = i + len;
                for k in i + 1..j {
                    let [ta, tb] = tets_of(i, k, j);
                    if self.o4(ta) != sigma || self.o4(tb) != sigma {
                        continue;
                    }
                    let (s1, q1) = sub(&best, i, k);
                    let (s2, q2) = sub(&best, k, j);
                    if s1 == i32::MIN || s2 == i32::MIN {
                        continue;
                    }
                    let s = s1 + s2 + self.face_score(tg, [ring[i], ring[k], ring[j]]);
                    let q = q1.min(q2).min(self.quality(ta)).min(self.quality(tb));
                    if (s, q) > best[i * m + j] {
                        best[i * m + j] = (s, q);
                        arg[i * m + j] = k;
                    }
                }
            }
        }
        let (score, quality) = best[m - 1];
        if score == i32::MIN {
            return None;
        }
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
        Some(Flip { old: tets, new, score: score + removed, quality, edge: true })
    }

    /// The flips towards the target face: removing an edge through the
    /// face, a 2-3 flip of a face a missing edge passes through, or removing
    /// an edge of such a face (when the 2-3 flip is not possible there).
    fn candidate_flips(&mut self, tg: &Target, buf: &mut Vec<u32>) -> Vec<Flip> {
        let mut near: Vec<u32> = Vec::new();
        for &v in &tg.face {
            self.star(v, buf);
            near.extend_from_slice(buf);
        }
        near.sort_unstable();
        near.dedup();
        let mut out = Vec::new();
        let mut seen_edges: HashSet<[u32; 2]> = HashSet::default();
        for &t in &near {
            let v = self.tets[t as usize].v;
            for i in 0..4 {
                for j in i + 1..4 {
                    let (p, q) = (v[i], v[j]);
                    if self.seg_crosses_tri(p, q, tg.face) && seen_edges.insert(sort2(p, q)) {
                        out.extend(self.plan_edge_removal(p, q, t, tg));
                    }
                }
            }
            if tg.missing_edges.is_empty() {
                continue;
            }
            for i in 0..4 {
                let f = self.face(t, i);
                if self.face_blocking(tg, f) == 0 {
                    continue;
                }
                out.extend(self.plan_flip23(t, i, tg));
                for k in 0..3 {
                    let (p, q) = (f[k], f[(k + 1) % 3]);
                    if seen_edges.insert(sort2(p, q)) {
                        out.extend(self.plan_edge_removal(p, q, t, tg));
                    }
                }
            }
        }
        out
    }

    /// The best of [`Self::candidate_flips`], if it scores above zero.
    fn best_flip(&mut self, tg: &Target, buf: &mut Vec<u32>) -> Option<Flip> {
        let mut best: Option<Flip> = None;
        for f in self.candidate_flips(tg, buf) {
            if f.better_than(&best) {
                best = Some(f);
            }
        }
        best.filter(|f| f.score > 0)
    }

    /// The front face `face`'s edges missing in the mesh.
    fn missing_edges(&mut self, face: [u32; 3], buf: &mut Vec<u32>) -> Vec<[u32; 2]> {
        (0..3).map(|k| [face[k], face[(k + 1) % 3]]).filter(|e| self.find_edge(e[0], e[1], buf).is_none()).collect()
    }

    /// When no single flip scores: a flip that scores nothing followed by
    /// one that does, the pair with the best score, then the best worst
    /// tet. The first flips are tried and undone. Applies the pair and
    /// returns the number of 2-3 flips and edge removals in it.
    fn lookahead(&mut self, tg: &Target, buf: &mut Vec<u32>) -> Option<[usize; 2]> {
        let mut firsts: Vec<(Vec<[u32; 4]>, Flip)> = self
            .candidate_flips(tg, buf)
            .into_iter()
            .filter(|f| f.score >= 0)
            .map(|f| (f.old.iter().map(|&t| self.tets[t as usize].v).collect(), f))
            .collect();
        firsts.sort_by(|a, b| b.1.quality.total_cmp(&a.1.quality));
        firsts.truncate(MAX_LOOKAHEAD);
        // tet numbers change with every flip: tets are named by their points
        let mut best: Option<(i32, f64, usize)> = None;
        for (k, (old, first)) in firsts.iter().enumerate() {
            let ids = self.apply(old, &first.new, buf)?;
            let missing_edges = self.missing_edges(tg.face, buf);
            let tg2 = Target { cf: tg.cf, ce: tg.ce, face: tg.face, missing_edges };
            if let Some(second) = self.best_flip(&tg2, buf) {
                let key = (first.score + second.score, first.quality.min(second.quality));
                if best.is_none_or(|b| key > (b.0, b.1)) {
                    best = Some((key.0, key.1, k));
                }
            }
            self.replace(&ids, old);
        }
        let (_, _, k) = best?;
        let (old, first) = &firsts[k];
        self.apply(old, &first.new, buf)?;
        let missing_edges = self.missing_edges(tg.face, buf);
        let tg2 = Target { cf: tg.cf, ce: tg.ce, face: tg.face, missing_edges };
        let second = self.best_flip(&tg2, buf)?;
        self.replace(&second.old, &second.new);
        let mut n = [0; 2];
        n[usize::from(first.edge)] += 1;
        n[usize::from(second.edge)] += 1;
        Some(n)
    }

    /// Replaces the tets `old` by `new`, which fill the same space.
    fn replace(&mut self, old: &[u32], new: &[[u32; 4]]) -> Vec<u32> {
        self.stamp += 1;
        let s = self.stamp;
        for &c in old {
            self.tet_mark[c as usize] = s;
        }
        let mut outer: HashMap<[u32; 3], (u32, u32)> = HashMap::default();
        for &c in old {
            for i in 0..4 {
                let n = self.tets[c as usize].nb[i];
                if n == NONE || self.tet_mark[n as usize] != s {
                    outer.insert(sort3(self.face(c, i)), (n, c));
                }
            }
        }
        let mut ids = Vec::with_capacity(new.len());
        for &t in new {
            let orient = self.o4(t);
            debug_assert!(orient != 0.0, "flat tet from a flip");
            ids.push(self.alloc(Tet { v: t, nb: [NONE; 4], orient, alive: true }));
        }
        let mut inner: HashMap<[u32; 3], (u32, usize)> = HashMap::default();
        for &id in &ids {
            for i in 0..4 {
                let key = sort3(self.face(id, i));
                if let Some((n, c)) = outer.remove(&key) {
                    self.tets[id as usize].nb[i] = n;
                    if n != NONE {
                        let nb = &mut self.tets[n as usize].nb;
                        let slot = nb.iter().position(|&x| x == c).expect("neighbour link");
                        nb[slot] = id;
                    }
                } else if let Some((o, oi)) = inner.remove(&key) {
                    self.tets[id as usize].nb[i] = o;
                    self.tets[o as usize].nb[oi] = id;
                } else {
                    inner.insert(key, (id, i));
                }
            }
        }
        debug_assert!(outer.is_empty() && inner.is_empty(), "flip does not fill the same space");
        for &c in old {
            self.tets[c as usize].alive = false;
            self.free.push(c);
        }
        for &id in &ids {
            for v in self.tets[id as usize].v {
                self.pt_tet[v as usize] = id;
            }
        }
        self.last = ids[0];
        ids
    }

    /// Recovers the front faces `faces` by flips (see the module
    /// documentation); returns the faces still missing.
    pub(crate) fn recover(&mut self, faces: &[[u32; 3]], stats: &mut RecoveryStats) -> Vec<[u32; 3]> {
        let cf: HashSet<[u32; 3]> = faces.iter().map(|&f| sort3(f)).collect();
        let ce: HashSet<[u32; 2]> =
            faces.iter().flat_map(|f| [sort2(f[0], f[1]), sort2(f[1], f[2]), sort2(f[2], f[0])]).collect();
        let mut buf = Vec::new();
        let mut missing: Vec<[u32; 3]> = Vec::new();
        for &f in faces {
            if !self.has_face(f, &mut buf) {
                missing.push(f);
            }
        }
        stats.faces = cf.len();
        stats.missing_before = missing.len();
        for _ in 0..MAX_ROUNDS {
            let mut progress = false;
            for &f in &missing {
                if f.iter().any(|&v| self.pt_tet[v as usize] == NONE) {
                    continue;
                }
                for _ in 0..MAX_FLIPS_PER_FACE {
                    if self.has_face(f, &mut buf) {
                        break;
                    }
                    let mut missing_edges = Vec::new();
                    for k in 0..3 {
                        let (p, q) = (f[k], f[(k + 1) % 3]);
                        if self.find_edge(p, q, &mut buf).is_none() {
                            missing_edges.push([p, q]);
                        }
                    }
                    let tg = Target { cf: &cf, ce: &ce, face: f, missing_edges };
                    if let Some(flip) = self.best_flip(&tg, &mut buf) {
                        self.replace(&flip.old, &flip.new);
                        if flip.edge {
                            stats.edge_removals += 1;
                        } else {
                            stats.flips23 += 1;
                        }
                    } else if let Some([f23, er]) = self.lookahead(&tg, &mut buf) {
                        stats.flips23 += f23;
                        stats.edge_removals += er;
                        stats.lookaheads += 1;
                    } else {
                        break;
                    }
                    progress = true;
                }
            }
            missing.retain(|&f| !self.has_face(f, &mut buf));
            if !progress || missing.is_empty() {
                break;
            }
        }
        stats.missing_after = missing.len();
        missing
    }

    /// The side of each live tet (in the order of [`Self::tets`]): tets
    /// meeting a face of `missing` are cut; the others form groups
    /// separated by the recovered front faces, outer if they hold a corner
    /// of the start tet, else by the side of the front faces they touch.
    pub(crate) fn classify(
        &mut self,
        faces: &[[u32; 3]],
        missing: &[[u32; 3]],
        start: [u32; 4],
        stats: &mut RecoveryStats,
    ) -> Vec<Side> {
        let live: Vec<u32> = (0..self.tets.len() as u32).filter(|&t| self.tets[t as usize].alive).collect();
        let mut index = vec![u32::MAX; self.tets.len()];
        for (k, &t) in live.iter().enumerate() {
            index[t as usize] = k as u32;
        }
        let mut side: Vec<Option<Side>> = vec![None; live.len()];

        // cut out the tets meeting a missing face
        let mut buf = Vec::new();
        let point = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
        for &f in missing {
            let tri = f.map(|v| point(self.pt(v)));
            let tri_ids = f.map(|v| v as i64);
            let mut stack: Vec<u32> = Vec::new();
            for &v in &f {
                self.star(v, &mut buf);
                stack.extend_from_slice(&buf);
            }
            let mut visited: HashSet<u32> = HashSet::default();
            while let Some(t) = stack.pop() {
                if !visited.insert(t) {
                    continue;
                }
                let tet = self.tets[t as usize];
                let pts = tet.v.map(|v| point(self.pt(v)));
                let tet_ids = tet.v.map(|v| v as i64);
                if netgen_gprim::geomtest3d::intersect_tet_triangle(
                    [&pts[0], &pts[1], &pts[2], &pts[3]],
                    [&tri[0], &tri[1], &tri[2]],
                    Some((&tet_ids, &tri_ids)),
                ) {
                    side[index[t as usize] as usize] = Some(Side::Cut);
                    stack.extend(tet.nb.iter().copied().filter(|&n| n != NONE));
                }
            }
        }
        stats.cut = side.iter().filter(|s| **s == Some(Side::Cut)).count();

        // the groups between recovered front faces
        let oriented: HashMap<[u32; 3], [u32; 3]> = faces.iter().map(|&f| (sort3(f), f)).collect();
        let mut group = vec![u32::MAX; live.len()];
        // per group: holds a start corner, touches with the apex on the
        // positive / negative side of a front face
        let mut groups: Vec<(bool, usize, usize)> = Vec::new();
        for k0 in 0..live.len() {
            if group[k0] != u32::MAX || side[k0] == Some(Side::Cut) {
                continue;
            }
            let g = groups.len() as u32;
            let mut info = (false, 0, 0);
            group[k0] = g;
            let mut stack = vec![k0];
            while let Some(k) = stack.pop() {
                let t = live[k];
                let tet = self.tets[t as usize];
                if tet.v.iter().any(|v| start.contains(v)) {
                    info.0 = true;
                }
                for i in 0..4 {
                    let f = self.face(t, i);
                    if let Some(of) = oriented.get(&sort3(f)) {
                        if self.o4([of[0], of[1], of[2], tet.v[i]]) > 0.0 {
                            info.1 += 1;
                        } else {
                            info.2 += 1;
                        }
                        continue;
                    }
                    let n = tet.nb[i];
                    if n == NONE {
                        continue;
                    }
                    let kn = index[n as usize] as usize;
                    if group[kn] == u32::MAX && side[kn] != Some(Side::Cut) {
                        group[kn] = g;
                        stack.push(kn);
                    }
                }
            }
            groups.push(info);
        }
        // the outer side of the front faces, from the groups at the corners
        let (pos, neg) = groups.iter().filter(|g| g.0).fold((0, 0), |(p, n), g| (p + g.1, n + g.2));
        let outer_positive = pos >= neg;
        let group_side: Vec<Side> = groups
            .iter()
            .map(|&(corner, p, n)| {
                let (out, inn) = if outer_positive { (p, n) } else { (n, p) };
                if out > 0 && inn > 0 {
                    stats.mixed += 1;
                }
                if corner || inn <= out {
                    Side::Outer
                } else {
                    Side::Inner
                }
            })
            .collect();
        side.iter()
            .zip(&group)
            .map(|(s, &g)| match s {
                Some(s) => *s,
                None => group_side[g as usize],
            })
            .collect()
    }
}
