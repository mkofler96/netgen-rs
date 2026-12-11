//! The Delaunay core of [`MeshingParameters::modern`](crate::params::MeshingParameters::modern):
//! Bowyer-Watson insertion in biased randomized insertion order (rounds
//! sorted along the Hilbert curve), point location by a visibility walk from
//! the last new tet, and exact orientation and insphere predicates.
//!
//! Compared with upstream's construction (circumsphere boxes in a box tree,
//! a prime-stride point order, tolerances and lists of co-spherical tets),
//! this needs no tolerances: every decision is an exact sign. Points that
//! coincide with an inserted point are skipped.

use netgen_gprim::fxhash::FxHashMap as HashMap;
use netgen_gprim::hilbert::{brio_order, SplitMix64};
use netgen_gprim::predicates::{insphere, orient3d};
use netgen_gprim::Point3;

mod recovery;
pub(crate) use recovery::{RecoveryStats, Side};

/// The faces of a tet, face `i` opposite vertex `i` (upstream's
/// `deltetfaces`). With this order `orient3d(face i, vertex i)` is minus the
/// tet's orientation.
const FACES: [[usize; 3]; 4] = [[1, 2, 3], [2, 0, 3], [0, 1, 3], [1, 0, 2]];
const NONE: u32 = u32::MAX;

#[derive(Clone, Copy, Debug)]
struct Tet {
    v: [u32; 4],
    /// neighbour across face `i`, or [`NONE`]
    nb: [u32; 4],
    /// sign of `orient3d(v0, v1, v2, v3)`
    orient: f64,
    alive: bool,
}

/// An incremental Delaunay tetrahedralization of points inside a start tet.
pub(crate) struct Tetrahedralization<'p> {
    pts: &'p [[f64; 3]],
    tets: Vec<Tet>,
    free: Vec<u32>,
    last: u32,
    rng: SplitMix64,
    /// insertion stamp per tet (in the cavity) and per point (on its boundary)
    tet_mark: Vec<u32>,
    pt_mark: Vec<u32>,
    stamp: u32,
    cavity: Vec<u32>,
    boundary: Vec<(u32, usize)>,
    edges: HashMap<[u32; 2], (u32, usize)>,
    /// a live tet at each inserted point, [`NONE`] for the others
    pt_tet: Vec<u32>,
    /// points inserted into the tets holding them only
    pub(crate) fallback_inserts: usize,
}

impl<'p> Tetrahedralization<'p> {
    /// The start tet `start` (indices into `pts`), which must contain every
    /// point inserted later.
    pub(crate) fn new(pts: &'p [[f64; 3]], start: [u32; 4]) -> Self {
        let p = |i: u32| &pts[i as usize];
        let orient = orient3d(p(start[0]), p(start[1]), p(start[2]), p(start[3]));
        assert!(orient != 0.0, "flat start tet");
        Self {
            pts,
            tets: vec![Tet { v: start, nb: [NONE; 4], orient, alive: true }],
            free: Vec::new(),
            last: 0,
            rng: SplitMix64::new(0x7761_6c6b), // "walk"
            tet_mark: vec![0],
            pt_mark: vec![0; pts.len()],
            stamp: 0,
            cavity: Vec::new(),
            boundary: Vec::new(),
            edges: HashMap::default(),
            fallback_inserts: 0,
            pt_tet: {
                let mut v = vec![NONE; pts.len()];
                for &i in &start {
                    v[i as usize] = 0;
                }
                v
            },
        }
    }

    fn pt(&self, i: u32) -> &[f64; 3] {
        &self.pts[i as usize]
    }

    fn face(&self, t: u32, i: usize) -> [u32; 3] {
        let v = &self.tets[t as usize].v;
        [v[FACES[i][0]], v[FACES[i][1]], v[FACES[i][2]]]
    }

    fn orient_face(&self, f: [u32; 3], p: &[f64; 3]) -> f64 {
        orient3d(self.pt(f[0]), self.pt(f[1]), self.pt(f[2]), p)
    }

    /// Is point `pi` inside the circumsphere of `t`? Ties (co-spherical
    /// points) are broken by a symbolic perturbation, as in CGAL
    /// (Devillers and Teillaud, "Perturbations for Delaunay and weighted
    /// Delaunay 3D triangulations"): each point is lifted by an
    /// infinitesimal that grows with its lexicographic order, so the
    /// triangulation is the Delaunay triangulation of points in general
    /// position. Its cavities are then star-shaped from the new point, with
    /// no flat face on their boundary, even for the many co-circular points
    /// of a structured surface mesh on a plane.
    fn in_sphere(&self, t: u32, pi: u32) -> bool {
        let tet = &self.tets[t as usize];
        let v = |k: usize| self.pt(tet.v[k]);
        let p = self.pt(pi);
        let s = insphere(v(0), v(1), v(2), v(3), p) * tet.orient;
        if s != 0.0 {
            return s > 0.0;
        }
        let mut order = [tet.v[0], tet.v[1], tet.v[2], tet.v[3], pi];
        order.sort_unstable_by(|&a, &b| {
            let (pa, pb) = (self.pt(a), self.pt(b));
            pb[0].total_cmp(&pa[0]).then(pb[1].total_cmp(&pa[1])).then(pb[2].total_cmp(&pa[2])).then(b.cmp(&a))
        });
        // the leading terms of the perturbed determinant, largest first:
        // two are enough as the tet is not flat
        for &q in &order[..2] {
            if q == pi {
                return false;
            }
            let k = tet.v.iter().position(|&w| w == q).unwrap_or_else(|| unreachable!());
            let w = |j: usize| if j == k { p } else { v(j) };
            let o = orient3d(w(0), w(1), w(2), w(3));
            if o != 0.0 {
                // inside if p is on v_k's side of the face opposite v_k
                return o * tet.orient > 0.0;
            }
        }
        false
    }

    /// The tet containing `p` (on its boundary or inside), walking from the
    /// last new tet across faces that have `p` outside, starting at a random
    /// face each step so the walk can't cycle.
    fn locate(&mut self, p: &[f64; 3]) -> Option<u32> {
        let mut t = self.last;
        'walk: loop {
            let r = self.rng.below(4);
            let orient = self.tets[t as usize].orient;
            for j in 0..4 {
                let i = (r + j) & 3;
                // outside face i: on the other side than vertex i, whose
                // orientation against the face is -orient
                if self.orient_face(self.face(t, i), p) * orient > 0.0 {
                    let n = self.tets[t as usize].nb[i];
                    if n == NONE {
                        return None;
                    }
                    t = n;
                    continue 'walk;
                }
            }
            return Some(t);
        }
    }

    fn alloc(&mut self, tet: Tet) -> u32 {
        if let Some(i) = self.free.pop() {
            self.tets[i as usize] = tet;
            i
        } else {
            self.tets.push(tet);
            self.tet_mark.push(0);
            (self.tets.len() - 1) as u32
        }
    }

    /// Inserts point `pi`; `false` if it is left out (it coincides with a
    /// point already there, or lies outside the start tet).
    pub(crate) fn insert(&mut self, pi: u32) -> bool {
        let p = *self.pt(pi);
        let Some(t0) = self.locate(&p) else {
            return false;
        };
        // a point in the closed tet but on its sphere is one of its vertices
        {
            let tet = &self.tets[t0 as usize];
            let v = |k: usize| self.pt(tet.v[k]);
            if insphere(v(0), v(1), v(2), v(3), &p) * tet.orient <= 0.0 {
                return false;
            }
        }
        self.stamp += 1;
        let stamp = self.stamp;

        // the cavity: tets whose circumsphere strictly contains p
        self.cavity.clear();
        self.cavity.push(t0);
        self.tet_mark[t0 as usize] = stamp;
        let mut k = 0;
        while k < self.cavity.len() {
            let c = self.cavity[k];
            k += 1;
            for i in 0..4 {
                let n = self.tets[c as usize].nb[i];
                if n != NONE && self.tet_mark[n as usize] != stamp && self.in_sphere(n, pi) {
                    self.tet_mark[n as usize] = stamp;
                    self.cavity.push(n);
                }
            }
        }

        // its boundary; with the perturbed insphere test the cavity is
        // star-shaped from p, so this fails only if the triangulation is no
        // longer Delaunay
        if !self.close_cavity(&p, stamp) {
            // a safety net, not reached on any mesh tried: only the tets
            // holding p are split, and p's surroundings stay slightly
            // non-Delaunay
            self.unmark_cavity();
            self.stamp += 1;
            let stamp = self.stamp;
            self.cavity.push(t0);
            self.tet_mark[t0 as usize] = stamp;
            let mut k = 0;
            while k < self.cavity.len() {
                let c = self.cavity[k];
                k += 1;
                for i in 0..4 {
                    let n = self.tets[c as usize].nb[i];
                    if n != NONE && self.tet_mark[n as usize] != stamp && self.holds(n, &p) {
                        self.tet_mark[n as usize] = stamp;
                        self.cavity.push(n);
                    }
                }
            }
            self.fallback_inserts += 1;
            if !self.close_cavity(&p, stamp) {
                self.unmark_cavity();
                return false;
            }
        }

        // new tets on the boundary faces; the cavity's slots are freed only
        // afterwards, so a new tet never takes the number of a cavity tet
        // that an outer neighbour still refers to
        let boundary = std::mem::take(&mut self.boundary);
        let created: Vec<([u32; 3], f64, u32, u32)> = boundary
            .iter()
            .map(|&(c, i)| {
                let f = self.face(c, i);
                (f, self.orient_face(f, &p), self.tets[c as usize].nb[i], c)
            })
            .collect();
        let mut new_ids = Vec::with_capacity(created.len());
        for &(f, orient, outer, c) in &created {
            let id = self.alloc(Tet { v: [f[0], f[1], f[2], pi], nb: [NONE, NONE, NONE, outer], orient, alive: true });
            if outer != NONE {
                let on = &mut self.tets[outer as usize].nb;
                let slot = on.iter().position(|&x| x == c).expect("neighbour link");
                on[slot] = id;
            }
            new_ids.push(id);
            for &v in &[f[0], f[1], f[2], pi] {
                self.pt_tet[v as usize] = id;
            }
        }
        self.edges.clear();
        for &id in &new_ids {
            let v = self.tets[id as usize].v;
            // face j (j < 3) holds p and the boundary edge without v[j]
            for j in 0..3 {
                let (a, b) = match j {
                    0 => (v[1], v[2]),
                    1 => (v[0], v[2]),
                    _ => (v[0], v[1]),
                };
                let key = if a < b { [a, b] } else { [b, a] };
                if let Some((other, oj)) = self.edges.remove(&key) {
                    self.tets[id as usize].nb[j] = other;
                    self.tets[other as usize].nb[oj] = id;
                } else {
                    self.edges.insert(key, (id, j));
                }
            }
        }
        debug_assert!(self.edges.is_empty(), "cavity boundary not closed");
        for k in 0..self.cavity.len() {
            let c = self.cavity[k];
            self.tets[c as usize].alive = false;
            self.free.push(c);
        }
        self.cavity.clear();
        self.boundary = boundary;
        self.last = *new_ids.last().expect("a cavity has faces");
        true
    }

    /// Does the closed tet `t` hold `p`?
    fn holds(&self, t: u32, p: &[f64; 3]) -> bool {
        let orient = self.tets[t as usize].orient;
        (0..4).all(|i| self.orient_face(self.face(t, i), p) * orient <= 0.0)
    }

    /// Grows the cavity (tets marked `stamp`) until `p` sees each of its
    /// boundary faces, collected in `self.boundary`: when a face is flat or
    /// turned away, the tet behind it joins. `false` if the cavity can't be
    /// closed this way: it would reach past the start tet or swallow a point.
    fn close_cavity(&mut self, p: &[f64; 3], stamp: u32) -> bool {
        'grow: loop {
            self.boundary.clear();
            for k in 0..self.cavity.len() {
                let c = self.cavity[k];
                for i in 0..4 {
                    let n = self.tets[c as usize].nb[i];
                    if n != NONE && self.tet_mark[n as usize] == stamp {
                        continue;
                    }
                    let f = self.face(c, i);
                    let visible = self.orient_face(f, p) * self.tets[c as usize].orient < 0.0;
                    if visible {
                        self.boundary.push((c, i));
                    } else if n == NONE {
                        return false;
                    } else {
                        self.tet_mark[n as usize] = stamp;
                        self.cavity.push(n);
                        continue 'grow;
                    }
                }
            }
            break;
        }
        // every point of the cavity must stay on its boundary
        self.stamp_boundary_points(stamp);
        !self.cavity.iter().any(|&c| self.tets[c as usize].v.iter().any(|&v| self.pt_mark[v as usize] != stamp))
    }

    fn stamp_boundary_points(&mut self, stamp: u32) {
        for k in 0..self.boundary.len() {
            let (c, i) = self.boundary[k];
            for v in self.face(c, i) {
                self.pt_mark[v as usize] = stamp;
            }
        }
    }

    fn unmark_cavity(&mut self) {
        for &c in &self.cavity {
            self.tet_mark[c as usize] = 0;
        }
        self.cavity.clear();
    }

    /// The tets, as point index quadruples.
    pub(crate) fn tets(&self) -> Vec<[u32; 4]> {
        self.tets.iter().filter(|t| t.alive).map(|t| t.v).collect()
    }
}

/// The Delaunay tetrahedralization of the points `insert` (indices into
/// `pts`) inside the start tet `start`, inserted in BRIO order. Returns the
/// tets (including those at the start tet's corners).
#[cfg(test)]
pub(crate) fn tetrahedralize(pts: &[[f64; 3]], start: [u32; 4], insert: &[u32]) -> Vec<[u32; 4]> {
    let coords: Vec<Point3> = insert
        .iter()
        .map(|&i| {
            let p = pts[i as usize];
            Point3::new(p[0], p[1], p[2])
        })
        .collect();
    let mut tr = Tetrahedralization::new(pts, start);
    for k in brio_order(&coords) {
        tr.insert(insert[k]);
    }
    // the perturbed insphere test keeps every cavity star-shaped
    assert_eq!(tr.fallback_inserts, 0, "fallback insertions");
    let tets = tr.tets();
    for t in &tets {
        let p = |k: usize| &pts[t[k] as usize];
        assert!(orient3d(p(0), p(1), p(2), p(3)) != 0.0, "flat tet {t:?}");
    }
    tets
}

/// [`tetrahedralize`], then the front faces `faces` recovered by flips and
/// the tets classified against them: the inner tets.
pub(crate) fn tetrahedralize_recover(
    pts: &[[f64; 3]],
    start: [u32; 4],
    insert: &[u32],
    faces: &[[u32; 3]],
) -> (Vec<[u32; 4]>, RecoveryStats) {
    let coords: Vec<Point3> = insert
        .iter()
        .map(|&i| {
            let p = pts[i as usize];
            Point3::new(p[0], p[1], p[2])
        })
        .collect();
    let mut tr = Tetrahedralization::new(pts, start);
    for k in brio_order(&coords) {
        tr.insert(insert[k]);
    }
    let mut stats = RecoveryStats { fallback_inserts: tr.fallback_inserts, ..RecoveryStats::default() };
    let missing = tr.recover(faces, &mut stats);
    let sides = tr.classify(faces, &missing, start, &mut stats);
    let inner = tr.tets().into_iter().zip(sides).filter(|(_, s)| *s == Side::Inner).map(|(t, _)| t).collect();
    (inner, stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_delaunay(pts: &[[f64; 3]], tets: &[[u32; 4]]) {
        for t in tets {
            let p = |k: usize| &pts[t[k] as usize];
            let o = orient3d(p(0), p(1), p(2), p(3));
            assert!(o != 0.0, "flat tet {t:?}");
            for (i, q) in pts.iter().enumerate() {
                if t.contains(&(i as u32)) {
                    continue;
                }
                assert!(insphere(p(0), p(1), p(2), p(3), q) * o <= 0.0, "point {i} inside the sphere of {t:?}");
            }
        }
    }

    fn start_tet(pts: &mut Vec<[f64; 3]>) -> [u32; 4] {
        let n = pts.len() as u32;
        pts.extend([
            [-100.0, -100.0, -100.0],
            [300.0, -100.0, -100.0],
            [-100.0, 300.0, -100.0],
            [-100.0, -100.0, 300.0],
        ]);
        [n, n + 1, n + 2, n + 3]
    }

    #[test]
    fn random_points_give_a_delaunay_mesh() {
        let mut rng = SplitMix64::new(1);
        let mut pts: Vec<[f64; 3]> =
            (0..300).map(|_| std::array::from_fn(|_| (rng.next_u64() % 1_000_000) as f64 / 1e5)).collect();
        let insert: Vec<u32> = (0..pts.len() as u32).collect();
        let start = start_tet(&mut pts);
        let tets = tetrahedralize(&pts, start, &insert);
        check_delaunay(&pts, &tets);
        // every point is used
        for i in &insert {
            assert!(tets.iter().any(|t| t.contains(i)), "point {i} missing");
        }
    }

    #[test]
    fn grid_points_are_co_spherical_and_still_work() {
        // a cubic grid: eight points on every cell's sphere
        let mut pts: Vec<[f64; 3]> = Vec::new();
        for i in 0..5 {
            for j in 0..5 {
                for k in 0..5 {
                    pts.push([f64::from(i), f64::from(j), f64::from(k)]);
                }
            }
        }
        // a duplicate
        pts.push([2.0, 2.0, 2.0]);
        let insert: Vec<u32> = (0..pts.len() as u32).collect();
        let start = start_tet(&mut pts);
        let tets = tetrahedralize(&pts, start, &insert);
        check_delaunay(&pts, &tets);
        for i in 0..125u32 {
            assert!(tets.iter().any(|t| t.contains(&i)), "point {i} missing");
        }
        // the volume is the start tet's
        let vol = |t: &[u32; 4]| {
            let p = |k: usize| pts[t[k] as usize];
            let a = [p(1)[0] - p(0)[0], p(1)[1] - p(0)[1], p(1)[2] - p(0)[2]];
            let b = [p(2)[0] - p(0)[0], p(2)[1] - p(0)[1], p(2)[2] - p(0)[2]];
            let c = [p(3)[0] - p(0)[0], p(3)[1] - p(0)[1], p(3)[2] - p(0)[2]];
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                .abs()
                / 6.0
        };
        let total: f64 = tets.iter().map(vol).sum();
        let whole = vol(&start);
        assert!((total - whole).abs() < 1e-6 * whole, "{total} vs {whole}");
    }

    /// The surface of the unit box, `n` by `n` squares a side, each cut by
    /// a diagonal in alternating directions, oriented outwards, and points
    /// inside: the Delaunay mesh of the co-spherical grid misses many of
    /// these faces; all come back, and the inner tets fill the box.
    #[test]
    fn box_surface_is_recovered() {
        let n = 6usize;
        let mut pts: Vec<[f64; 3]> = Vec::new();
        let mut index: std::collections::HashMap<[usize; 3], u32> = std::collections::HashMap::new();
        let mut id = |c: [usize; 3], pts: &mut Vec<[f64; 3]>| {
            *index.entry(c).or_insert_with(|| {
                pts.push(c.map(|x| x as f64 / n as f64));
                (pts.len() - 1) as u32
            })
        };
        let mut faces = Vec::new();
        for d in 0..3 {
            let (a, b) = ((d + 1) % 3, (d + 2) % 3);
            for side in [0, n] {
                for i in 0..n {
                    for j in 0..n {
                        let mut corner = |di: usize, dj: usize, pts: &mut Vec<[f64; 3]>| {
                            let mut c = [0; 3];
                            c[d] = side;
                            c[a] = i + di;
                            c[b] = j + dj;
                            id(c, pts)
                        };
                        let (c00, c10, c11, c01) = (
                            corner(0, 0, &mut pts),
                            corner(1, 0, &mut pts),
                            corner(1, 1, &mut pts),
                            corner(0, 1, &mut pts),
                        );
                        let mut tris = if (i + j) % 2 == 0 {
                            [[c00, c10, c11], [c00, c11, c01]]
                        } else {
                            [[c00, c10, c01], [c10, c11, c01]]
                        };
                        if side == 0 {
                            for t in &mut tris {
                                t.swap(1, 2);
                            }
                        }
                        faces.extend(tris);
                    }
                }
            }
        }
        let mut rng = SplitMix64::new(3);
        for _ in 0..150 {
            pts.push(std::array::from_fn(|_| 0.1 + 0.8 * (rng.next_u64() % 1_000_000) as f64 / 1e6));
        }
        let insert: Vec<u32> = (0..pts.len() as u32).collect();
        let start = start_tet(&mut pts);
        let (inner, stats) = tetrahedralize_recover(&pts, start, &insert, &faces);
        assert!(stats.missing_before > 0, "{stats:?}");
        assert_eq!(stats.missing_after, 0, "{stats:?}");
        assert_eq!(stats.cut, 0, "{stats:?}");
        let vol = |t: &[u32; 4]| {
            let p = |k: usize| pts[t[k] as usize];
            let e: [[f64; 3]; 3] = std::array::from_fn(|k| std::array::from_fn(|i| p(k + 1)[i] - p(0)[i]));
            (e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0])
                + e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]))
                .abs()
                / 6.0
        };
        let total: f64 = inner.iter().map(vol).sum();
        assert!((total - 1.0).abs() < 1e-12, "{total}");
        // every surface triangle is a face of exactly one inner tet
        let mut count: std::collections::HashMap<[u32; 3], usize> = std::collections::HashMap::new();
        for t in &inner {
            for k in 0..4 {
                let mut f = [t[(k + 1) % 4], t[(k + 2) % 4], t[(k + 3) % 4]];
                f.sort_unstable();
                *count.entry(f).or_insert(0) += 1;
            }
        }
        for f in &faces {
            let mut f = *f;
            f.sort_unstable();
            assert_eq!(count.get(&f), Some(&1), "face {f:?}");
        }
    }
}
