//! Frontal-Delaunay meshing of a face in its parameters, for
//! [`MeshingParameters::modern`](crate::params::MeshingParameters::modern)
//! (Rebay, "Efficient Unstructured Mesh Generation by Means of Delaunay
//! Triangulation and Bowyer-Watson Algorithm", 1993; the frontal variant
//! with a surface metric as in gmsh's "Frontal-Delaunay").
//!
//! Distances are measured in the metric `M = J^T J / h^2` of the surface
//! (`J` its parameter derivatives, `h` the mesh size), in which the ideal
//! triangle is equilateral with unit sides. The boundary points are
//! triangulated (Delaunay in the metric, decided per edge in the metric of
//! its points), the boundary segments recovered by flips (Sloan's
//! algorithm), the triangles inside the boundary found by a flood fill.
//! Then, from the boundary inwards, the largest triangle next to a
//! finished one (or to the boundary) gets a new point where the triangle on
//! that edge would be equilateral with the wanted size, inserted by flips,
//! until every triangle is small enough. Orientation tests are exact;
//! points are placed in floating point, the same on every platform.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

use netgen_gprim::predicates::orient3d;

const NONE: u32 = u32::MAX;
/// Triangles with a circumradius below this (in the metric) are finished;
/// the equilateral triangle of unit sides has `1 / sqrt(3)`.
const ACCEPT: f64 = 0.5 * std::f64::consts::SQRT_2;
/// New points keep at least this distance (in the metric) from the points
/// of the triangle they fall into.
const MIN_DIST: f64 = 0.5;
/// New points keep at least this distance (in the metric) from the
/// boundary segments of the triangles they fall into: Rebay's point for an
/// edge of a right triangle is the midpoint of its hypotenuse, which may be
/// a boundary segment.
const MIN_SEGMENT_DIST: f64 = 0.25;

/// A symmetric positive definite 2x2 metric `[m00, m01, m11]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Metric(pub [f64; 3]);

impl Metric {
    /// The metric `J^T J / h^2` of a surface with derivatives `du`, `dv`
    /// and mesh size `h`, made positive definite where the surface is
    /// degenerate.
    #[must_use]
    pub fn of_surface(du: [f64; 3], dv: [f64; 3], h: f64) -> Self {
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let (e, f, g) = (dot(du, du), dot(du, dv), dot(dv, dv));
        let eps = 1e-12 * (e + g) + 1e-300;
        let h2 = h * h;
        Metric([(e + eps) / h2, f / h2, (g + eps) / h2])
    }

    fn mean(ms: &[Metric]) -> Metric {
        let mut s = [0.0; 3];
        for m in ms {
            for k in 0..3 {
                s[k] += m.0[k];
            }
        }
        let n = ms.len() as f64;
        Metric(s.map(|x| x / n))
    }

    /// The upper triangular `R` with `M = R^T R`, as `[r00, r01, r11]`.
    fn factor(&self) -> [f64; 3] {
        let [a, b, c] = self.0;
        let r00 = a.sqrt();
        let r01 = b / r00;
        let r11 = (c - r01 * r01).max(1e-12 * c).sqrt();
        [r00, r01, r11]
    }
}

fn apply(r: &[f64; 3], x: [f64; 2]) -> [f64; 2] {
    [r[0] * x[0] + r[1] * x[1], r[2] * x[1]]
}

fn apply_inv(r: &[f64; 3], y: [f64; 2]) -> [f64; 2] {
    let x1 = y[1] / r[2];
    [(y[0] - r[1] * x1) / r[0], x1]
}

/// Exact 2D orientation: positive if `a b c` turn counterclockwise.
fn orient2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    -orient3d(&[a[0], a[1], 0.0], &[b[0], b[1], 0.0], &[c[0], c[1], 0.0], &[0.0, 0.0, 1.0])
}

/// The circumcenter of `a b c` (offsets from `a`) and the squared radius.
fn circumcircle(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> ([f64; 2], f64) {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let (cx, cy) = (c[0] - a[0], c[1] - a[1]);
    let d = 2.0 * (bx * cy - by * cx);
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let ux = (cy * b2 - by * c2) / d;
    let uy = (bx * c2 - cx * b2) / d;
    ([a[0] + ux, a[1] + uy], ux * ux + uy * uy)
}

#[derive(Clone, Copy, Debug)]
struct Tri {
    /// counterclockwise in the parameters
    v: [u32; 3],
    /// neighbour across edge `i` (opposite `v[i]`), or [`NONE`]
    nb: [u32; 3],
    /// edge `i` is a boundary segment
    con: [bool; 3],
    alive: bool,
    inner: bool,
    accepted: bool,
    radius: f64,
    generation: u32,
}

/// Why a face could not be meshed this way.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FrontalError(pub &'static str);

/// A face to mesh: its boundary points in the parameters with their
/// metrics, and the directed boundary segments (the face on their left in
/// space, as netgen's segments are).
pub struct FrontalInput<'a> {
    /// boundary points (u, v)
    pub uv: Vec<[f64; 2]>,
    /// directed segments, indices into `uv`
    pub segments: Vec<[u32; 2]>,
    /// the metric at a parameter point
    pub metric: &'a dyn Fn([f64; 2]) -> Metric,
}

/// The mesh of a face: all points in the parameters (the boundary points
/// first) and triangles, each containing the boundary segments it touches
/// in their direction.
#[derive(Clone, Debug, Default)]
pub struct FrontalMesh {
    /// points (u, v), the input points first
    pub uv: Vec<[f64; 2]>,
    /// triangles
    pub triangles: Vec<[u32; 3]>,
}

struct Mesher<'a> {
    uv: Vec<[f64; 2]>,
    m: Vec<Metric>,
    tris: Vec<Tri>,
    free: Vec<u32>,
    /// a live triangle at each point
    vt: Vec<u32>,
    metric: &'a dyn Fn([f64; 2]) -> Metric,
    walk_rot: usize,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Loc {
    Inside,
    OnEdge(usize),
    OnVertex,
}

/// A heap entry: the triangle with the largest radius first.
#[derive(PartialEq)]
struct Entry(f64, u32, u32);

impl Eq for Entry {}

impl PartialOrd for Entry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Entry {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0).then(other.1.cmp(&self.1))
    }
}

impl Mesher<'_> {
    fn p(&self, i: u32) -> [f64; 2] {
        self.uv[i as usize]
    }

    fn o2(&self, a: u32, b: u32, c: u32) -> f64 {
        orient2(self.p(a), self.p(b), self.p(c))
    }

    fn edge(&self, t: u32, i: usize) -> (u32, u32) {
        let v = &self.tris[t as usize].v;
        (v[(i + 1) % 3], v[(i + 2) % 3])
    }

    /// The circumradius of `t` in the mean metric of its points.
    fn radius(&self, v: [u32; 3]) -> f64 {
        let r = Metric::mean(&v.map(|i| self.m[i as usize])).factor();
        let q = v.map(|i| apply(&r, self.p(i)));
        circumcircle(q[0], q[1], q[2]).1.sqrt()
    }

    /// Is `d` inside the circumcircle of the counterclockwise `a b c`, in
    /// the mean metric of the four points (with a margin against cycles)?
    fn in_circle(&self, a: u32, b: u32, c: u32, d: u32) -> bool {
        let r = Metric::mean(&[a, b, c, d].map(|i| self.m[i as usize])).factor();
        let [pa, pb, pc, pd] = [a, b, c, d].map(|i| apply(&r, self.p(i)));
        let (adx, ady) = (pa[0] - pd[0], pa[1] - pd[1]);
        let (bdx, bdy) = (pb[0] - pd[0], pb[1] - pd[1]);
        let (cdx, cdy) = (pc[0] - pd[0], pc[1] - pd[1]);
        let (al, bl, cl) = (adx * adx + ady * ady, bdx * bdx + bdy * bdy, cdx * cdx + cdy * cdy);
        let det = al * (bdx * cdy - bdy * cdx) + bl * (cdx * ady - cdy * adx) + cl * (adx * bdy - ady * bdx);
        let perm = al * ((bdx * cdy).abs() + (bdy * cdx).abs())
            + bl * ((cdx * ady).abs() + (cdy * adx).abs())
            + cl * ((adx * bdy).abs() + (ady * bdx).abs());
        det > 1e-10 * perm
    }

    fn alloc(&mut self, t: Tri) -> u32 {
        if let Some(i) = self.free.pop() {
            let generation = self.tris[i as usize].generation + 1;
            self.tris[i as usize] = Tri { generation, ..t };
            i
        } else {
            self.tris.push(t);
            (self.tris.len() - 1) as u32
        }
    }

    /// Replaces the triangles `old` by the counterclockwise `new`, which
    /// cover the same region; returns the new triangles' numbers.
    fn replace(&mut self, old: &[u32], new: &[[u32; 3]]) -> Vec<u32> {
        let inner = self.tris[old[0] as usize].inner;
        // the region's boundary edges: (from, to) as in the old triangle,
        // the triangle outside and whether it is a segment
        let mut outer: Vec<(u32, u32, u32, bool, u32)> = Vec::with_capacity(old.len() + 2);
        for &t in old {
            for i in 0..3 {
                let n = self.tris[t as usize].nb[i];
                if n == NONE || !old.contains(&n) {
                    let (a, b) = self.edge(t, i);
                    outer.push((a, b, n, self.tris[t as usize].con[i], t));
                }
            }
        }
        let ids: Vec<u32> = new
            .iter()
            .map(|&v| {
                let radius = if inner { self.radius(v) } else { f64::INFINITY };
                self.alloc(Tri {
                    v,
                    nb: [NONE; 3],
                    con: [false; 3],
                    alive: true,
                    inner,
                    accepted: inner && radius < ACCEPT,
                    radius,
                    generation: 0,
                })
            })
            .collect();
        for (k, &id) in ids.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = self.edge(id, i);
                if let Some(&(_, _, n, con, t)) = outer.iter().find(|o| o.0 == a && o.1 == b) {
                    self.tris[id as usize].nb[i] = n;
                    self.tris[id as usize].con[i] = con;
                    if n != NONE {
                        let nb = &mut self.tris[n as usize].nb;
                        if let Some(slot) = nb.iter().position(|&x| x == t) {
                            nb[slot] = id;
                        }
                    }
                } else {
                    let other = ids.iter().enumerate().find_map(|(k2, &o)| {
                        (k2 != k).then(|| (0..3).find(|&j| self.edge(o, j) == (b, a)).map(|j| (o, j))).flatten()
                    });
                    if let Some((o, j)) = other {
                        self.tris[id as usize].nb[i] = o;
                        self.tris[o as usize].nb[j] = id;
                    }
                }
            }
        }
        for &t in old {
            self.tris[t as usize].alive = false;
            self.free.push(t);
        }
        for &id in &ids {
            for v in self.tris[id as usize].v {
                self.vt[v as usize] = id;
            }
        }
        ids
    }

    /// The triangle holding `p`, walking from `t` (not across boundary
    /// segments if `keep_inside`).
    fn locate(&mut self, p: [f64; 2], mut t: u32, keep_inside: bool) -> Option<(u32, Loc)> {
        let limit = 4 * self.tris.len() + 100;
        for _ in 0..limit {
            self.walk_rot = (self.walk_rot + 1) % 3;
            let tri = self.tris[t as usize];
            let mut zeros = 0;
            let mut zero_edge = 0;
            let mut moved = false;
            for k in 0..3 {
                let i = (self.walk_rot + k) % 3;
                let (a, b) = self.edge(t, i);
                let o = orient2(self.p(a), self.p(b), p);
                if o < 0.0 {
                    if tri.nb[i] == NONE || (keep_inside && tri.con[i]) {
                        return None;
                    }
                    t = tri.nb[i];
                    moved = true;
                    break;
                }
                if o == 0.0 {
                    zeros += 1;
                    zero_edge = i;
                }
            }
            if !moved {
                return Some((
                    t,
                    match zeros {
                        0 => Loc::Inside,
                        1 => Loc::OnEdge(zero_edge),
                        _ => Loc::OnVertex,
                    },
                ));
            }
        }
        None
    }

    /// Inserts point `pi` (its parameters in `uv` already) by splitting the
    /// triangle or edge holding it and flipping; `None` (nothing changed)
    /// if it falls on a point, on a boundary segment, or (with
    /// `keep_inside`) outside the boundary. Returns the triangles made.
    fn insert(&mut self, pi: u32, start: u32, keep_inside: bool) -> Option<Vec<u32>> {
        let p = self.p(pi);
        let (t, loc) = self.locate(p, start, keep_inside)?;
        if keep_inside && !self.tris[t as usize].inner {
            return None;
        }
        let tri = self.tris[t as usize];
        let new = match loc {
            Loc::OnVertex => return None,
            Loc::Inside => {
                let [a, b, c] = tri.v;
                if keep_inside
                    && ([a, b, c].iter().any(|&x| self.metric_dist(x, pi) < MIN_DIST) || self.near_segment(t, pi))
                {
                    return None;
                }
                self.replace(&[t], &[[pi, b, c], [a, pi, c], [a, b, pi]])
            }
            Loc::OnEdge(i) => {
                if tri.con[i] {
                    return None;
                }
                let n = tri.nb[i];
                if n == NONE {
                    return None;
                }
                let x = tri.v[i];
                let (a, b) = self.edge(t, i);
                let j = (0..3).find(|&j| self.edge(n, j) == (b, a))?;
                let y = self.tris[n as usize].v[j];
                if keep_inside
                    && ([a, b, x, y].iter().any(|&q| self.metric_dist(q, pi) < MIN_DIST)
                        || self.near_segment(t, pi)
                        || self.near_segment(n, pi))
                {
                    return None;
                }
                self.replace(&[t, n], &[[x, a, pi], [x, pi, b], [y, b, pi], [y, pi, a]])
            }
        };
        let mut made = new.clone();
        let mut stack = new;
        let mut flips = 0;
        while let Some(t) = stack.pop() {
            if !self.tris[t as usize].alive {
                continue;
            }
            let tri = self.tris[t as usize];
            let Some(i) = tri.v.iter().position(|&x| x == pi) else {
                continue;
            };
            let n = tri.nb[i];
            if n == NONE || tri.con[i] || self.tris[n as usize].inner != tri.inner {
                continue;
            }
            let (a, b) = self.edge(t, i);
            let Some(j) = (0..3).find(|&j| self.edge(n, j) == (b, a)) else {
                continue;
            };
            let y = self.tris[n as usize].v[j];
            if !self.in_circle(pi, a, b, y) || self.o2(pi, a, y) <= 0.0 || self.o2(pi, y, b) <= 0.0 {
                continue;
            }
            flips += 1;
            if flips > 10_000 {
                break;
            }
            let ids = self.replace(&[t, n], &[[pi, a, y], [pi, y, b]]);
            made.extend_from_slice(&ids);
            stack.extend_from_slice(&ids);
        }
        made.retain(|&t| self.tris[t as usize].alive);
        made.sort_unstable();
        made.dedup();
        Some(made)
    }

    /// The distance of points `a` and `b` in their mean metric.
    fn metric_dist(&self, a: u32, b: u32) -> f64 {
        let r = Metric::mean(&[self.m[a as usize], self.m[b as usize]]).factor();
        let (pa, pb) = (self.p(a), self.p(b));
        let d = apply(&r, [pb[0] - pa[0], pb[1] - pa[1]]);
        (d[0] * d[0] + d[1] * d[1]).sqrt()
    }

    /// Is point `p` closer than [`MIN_SEGMENT_DIST`] to a boundary segment
    /// of triangle `t`?
    fn near_segment(&self, t: u32, p: u32) -> bool {
        let tri = &self.tris[t as usize];
        (0..3).any(|i| {
            if !tri.con[i] {
                return false;
            }
            let (a, b) = self.edge(t, i);
            let r = Metric::mean(&[self.m[a as usize], self.m[b as usize]]).factor();
            let (pa, pb, pp) = (self.p(a), self.p(b), self.p(p));
            let e = apply(&r, [pb[0] - pa[0], pb[1] - pa[1]]);
            let w = apply(&r, [pp[0] - pa[0], pp[1] - pa[1]]);
            let l2 = e[0] * e[0] + e[1] * e[1];
            let s = ((w[0] * e[0] + w[1] * e[1]) / l2).clamp(0.0, 1.0);
            let d = [w[0] - s * e[0], w[1] - s * e[1]];
            (d[0] * d[0] + d[1] * d[1]).sqrt() < MIN_SEGMENT_DIST
        })
    }

    /// The triangles around point `a`.
    fn fan(&self, a: u32) -> Vec<u32> {
        let t0 = self.vt[a as usize];
        let mut out = vec![t0];
        let mut t = t0;
        loop {
            let tri = &self.tris[t as usize];
            let i = tri.v.iter().position(|&x| x == a).unwrap_or(0);
            // across the edge (v[i+2], a), counterclockwise around a
            let n = tri.nb[(i + 1) % 3];
            if n == NONE || n == t0 || out.len() > 1000 {
                break;
            }
            out.push(n);
            t = n;
        }
        out
    }

    /// The triangle with the directed edge `a b`, and the edge's number.
    fn find_edge(&self, a: u32, b: u32) -> Option<(u32, usize)> {
        self.fan(a).into_iter().find_map(|t| (0..3).find(|&i| self.edge(t, i) == (a, b)).map(|i| (t, i)))
    }

    /// Do the open segments `a b` and `x y` cross?
    fn crosses(&self, a: u32, b: u32, x: u32, y: u32) -> bool {
        if x == a || x == b || y == a || y == b {
            return false;
        }
        self.o2(a, b, x) * self.o2(a, b, y) < 0.0 && self.o2(x, y, a) * self.o2(x, y, b) < 0.0
    }

    /// Makes the segment `a b` an edge by flips (Sloan) and marks it.
    fn recover_segment(&mut self, a: u32, b: u32) -> Result<(), FrontalError> {
        if self.find_edge(a, b).is_none() && self.find_edge(b, a).is_none() {
            // the edges crossing a b, walking from a
            let mut crossing: VecDeque<[u32; 2]> = VecDeque::new();
            let start = self.fan(a).into_iter().find(|&t| {
                let v = self.tris[t as usize].v;
                let i = v.iter().position(|&x| x == a).unwrap_or(0);
                let (p, q) = (v[(i + 1) % 3], v[(i + 2) % 3]);
                self.o2(a, p, b) > 0.0 && self.o2(a, b, q) > 0.0
            });
            let Some(t0) = start else {
                return Err(FrontalError("a point lies on a boundary segment"));
            };
            let v = self.tris[t0 as usize].v;
            let i = v.iter().position(|&x| x == a).unwrap_or(0);
            let (mut r, mut l) = (v[(i + 1) % 3], v[(i + 2) % 3]);
            let mut t = t0;
            loop {
                crossing.push_back([r, l]);
                let tri = self.tris[t as usize];
                let k = (0..3).find(|&k| self.edge(t, k) == (r, l)).ok_or(FrontalError("broken triangulation"))?;
                let n = tri.nb[k];
                if n == NONE || crossing.len() > 100_000 {
                    return Err(FrontalError("segment leaves the triangulation"));
                }
                let y = self.tris[n as usize].v.into_iter().find(|&x| x != r && x != l).unwrap_or(NONE);
                if y == b {
                    break;
                }
                let o = self.o2(a, b, y);
                if o == 0.0 {
                    return Err(FrontalError("a point lies on a boundary segment"));
                }
                // the next crossed edge of n, kept as (right, left) of a b
                if o > 0.0 {
                    l = y;
                } else {
                    r = y;
                }
                t = n;
            }
            let mut guard = 0;
            while let Some([u, w]) = crossing.pop_front() {
                guard += 1;
                if guard > 1000 + 100 * crossing.len() * crossing.len() {
                    return Err(FrontalError("segment recovery does not end"));
                }
                let Some((t, i)) = self.find_edge(u, w) else {
                    continue;
                };
                let n = self.tris[t as usize].nb[i];
                if n == NONE {
                    return Err(FrontalError("broken triangulation"));
                }
                let x = self.tris[t as usize].v[i];
                let Some(j) = (0..3).find(|&j| self.edge(n, j) == (w, u)) else {
                    return Err(FrontalError("broken triangulation"));
                };
                let y = self.tris[n as usize].v[j];
                if self.o2(x, u, y) > 0.0 && self.o2(x, y, w) > 0.0 {
                    self.replace(&[t, n], &[[x, u, y], [x, y, w]]);
                    if self.crosses(a, b, x, y) {
                        crossing.push_back([x, y]);
                    }
                } else {
                    crossing.push_back([u, w]);
                }
            }
        }
        for (p, q) in [(a, b), (b, a)] {
            let (t, i) = self.find_edge(p, q).ok_or(FrontalError("segment not recovered"))?;
            self.tris[t as usize].con[i] = true;
        }
        Ok(())
    }

    /// Does triangle `t` lie next to a finished triangle or the boundary?
    fn active(&self, t: u32) -> bool {
        let tri = &self.tris[t as usize];
        tri.alive
            && tri.inner
            && !tri.accepted
            && (0..3).any(|i| {
                tri.con[i]
                    || (tri.nb[i] != NONE && {
                        let n = &self.tris[tri.nb[i] as usize];
                        n.inner && n.accepted
                    })
            })
    }

    /// The new point for active triangle `t`: on the perpendicular of its
    /// edge next to the finished part, where the triangle on that edge
    /// would have the wanted size (Rebay).
    fn frontal_point(&self, t: u32) -> Option<[f64; 2]> {
        let tri = &self.tris[t as usize];
        let i = (0..3).find(|&i| {
            tri.con[i]
                || (tri.nb[i] != NONE && {
                    let n = &self.tris[tri.nb[i] as usize];
                    n.inner && n.accepted
                })
        })?;
        let (a, b) = self.edge(t, i);
        let c = tri.v[i];
        let r = Metric::mean(&[self.m[a as usize], self.m[b as usize]]).factor();
        let (pa, pb, pc) = (self.p(a), self.p(b), self.p(c));
        let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
        let rel = |q: [f64; 2]| apply(&r, [q[0] - mid[0], q[1] - mid[1]]);
        let (qa, qb, qc) = (rel(pa), rel(pb), rel(pc));
        let e = [qb[0] - qa[0], qb[1] - qa[1]];
        let len = (e[0] * e[0] + e[1] * e[1]).sqrt();
        if len == 0.0 {
            return None;
        }
        // the unit normal of the edge towards c
        let mut nrm = [-e[1] / len, e[0] / len];
        if nrm[0] * qc[0] + nrm[1] * qc[1] < 0.0 {
            nrm = [-nrm[0], -nrm[1]];
        }
        let half = 0.5 * len;
        let (center, _) = circumcircle(qa, qb, qc);
        let q = nrm[0] * center[0] + nrm[1] * center[1];
        let rho1 = 1.0 / 3f64.sqrt();
        let rho2 = if q > 0.0 { 0.5 * (half * half + q * q) / q } else { f64::INFINITY };
        let rho = rho1.min(rho2).max(half);
        let d = rho + (rho * rho - half * half).max(0.0).sqrt();
        let off = apply_inv(&r, [d * nrm[0], d * nrm[1]]);
        Some([mid[0] + off[0], mid[1] + off[1]])
    }
}

/// Puts the points of a boundary run along an iso-line on one exact line.
///
/// An edge along `u = const` comes with its points' `u` off by rounding
/// (some 1e-15). The exact orientation tests take that for dents, and a
/// dent's triangle has its three corners on the edge: on a curved edge
/// it stands across the surface. Segments whose `k` changes by at most
/// 1e-9 of the box while the other coordinate really changes join their
/// points; each group takes the `k` of its first point.
fn straighten_iso_runs(uv: &mut [[f64; 2]], segments: &[[u32; 2]], extent: [f64; 2]) {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for k in 0..2 {
        let c = 1 - k;
        let (tol, along) = (1e-9 * extent[k], 1e-6 * extent[c]);
        let mut parent: Vec<usize> = (0..uv.len()).collect();
        for s in segments {
            let (a, b) = (s[0] as usize, s[1] as usize);
            if (uv[a][k] - uv[b][k]).abs() <= tol && (uv[a][c] - uv[b][c]).abs() > along {
                let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
                if ra != rb {
                    // the smaller index is the root: the first point's value
                    parent[ra.max(rb)] = ra.min(rb);
                }
            }
        }
        for i in 0..uv.len() {
            let r = root(&mut parent, i);
            uv[i][k] = uv[r][k];
        }
    }
}

/// Meshes the face (see the module documentation).
///
/// # Errors
///
/// If the boundary is not a set of closed loops in the parameters, a point
/// lies on a segment, or two points coincide.
pub fn mesh_frontal(input: &FrontalInput) -> Result<FrontalMesh, FrontalError> {
    let n = input.uv.len();
    if n < 3 || input.segments.is_empty() {
        return Err(FrontalError("no boundary"));
    }
    // closed loops: as many segments start at each point as end there
    let mut degree = vec![0i32; n];
    for s in &input.segments {
        degree[s[0] as usize] += 1;
        degree[s[1] as usize] -= 1;
    }
    if degree.iter().any(|&d| d != 0) {
        return Err(FrontalError("boundary not closed in the parameters"));
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &input.uv {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let size = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if size <= 0.0 || !size.is_finite() {
        return Err(FrontalError("degenerate parameter box"));
    }
    let c = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let mut uv = input.uv.clone();
    straighten_iso_runs(&mut uv, &input.segments, [hi[0] - lo[0], hi[1] - lo[1]]);
    let mut m: Vec<Metric> = uv.iter().map(|&p| (input.metric)(p)).collect();
    let mean = Metric::mean(&m);
    if m.iter().any(|x| x.0.iter().any(|v| !v.is_finite()) || x.0[0] <= 0.0 || x.0[2] <= 0.0) {
        return Err(FrontalError("metric undefined"));
    }
    let s = 20.0 * size;
    uv.extend([[c[0] - s, c[1] - s], [c[0] + s, c[1] - s], [c[0], c[1] + s]]);
    m.extend([mean; 3]);
    let sup = [n as u32, n as u32 + 1, n as u32 + 2];
    let mut ms = Mesher {
        uv,
        m,
        tris: vec![Tri {
            v: sup,
            nb: [NONE; 3],
            con: [false; 3],
            alive: true,
            inner: false,
            accepted: false,
            radius: f64::INFINITY,
            generation: 0,
        }],
        free: Vec::new(),
        vt: vec![0; n + 3],
        metric: input.metric,
        walk_rot: 0,
    };

    // the boundary points, along the loops
    let mut last = 0;
    for i in 0..n as u32 {
        let made = ms.insert(i, last, false).ok_or(FrontalError("two boundary points coincide"))?;
        last = made[0];
    }
    for s in &input.segments {
        ms.recover_segment(s[0], s[1])?;
    }

    // inside: left of the segments if they run counterclockwise in all
    let area: f64 = input
        .segments
        .iter()
        .map(|s| {
            let (a, b) = (ms.p(s[0]), ms.p(s[1]));
            a[0] * b[1] - a[1] * b[0]
        })
        .sum();
    let inner_left = area > 0.0;
    let mut stack = Vec::new();
    for s in &input.segments {
        let (a, b) = if inner_left { (s[0], s[1]) } else { (s[1], s[0]) };
        let (t, _) = ms.find_edge(a, b).ok_or(FrontalError("segment not recovered"))?;
        stack.push(t);
    }
    let mut outer_side = Vec::new();
    for s in &input.segments {
        let (a, b) = if inner_left { (s[1], s[0]) } else { (s[0], s[1]) };
        let (t, _) = ms.find_edge(a, b).ok_or(FrontalError("segment not recovered"))?;
        outer_side.push(t);
    }
    while let Some(t) = stack.pop() {
        let tri = ms.tris[t as usize];
        if tri.inner {
            continue;
        }
        if tri.v.iter().any(|v| sup.contains(v)) {
            return Err(FrontalError("boundary not closed"));
        }
        ms.tris[t as usize].inner = true;
        for i in 0..3 {
            if !tri.con[i] && tri.nb[i] != NONE {
                stack.push(tri.nb[i]);
            }
        }
    }
    if outer_side.iter().any(|&t| ms.tris[t as usize].inner) {
        return Err(FrontalError("boundary loops oriented inconsistently"));
    }

    // frontal refinement
    let mut heap = BinaryHeap::new();
    for t in 0..ms.tris.len() as u32 {
        let tri = ms.tris[t as usize];
        if tri.alive && tri.inner {
            let radius = ms.radius(tri.v);
            let tr = &mut ms.tris[t as usize];
            tr.radius = radius;
            tr.accepted = radius < ACCEPT;
        }
    }
    for t in 0..ms.tris.len() as u32 {
        if ms.active(t) {
            heap.push(Entry(ms.tris[t as usize].radius, t, ms.tris[t as usize].generation));
        }
    }
    let push_around = |ms: &Mesher, heap: &mut BinaryHeap<Entry>, ids: &[u32]| {
        for &t in ids {
            let tri = ms.tris[t as usize];
            if ms.active(t) {
                heap.push(Entry(tri.radius, t, tri.generation));
            }
            if tri.accepted {
                for nb in tri.nb {
                    if nb != NONE && ms.active(nb) {
                        let nt = &ms.tris[nb as usize];
                        heap.push(Entry(nt.radius, nb, nt.generation));
                    }
                }
            }
        }
    };
    let mut steps = 0usize;
    while let Some(Entry(_, t, generation)) = heap.pop() {
        steps += 1;
        if steps > 50_000_000 {
            return Err(FrontalError("refinement does not end"));
        }
        let tri = ms.tris[t as usize];
        if !tri.alive || tri.generation != generation || !ms.active(t) {
            continue;
        }
        let made = ms.frontal_point(t).and_then(|p| {
            if !p.iter().all(|x| x.is_finite()) {
                return None;
            }
            let pi = ms.uv.len() as u32;
            ms.uv.push(p);
            ms.m.push((ms.metric)(p));
            ms.vt.push(NONE);
            let made = ms.insert(pi, t, true);
            if made.is_none() {
                ms.uv.pop();
                ms.m.pop();
                ms.vt.pop();
            }
            made
        });
        match made {
            Some(ids) => push_around(&ms, &mut heap, &ids),
            None => {
                ms.tris[t as usize].accepted = true;
                push_around(&ms, &mut heap, &[t]);
            }
        }
    }

    // renumber: the super triangle's corners (n..n+3) are in no inner
    // triangle, the new points follow the boundary points
    let mut triangles = Vec::new();
    for tri in &ms.tris {
        if tri.alive && tri.inner {
            if tri.v.iter().any(|v| sup.contains(v)) {
                return Err(FrontalError("triangle at the super triangle"));
            }
            let [a, b, c] = tri.v.map(|v| if v as usize >= n + 3 { v - 3 } else { v });
            triangles.push(if inner_left { [a, b, c] } else { [a, c, b] });
        }
    }
    // the boundary points as meshed (iso-line runs straightened)
    let mut out_uv = ms.uv[..n].to_vec();
    out_uv.extend_from_slice(&ms.uv[n + 3..]);
    Ok(FrontalMesh { uv: out_uv, triangles })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A closed polygon loop through `corners`, each side cut into `k`.
    fn loop_points(corners: &[[f64; 2]], k: usize, uv: &mut Vec<[f64; 2]>, segs: &mut Vec<[u32; 2]>) {
        let first = uv.len() as u32;
        for c in 0..corners.len() {
            let (a, b) = (corners[c], corners[(c + 1) % corners.len()]);
            for i in 0..k {
                let t = i as f64 / k as f64;
                uv.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            }
        }
        let last = uv.len() as u32;
        for i in first..last {
            segs.push([i, if i + 1 == last { first } else { i + 1 }]);
        }
    }

    /// Checks the mesh in the metric `[s^2, 0, 1] / h^2`: area, segments
    /// in their direction, every triangle on one side, angles.
    fn check(mesh: &FrontalMesh, segs: &[[u32; 2]], area: f64, ccw: bool, s: f64) -> f64 {
        let mut total = 0.0;
        let mut min_angle = 180.0f64;
        for t in &mesh.triangles {
            let p = t.map(|i| mesh.uv[i as usize]);
            let a = 0.5 * ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]));
            assert!(if ccw { a > 0.0 } else { a < 0.0 }, "triangle {t:?} turned the wrong way");
            total += a.abs();
            let q = p.map(|x| [s * x[0], x[1]]);
            for i in 0..3 {
                let (u, v) = (q[(i + 1) % 3], q[(i + 2) % 3]);
                let (du, dv) = ([u[0] - q[i][0], u[1] - q[i][1]], [v[0] - q[i][0], v[1] - q[i][1]]);
                let c = (du[0] * dv[0] + du[1] * dv[1])
                    / ((du[0] * du[0] + du[1] * du[1]).sqrt() * (dv[0] * dv[0] + dv[1] * dv[1]).sqrt());
                min_angle = min_angle.min(c.clamp(-1.0, 1.0).acos().to_degrees());
            }
        }
        assert!((total - area).abs() < 1e-9 * area, "area {total} vs {area}");
        for s in segs {
            let n = mesh.triangles.iter().filter(|t| (0..3).any(|i| t[i] == s[0] && t[(i + 1) % 3] == s[1])).count();
            assert_eq!(n, 1, "segment {s:?}");
        }
        min_angle
    }

    #[test]
    fn square_is_meshed_frontally() {
        let (mut uv, mut segs) = (Vec::new(), Vec::new());
        loop_points(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 10, &mut uv, &mut segs);
        let metric = |_: [f64; 2]| Metric([100.0, 0.0, 100.0]);
        let mesh = mesh_frontal(&FrontalInput { uv, segments: segs.clone(), metric: &metric }).expect("mesh");
        let angle = check(&mesh, &segs, 1.0, true, 1.0);
        let mut lmax = 0.0f64;
        for t in &mesh.triangles {
            for i in 0..3 {
                let (a, b) = (mesh.uv[t[i] as usize], mesh.uv[t[(i + 1) % 3] as usize]);
                lmax = lmax.max(((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt());
            }
        }
        assert!(lmax < 1.5 * 0.1, "longest edge {lmax}");
        // h = 0.1: about 2 / (sqrt(3) / 4 h^2) = 230 triangles
        assert!((180..300).contains(&mesh.triangles.len()), "{} triangles", mesh.triangles.len());
        assert!(angle > 25.0, "smallest angle {angle}");
    }

    #[test]
    fn rounding_on_iso_edges_makes_no_dents() {
        // a fillet strip of a STEP part (uz face 3175) with its metric: 2.7e-4
        // by 1 in the parameters, both long sides u = 0 and u = w carrying u
        // off by rounding
        #[rustfmt::skip]
        let input: Vec<([f64; 2], [f64; 3])> = vec![
            ([2.701984184933e-4, 1e0], [1.3688556016127147e7, 1.3271737288650715e4, 3.184707037907513e2]),
            ([0e0, 1e0], [1.3708575346527224e7, 1.342564491872751e4, 3.0936245585647424e2]),
            ([1.520993419518075e-14, 9.328004511961524e-1], [5.517837930300135e6, 5.261367544340946e3, 1.3760449963740209e2]),
            ([1.4616471054067384e-14, 8.346502081830987e-1], [2.8709568364429274e6, 2.5012886912733125e3, 8.134380729608851e1]),
            ([1.3166959801345056e-14, 6.934380258759353e-1], [8.866396817368198e5, 5.777743635468285e2, 2.875603077784011e1]),
            ([9.96377341589584e-15, 4.9136270472907306e-1], [4.992437013348653e5, 8.79167850198573e1, 1.732962103008679e1]),
            ([4.635199655941456e-15, 2.135233265309716e-1], [1.4641683083037254e6, -6.511230957166977e2, 4.3029995026795405e1]),
            ([2.542866179375711e-15, 9.745897255656377e-2], [3.9606181327269776e6, -2.359421864796126e3, 1.0074534498648364e2]),
            ([9.694040111707619e-16, 3.615654412204974e-14], [1.3756024535109052e7, -9.168572779489741e3, 3.0249875991048026e2]),
            ([2.701984184933e-4, 0e0], [1.364022931417435e7, -9.231684009871822e3, 3.1140492683737835e2]),
            ([2.701984184924066e-4, 8.08157144548187e-2], [3.978368869450495e6, -2.485148192879811e3, 1.0304373750978823e2]),
            ([2.701984184920046e-4, 2.2793307063665255e-1], [1.4377099153765668e6, -6.277277823005588e2, 4.500480232204504e1]),
            ([2.701984184932795e-4, 4.9170139720393374e-1], [3.27571424203948e5, 5.5436156022203576e1, 1.1976279289463221e1]),
            ([2.701984184917645e-4, 6.958532800192362e-1], [8.483340482553348e5, 5.558060528731048e2, 2.8783024563517827e1]),
            ([2.701984184919948e-4, 8.41730580406744e-1], [2.863551134848274e6, 2.5085933564511593e3, 8.37233079751192e1]),
            ([2.7019841849168784e-4, 9.406955932859905e-1], [5.523243872890801e6, 5.2515571310273535e3, 1.409180530967915e2]),
        ];
        let uv: Vec<[f64; 2]> = input.iter().map(|x| x.0).collect();
        let w = uv[0][0];
        let sides: Vec<Option<usize>> =
            uv.iter().map(|q| (q[1] > 1e-9 && q[1] < 1.0 - 1e-9).then_some(usize::from(q[0] > 0.5 * w))).collect();
        let n = uv.len() as u32;
        let segs: Vec<[u32; 2]> = (0..n).map(|i| [i, (i + 1) % n]).collect();
        // the metric of the nearest boundary point
        let metric = |q: [f64; 2]| {
            let d = |p: [f64; 2]| ((p[0] - q[0]) / w).abs() + (p[1] - q[1]).abs();
            let near = input.iter().min_by(|a, b| d(a.0).total_cmp(&d(b.0))).expect("points");
            Metric(near.1)
        };
        let mesh = mesh_frontal(&FrontalInput { uv, segments: segs, metric: &metric }).expect("mesh");
        for t in &mesh.triangles {
            let s = t.map(|i| sides.get(i as usize).copied().flatten());
            assert!(!(s[0].is_some() && s[0] == s[1] && s[1] == s[2]), "triangle {t:?} on one side");
        }
        for (i, s) in sides.iter().enumerate() {
            match s {
                Some(0) => assert_eq!(mesh.uv[i][0], 0.0, "point {i} off the line"),
                Some(_) => assert_eq!(mesh.uv[i][0], w, "point {i} off the line"),
                None => {}
            }
        }
    }

    #[test]
    fn square_with_hole_clockwise() {
        let (mut uv, mut segs) = (Vec::new(), Vec::new());
        // outer clockwise, hole counterclockwise: inside on the right
        loop_points(&[[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0]], 12, &mut uv, &mut segs);
        loop_points(&[[0.3, 0.3], [0.7, 0.3], [0.7, 0.7], [0.3, 0.7]], 5, &mut uv, &mut segs);
        let metric = |_: [f64; 2]| Metric([144.0, 0.0, 144.0]);
        let mesh = mesh_frontal(&FrontalInput { uv, segments: segs.clone(), metric: &metric }).expect("mesh");
        let angle = check(&mesh, &segs, 1.0 - 0.16, false, 1.0);
        assert!(angle > 25.0, "smallest angle {angle}");
    }

    #[test]
    fn anisotropic_metric_gives_shapely_triangles_in_space() {
        // u stretched 5 times: the strip [0, 1] x [0, 5] is a 5 by 5 square
        let (mut uv, mut segs) = (Vec::new(), Vec::new());
        let k = 10;
        loop_points(&[[0.0, 0.0], [1.0, 0.0], [1.0, 5.0], [0.0, 5.0]], k, &mut uv, &mut segs);
        let h: f64 = 0.5;
        let metric = |_: [f64; 2]| Metric([25.0 / (h * h), 0.0, 1.0 / (h * h)]);
        let mesh = mesh_frontal(&FrontalInput { uv, segments: segs.clone(), metric: &metric }).expect("mesh");
        let angle = check(&mesh, &segs, 5.0, true, 5.0);
        assert!(angle > 25.0, "smallest angle {angle}");
    }

    #[test]
    fn open_boundary_is_refused() {
        let uv = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        let metric = |_: [f64; 2]| Metric([1.0, 0.0, 1.0]);
        let r = mesh_frontal(&FrontalInput { uv, segments: vec![[0, 1], [1, 2]], metric: &metric });
        assert!(r.is_err());
    }
}
