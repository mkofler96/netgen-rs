//! Exact geometric predicates: the signs of the 3D orientation and insphere
//! determinants, as in Shewchuk's "Adaptive Precision Floating-Point
//! Arithmetic and Fast Robust Geometric Predicates" (1997).
//!
//! Each predicate first evaluates the determinant in plain floating point
//! with Shewchuk's error bound; only when the sign is uncertain does it
//! recompute it exactly with floating-point expansions (sums of
//! non-overlapping doubles). Only `+ - *` are used, so results are the same
//! on every platform, wasm included.

/// Half an ulp of 1: Shewchuk's `epsilon`.
const EPS: f64 = f64::EPSILON / 2.0;
/// Splits a double into two halves of 26 bits (`splitter`).
const SPLITTER: f64 = 134_217_729.0; // 2^27 + 1
const O3D_ERRBOUND: f64 = (7.0 + 56.0 * EPS) * EPS;
const ISP_ERRBOUND: f64 = (16.0 + 224.0 * EPS) * EPS;

/// `a + b` exactly, as `(sum, error)`.
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    (x, (a - av) + (b - bv))
}

/// `a + b` exactly for `|a| >= |b|`.
#[inline]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    (x, b - (x - a))
}

#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = SPLITTER * a;
    let hi = c - (c - a);
    (hi, a - hi)
}

/// `a * b` exactly, as `(product, error)`.
#[inline]
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let x = a * b;
    let (ahi, alo) = split(a);
    let (bhi, blo) = split(b);
    let err1 = x - ahi * bhi;
    let err2 = err1 - alo * bhi;
    let err3 = err2 - ahi * blo;
    (x, alo * blo - err3)
}

/// Components an [`Expansion`] holds without allocating.
const INLINE: usize = 16;

/// A number as a sum of non-overlapping doubles in increasing magnitude,
/// without zeros. Short ones (the usual case) live on the stack.
#[derive(Clone, Debug)]
struct Expansion {
    n: usize,
    inline: [f64; INLINE],
    /// all components once there are more than [`INLINE`]
    heap: Vec<f64>,
}

impl Default for Expansion {
    fn default() -> Self {
        Self { n: 0, inline: [0.0; INLINE], heap: Vec::new() }
    }
}

impl Expansion {
    fn as_slice(&self) -> &[f64] {
        if self.heap.is_empty() {
            &self.inline[..self.n]
        } else {
            &self.heap
        }
    }

    fn push(&mut self, x: f64) {
        if self.heap.is_empty() && self.n < INLINE {
            self.inline[self.n] = x;
            self.n += 1;
        } else {
            if self.heap.is_empty() {
                self.heap.extend_from_slice(&self.inline[..self.n]);
            }
            self.heap.push(x);
        }
    }

    fn diff(a: f64, b: f64) -> Self {
        let x = a - b;
        let bv = a - x;
        let av = x + bv;
        let err = (a - av) + (bv - b);
        let mut e = Self::default();
        if err != 0.0 {
            e.push(err);
        }
        if x != 0.0 {
            e.push(x);
        }
        e
    }

    /// `self += b` (`grow_expansion_zeroelim`, in place).
    fn grow(&mut self, b: f64) {
        let mut q = b;
        let mut w = 0;
        let comps: &mut [f64] = if self.heap.is_empty() { &mut self.inline[..self.n] } else { &mut self.heap };
        // component `i` is read before anything is written at `w <= i`
        for i in 0..comps.len() {
            let (s, err) = two_sum(q, comps[i]);
            q = s;
            if err != 0.0 {
                comps[w] = err;
                w += 1;
            }
        }
        if self.heap.is_empty() {
            self.n = w;
        } else {
            self.heap.truncate(w);
            if w == 0 {
                self.n = 0;
            }
        }
        if q != 0.0 {
            self.push(q);
        }
    }

    fn add_assign(&mut self, other: &Self) {
        for &b in other.as_slice() {
            self.grow(b);
        }
    }

    fn add(&self, other: &Self) -> Self {
        let mut r = self.clone();
        r.add_assign(other);
        r
    }

    fn sub(&self, other: &Self) -> Self {
        let mut r = self.clone();
        for &b in other.as_slice() {
            r.grow(-b);
        }
        r
    }

    /// `self * b` (`scale_expansion_zeroelim`).
    fn scale(&self, b: f64) -> Self {
        let mut h = Self::default();
        let Some((&first, rest)) = self.as_slice().split_first() else {
            return h;
        };
        let (mut q, err) = two_product(first, b);
        if err != 0.0 {
            h.push(err);
        }
        for &e in rest {
            let (p1, p0) = two_product(e, b);
            let (sum, err) = two_sum(q, p0);
            if err != 0.0 {
                h.push(err);
            }
            let (s, err) = fast_two_sum(p1, sum);
            q = s;
            if err != 0.0 {
                h.push(err);
            }
        }
        if q != 0.0 {
            h.push(q);
        }
        h
    }

    fn mul(&self, other: &Self) -> Self {
        let mut acc = Self::default();
        for &b in other.as_slice() {
            acc.add_assign(&self.scale(b));
        }
        acc
    }

    /// The sign: that of the largest component.
    fn sign(&self) -> f64 {
        self.as_slice().last().map_or(0.0, |x| x.signum())
    }
}

/// The sign (`1`, `-1` or `0`) of the orientation determinant of `a b c d`:
/// positive if `d` lies below the plane through `a b c` when those appear
/// counterclockwise from above (Shewchuk's `orient3d`), that is, if
/// `(b - a) x (c - a) . (d - a) < 0`.
#[must_use]
pub fn orient3d(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3]) -> f64 {
    let (adx, ady, adz) = (a[0] - d[0], a[1] - d[1], a[2] - d[2]);
    let (bdx, bdy, bdz) = (b[0] - d[0], b[1] - d[1], b[2] - d[2]);
    let (cdx, cdy, cdz) = (c[0] - d[0], c[1] - d[1], c[2] - d[2]);
    let (bdxcdy, cdxbdy) = (bdx * cdy, cdx * bdy);
    let (cdxady, adxcdy) = (cdx * ady, adx * cdy);
    let (adxbdy, bdxady) = (adx * bdy, bdx * ady);
    let det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * adz.abs()
        + (cdxady.abs() + adxcdy.abs()) * bdz.abs()
        + (adxbdy.abs() + bdxady.abs()) * cdz.abs();
    let errbound = O3D_ERRBOUND * permanent;
    if det > errbound || -det > errbound {
        return det.signum();
    }
    orient3d_exact(a, b, c, d)
}

fn orient3d_exact(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3]) -> f64 {
    let ad: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(a[i], d[i]));
    let bd: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(b[i], d[i]));
    let cd: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(c[i], d[i]));
    let m1 = bd[0].mul(&cd[1]).sub(&cd[0].mul(&bd[1]));
    let m2 = cd[0].mul(&ad[1]).sub(&ad[0].mul(&cd[1]));
    let m3 = ad[0].mul(&bd[1]).sub(&bd[0].mul(&ad[1]));
    ad[2].mul(&m1).add(&bd[2].mul(&m2)).add(&cd[2].mul(&m3)).sign()
}

/// The sign (`1`, `-1` or `0`) of the insphere determinant: for `a b c d`
/// with positive [`orient3d`], positive if `e` lies inside their
/// circumsphere, negative if outside, zero if on it (Shewchuk's
/// `insphere`). With negative orientation the sign flips.
#[must_use]
pub fn insphere(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3], e: &[f64; 3]) -> f64 {
    let (aex, aey, aez) = (a[0] - e[0], a[1] - e[1], a[2] - e[2]);
    let (bex, bey, bez) = (b[0] - e[0], b[1] - e[1], b[2] - e[2]);
    let (cex, cey, cez) = (c[0] - e[0], c[1] - e[1], c[2] - e[2]);
    let (dex, dey, dez) = (d[0] - e[0], d[1] - e[1], d[2] - e[2]);
    let (aexbey, bexaey) = (aex * bey, bex * aey);
    let ab = aexbey - bexaey;
    let (bexcey, cexbey) = (bex * cey, cex * bey);
    let bc = bexcey - cexbey;
    let (cexdey, dexcey) = (cex * dey, dex * cey);
    let cd = cexdey - dexcey;
    let (dexaey, aexdey) = (dex * aey, aex * dey);
    let da = dexaey - aexdey;
    let (aexcey, cexaey) = (aex * cey, cex * aey);
    let ac = aexcey - cexaey;
    let (bexdey, dexbey) = (bex * dey, dex * bey);
    let bd = bexdey - dexbey;
    let abc = aez * bc - bez * ac + cez * ab;
    let bcd = bez * cd - cez * bd + dez * bc;
    let cda = cez * da + dez * ac + aez * cd;
    let dab = dez * ab + aez * bd + bez * da;
    let alift = aex * aex + aey * aey + aez * aez;
    let blift = bex * bex + bey * bey + bez * bez;
    let clift = cex * cex + cey * cey + cez * cez;
    let dlift = dex * dex + dey * dey + dez * dez;
    let det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);

    let (aezp, bezp, cezp, dezp) = (aez.abs(), bez.abs(), cez.abs(), dez.abs());
    let (aexbeyp, bexaeyp) = (aexbey.abs(), bexaey.abs());
    let (bexceyp, cexbeyp) = (bexcey.abs(), cexbey.abs());
    let (cexdeyp, dexceyp) = (cexdey.abs(), dexcey.abs());
    let (dexaeyp, aexdeyp) = (dexaey.abs(), aexdey.abs());
    let (aexceyp, cexaeyp) = (aexcey.abs(), cexaey.abs());
    let (bexdeyp, dexbeyp) = (bexdey.abs(), dexbey.abs());
    let permanent = ((cexdeyp + dexceyp) * bezp + (dexbeyp + bexdeyp) * cezp + (bexceyp + cexbeyp) * dezp) * alift
        + ((dexaeyp + aexdeyp) * cezp + (aexceyp + cexaeyp) * dezp + (cexdeyp + dexceyp) * aezp) * blift
        + ((aexbeyp + bexaeyp) * dezp + (bexdeyp + dexbeyp) * aezp + (dexaeyp + aexdeyp) * bezp) * clift
        + ((bexceyp + cexbeyp) * aezp + (cexaeyp + aexceyp) * bezp + (aexbeyp + bexaeyp) * cezp) * dlift;
    let errbound = ISP_ERRBOUND * permanent;
    if det > errbound || -det > errbound {
        return det.signum();
    }
    insphere_exact(a, b, c, d, e)
}

fn insphere_exact(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3], e: &[f64; 3]) -> f64 {
    let ae: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(a[i], e[i]));
    let be: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(b[i], e[i]));
    let ce: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(c[i], e[i]));
    let de: [Expansion; 3] = std::array::from_fn(|i| Expansion::diff(d[i], e[i]));
    let cross = |p: &[Expansion; 3], q: &[Expansion; 3]| p[0].mul(&q[1]).sub(&q[0].mul(&p[1]));
    let ab = cross(&ae, &be);
    let bc = cross(&be, &ce);
    let cd = cross(&ce, &de);
    let da = cross(&de, &ae);
    let ac = cross(&ae, &ce);
    let bd = cross(&be, &de);
    let abc = ae[2].mul(&bc).sub(&be[2].mul(&ac)).add(&ce[2].mul(&ab));
    let bcd = be[2].mul(&cd).sub(&ce[2].mul(&bd)).add(&de[2].mul(&bc));
    let cda = ce[2].mul(&da).add(&de[2].mul(&ac)).add(&ae[2].mul(&cd));
    let dab = de[2].mul(&ab).add(&ae[2].mul(&bd)).add(&be[2].mul(&da));
    let lift = |p: &[Expansion; 3]| p[0].mul(&p[0]).add(&p[1].mul(&p[1])).add(&p[2].mul(&p[2]));
    let (alift, blift, clift, dlift) = (lift(&ae), lift(&be), lift(&ce), lift(&de));
    let left = dlift.mul(&abc).sub(&clift.mul(&dab));
    let right = blift.mul(&cda).sub(&alift.mul(&bcd));
    left.add(&right).sign()
}

#[cfg(test)]
mod tests {
    use super::*;

    const A: [f64; 3] = [0.0, 0.0, 0.0];
    const B: [f64; 3] = [1.0, 0.0, 0.0];
    const C: [f64; 3] = [0.0, 1.0, 0.0];
    const D: [f64; 3] = [0.0, 0.0, 1.0];

    #[test]
    fn orientation_signs() {
        // d above the counterclockwise triangle a b c: negative
        assert_eq!(orient3d(&A, &B, &C, &D), -1.0);
        assert_eq!(orient3d(&A, &C, &B, &D), 1.0);
        assert_eq!(orient3d(&A, &B, &C, &[0.3, 0.3, 0.0]), 0.0);
        // nearly coplanar: the filter can't decide, the exact path does
        let tiny = [0.5, 0.5, 1e-300];
        assert_eq!(orient3d(&A, &B, &C, &tiny), -1.0);
        assert_eq!(orient3d_exact(&A, &B, &C, &D), -1.0);
    }

    #[test]
    fn exact_beats_rounding() {
        // points on a line with coordinates that round in a plain determinant
        let p = [0.1, 0.2, 0.3];
        let q = [0.1 + 1e-17, 0.2, 0.3];
        let r = [1e17, 1e17 + 1.0, 1e17];
        let s = orient3d(&p, &q, &r, &[1e17 + 2.0, 1e17, 1e17 + 3.0]);
        assert_eq!(s, orient3d_exact(&p, &q, &r, &[1e17 + 2.0, 1e17, 1e17 + 3.0]));
        // a point exactly on a plane with large coordinates
        let a = [1e15, 0.0, 0.0];
        let b = [0.0, 1e15, 0.0];
        let c = [0.0, 0.0, 1e15];
        let on = [1e15 / 2.0, 1e15 / 4.0, 1e15 / 4.0];
        assert_eq!(orient3d(&a, &b, &c, &on), 0.0);
    }

    #[test]
    fn insphere_signs() {
        // a b d c is positively oriented
        assert_eq!(orient3d(&A, &B, &D, &C), 1.0);
        let inside = [0.25, 0.25, 0.25];
        let outside = [2.0, 2.0, 2.0];
        let on = [1.0, 1.0, 1.0]; // the sphere through the four is centred at (1/2, 1/2, 1/2)
        assert_eq!(insphere(&A, &B, &D, &C, &inside), 1.0);
        assert_eq!(insphere(&A, &B, &D, &C, &outside), -1.0);
        assert_eq!(insphere(&A, &B, &D, &C, &on), 0.0);
        assert_eq!(insphere_exact(&A, &B, &D, &C, &on), 0.0);
        assert_eq!(insphere_exact(&A, &B, &D, &C, &inside), 1.0);
        // with the other orientation the sign flips
        assert_eq!(insphere(&A, &B, &C, &D, &inside), -1.0);
        // nearly on the sphere
        let near = [1.0, 1.0, 1.0 + 1e-15];
        assert_eq!(insphere(&A, &B, &D, &C, &near), insphere_exact(&A, &B, &D, &C, &near));
        assert_eq!(insphere(&A, &B, &D, &C, &near), -1.0);
    }

    #[test]
    fn expansions_are_exact() {
        // a = 2^53 + 1 needs two doubles; a^2 = 2^106 + 2^54 + 1
        let two53 = 9_007_199_254_740_992.0;
        let a = Expansion::diff(two53, -1.0);
        assert_eq!(a.as_slice().len(), 2);
        let sq = a.mul(&a);
        let mut r = sq.clone();
        r.grow(-two53 * two53);
        r.grow(-2.0 * two53);
        assert_eq!(r.sign(), 1.0);
        r.grow(-1.0);
        assert_eq!(r.sign(), 0.0);
        // long expansions spill to the heap and stay exact
        let mut long = Expansion::default();
        let mut x = 1.0;
        for _ in 0..40 {
            long.grow(x);
            x *= 1e-20;
        }
        assert!(long.as_slice().len() > INLINE);
        let mut back = long.clone();
        let mut x = 1.0;
        for _ in 0..40 {
            back.grow(-x);
            x *= 1e-20;
        }
        assert_eq!(back.sign(), 0.0);
        assert_eq!(long.sub(&long).sign(), 0.0);
    }

    /// Small integer coordinates: the determinants are exact in `i128`, and
    /// degenerate cases are frequent.
    #[test]
    fn matches_integer_arithmetic() {
        let mut state = 0x1234_5678_9abc_def0u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 7) as i64 - 3
        };
        let (mut zeros_o, mut zeros_i) = (0, 0);
        for _ in 0..20000 {
            let p: [[i64; 3]; 5] = std::array::from_fn(|_| std::array::from_fn(|_| next()));
            let f = |k: usize| p[k].map(|x| x as f64);
            let d = |k: usize, e: usize| -> [i128; 3] { std::array::from_fn(|i| i128::from(p[k][i] - p[e][i])) };
            let det3 = |a: [i128; 3], b: [i128; 3], c: [i128; 3]| {
                a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                    + a[2] * (b[0] * c[1] - b[1] * c[0])
            };
            // orient3d is det[a-d, b-d, c-d]
            let o = det3(d(0, 3), d(1, 3), d(2, 3)).signum() as f64;
            assert_eq!(orient3d(&f(0), &f(1), &f(2), &f(3)), o);
            zeros_o += usize::from(o == 0.0);
            // insphere is det[[a-e, |a-e|^2], ...] with Shewchuk's sign
            let rows: [[i128; 4]; 4] = std::array::from_fn(|k| {
                let v = d(k, 4);
                [v[0], v[1], v[2], v[0] * v[0] + v[1] * v[1] + v[2] * v[2]]
            });
            let minor = |skip: usize| {
                let r: Vec<[i128; 3]> =
                    (0..4).filter(|&k| k != skip).map(|k| [rows[k][0], rows[k][1], rows[k][2]]).collect();
                det3(r[0], r[1], r[2])
            };
            let det4: i128 = (0..4).map(|k| if k % 2 == 0 { 1 } else { -1 } * rows[k][3] * minor(k)).sum();
            let i = (-det4).signum() as f64;
            assert_eq!(insphere(&f(0), &f(1), &f(2), &f(3), &f(4)), i, "{p:?}");
            assert_eq!(insphere_exact(&f(0), &f(1), &f(2), &f(3), &f(4)), i, "{p:?}");
            zeros_i += usize::from(i == 0.0);
        }
        assert!(zeros_o > 100 && zeros_i > 100, "{zeros_o} {zeros_i}");
    }
}
