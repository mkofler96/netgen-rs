//! Point orders that keep neighbours in space close in sequence: the 3D
//! Hilbert curve, and biased randomized insertion order (BRIO) for
//! incremental Delaunay construction (Amenta, Choi and Rote 2003).

use crate::Point3;

/// Bits per axis of [`hilbert_key`].
const BITS: u32 = 21;

/// The position of `p` along the Hilbert curve through the box `pmin pmax`
/// (21 bits per axis; points outside are clamped). Skilling's transpose
/// algorithm ("Programming the Hilbert curve", 2004).
#[must_use]
pub fn hilbert_key(p: &Point3, pmin: &Point3, pmax: &Point3) -> u64 {
    let maxq = f64::from((1u32 << BITS) - 1);
    let mut x: [u32; 3] = std::array::from_fn(|i| {
        let ext = pmax[i] - pmin[i];
        let t = if ext > 0.0 { (p[i] - pmin[i]) / ext } else { 0.0 };
        // truncation of a value in [0, maxq] is the quantization
        (t.clamp(0.0, 1.0) * maxq) as u32
    });
    // inverse undo
    let m = 1u32 << (BITS - 1);
    let mut q = m;
    while q > 1 {
        let pmask = q - 1;
        for i in 0..3 {
            if x[i] & q != 0 {
                x[0] ^= pmask;
            } else {
                let t = (x[0] ^ x[i]) & pmask;
                x[0] ^= t;
                x[i] ^= t;
            }
        }
        q >>= 1;
    }
    // Gray encode
    x[1] ^= x[0];
    x[2] ^= x[1];
    let mut t = 0;
    let mut q = m;
    while q > 1 {
        if x[2] & q != 0 {
            t ^= q - 1;
        }
        q >>= 1;
    }
    for v in &mut x {
        *v ^= t;
    }
    let mut key = 0u64;
    for bit in (0..BITS).rev() {
        for v in &x {
            key = (key << 1) | u64::from((v >> bit) & 1);
        }
    }
    key
}

/// A small deterministic random generator (`SplitMix64`).
#[derive(Clone, Debug)]
pub struct SplitMix64(u64);

impl SplitMix64 {
    /// A generator from `seed`.
    #[must_use]
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    /// The next number.
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A number below `n` (`n > 0`).
    pub fn below(&mut self, n: usize) -> usize {
        // the modulo bias is irrelevant for shuffling
        (self.next_u64() % n as u64) as usize
    }
}

/// The indices `0..points.len()` in biased randomized insertion order:
/// shuffled with a fixed seed, split into rounds that double in size (the
/// last holds half the points), each round sorted along the Hilbert curve.
/// Insertion stays as fast as random order in theory while each round walks
/// through space coherently.
#[must_use]
pub fn brio_order(points: &[Point3]) -> Vec<usize> {
    let n = points.len();
    let mut order: Vec<usize> = (0..n).collect();
    if n == 0 {
        return order;
    }
    let mut rng = SplitMix64::new(0x6e65_7467_656e_2d72); // "netgen-r"
    for i in (1..n).rev() {
        order.swap(i, rng.below(i + 1));
    }
    let mut pmin = points[0];
    let mut pmax = points[0];
    for p in points {
        pmin.set_to_min(p);
        pmax.set_to_max(p);
    }
    let keys: Vec<u64> = points.iter().map(|p| hilbert_key(p, &pmin, &pmax)).collect();
    // round boundaries from the end: [n/2, n), [n/4, n/2), ... down to a
    // first round of at most 64 points
    let mut end = n;
    while end > 0 {
        let start = if end > 128 { end / 2 } else { 0 };
        order[start..end].sort_by_key(|&i| (keys[i], i));
        end = start;
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hilbert_keys_follow_a_continuous_curve() {
        // on a 4x4x4 grid, consecutive keys belong to neighbouring cells
        let pmin = Point3::new(0.0, 0.0, 0.0);
        let pmax = Point3::new(1.0, 1.0, 1.0);
        let mut cells: Vec<(u64, [i32; 3])> = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    let c = |v: i32| (f64::from(v) + 0.5) / 4.0;
                    let p = Point3::new(c(i), c(j), c(k));
                    cells.push((hilbert_key(&p, &pmin, &pmax), [i, j, k]));
                }
            }
        }
        cells.sort_unstable();
        for w in cells.windows(2) {
            assert!(w[0].0 < w[1].0, "keys are distinct");
            let d: i32 = (0..3).map(|a| (w[0].1[a] - w[1].1[a]).abs()).sum();
            assert_eq!(d, 1, "{:?} -> {:?}", w[0].1, w[1].1);
        }
    }

    #[test]
    fn brio_is_a_permutation() {
        let pts: Vec<Point3> = (0..1000)
            .map(|i| Point3::new(f64::from(i * 37 % 101), f64::from(i * 11 % 103), f64::from(i) * 1e-3))
            .collect();
        let mut o = brio_order(&pts);
        assert_eq!(o, brio_order(&pts), "deterministic");
        o.sort_unstable();
        assert_eq!(o, (0..1000).collect::<Vec<_>>());
    }
}
