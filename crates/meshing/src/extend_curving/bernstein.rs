//! Bernstein polynomials on the tetrahedron, the quadrature rules and the
//! distortion energy of `extend_curving.cpp`.

use std::sync::OnceLock;

use netgen_gprim::math::cos;
use netgen_gprim::Mat3;

use crate::linalg::{calc_inverse, DenseMatrix};

/// Largest degree of the lazily built tables (`MAXDEG`).
pub(crate) const MAXDEG: usize = 40;

/// `std::min`: `b` only if `b < a`.
#[inline]
pub(crate) fn smin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// `std::max`: `b` only if `a < b`.
#[inline]
pub(crate) fn smax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

fn binom(n: i32, k: i32) -> f64 {
    if k < 0 || k > n {
        return 0.0;
    }
    let mut r = 1.0;
    for i in 1..=k {
        r = r * f64::from(n - k + i) / f64::from(i);
    }
    r
}

/// The multi-indices of degree `d`, their lattice points and multinomials
/// (`TetBernstein`).
pub(crate) struct TetBernstein {
    pub d: usize,
    pub n: usize,
    pub alpha: Vec<[usize; 4]>,
    lookup: Vec<i32>,
    pub multinom: Vec<f64>,
    pub vertex: [usize; 4],
}

impl TetBernstein {
    fn new(d: usize) -> Self {
        let mut lookup = vec![-1; (d + 1) * (d + 1) * (d + 1)];
        let mut alpha = Vec::new();
        for a0 in (0..=d).rev() {
            for a1 in (0..=d - a0).rev() {
                for a2 in (0..=d - a0 - a1).rev() {
                    lookup[(a0 * (d + 1) + a1) * (d + 1) + a2] = alpha.len() as i32;
                    alpha.push([a0, a1, a2, d - a0 - a1 - a2]);
                }
            }
        }
        let n = alpha.len();
        let di = d as i32;
        let multinom = alpha
            .iter()
            .map(|a| {
                let a = a.map(|v| v as i32);
                binom(di, a[0]) * binom(di - a[0], a[1]) * binom(di - a[0] - a[1], a[2])
            })
            .collect();
        let mut tb = Self { d, n, alpha, lookup, multinom, vertex: [0; 4] };
        tb.vertex = [tb.index(d, 0, 0), tb.index(0, d, 0), tb.index(0, 0, d), tb.index(0, 0, 0)];
        tb
    }

    /// The index of `(a0, a1, a2, d - a0 - a1 - a2)`.
    #[inline]
    pub fn index(&self, a0: usize, a1: usize, a2: usize) -> usize {
        self.lookup[(a0 * (self.d + 1) + a1) * (self.d + 1) + a2] as usize
    }

    /// The lattice point of multi-index `i`.
    pub fn lattice(&self, i: usize) -> [f64; 3] {
        let d = self.d as f64;
        let a = self.alpha[i];
        [a[0] as f64 / d, a[1] as f64 / d, a[2] as f64 / d]
    }

    fn basis(&self, i: usize, lam: [f64; 4]) -> f64 {
        let mut v = self.multinom[i];
        for k in 0..4 {
            for _ in 0..self.alpha[i][k] {
                v *= lam[k];
            }
        }
        v
    }

    /// The table of degree `d` (`TetBernstein::Get`).
    pub fn get(d: usize) -> &'static Self {
        static T: [OnceLock<TetBernstein>; MAXDEG] = [const { OnceLock::new() }; MAXDEG];
        assert!(d < MAXDEG, "ExtendCurving: table index out of range");
        T[d].get_or_init(|| Self::new(d))
    }
}

/// The inverse of the Bernstein-Vandermonde matrix at the lattice of degree
/// `d` (`BernsteinVandermondeInverse`).
pub(crate) fn vandermonde_inverse(d: usize) -> &'static DenseMatrix {
    static T: [OnceLock<DenseMatrix>; MAXDEG] = [const { OnceLock::new() }; MAXDEG];
    assert!(d < MAXDEG, "ExtendCurving: table index out of range");
    T[d].get_or_init(|| {
        let tb = TetBernstein::get(d);
        let mut v = DenseMatrix::new(tb.n, tb.n);
        for i in 0..tb.n {
            let xi = tb.lattice(i);
            let lam = [xi[0], xi[1], xi[2], 1.0 - xi[0] - xi[1] - xi[2]];
            for j in 0..tb.n {
                *v.at_mut(i, j) = tb.basis(j, lam);
            }
        }
        let mut inv = DenseMatrix::new(tb.n, tb.n);
        calc_inverse(&v, &mut inv);
        inv
    })
}

/// `B^m_alpha B^n_beta = w B^{m+n}_{alpha+beta}` (`BernsteinProduct`).
pub(crate) struct BernsteinProduct {
    ia: Vec<usize>,
    ib: Vec<usize>,
    ic: Vec<usize>,
    w: Vec<f64>,
}

impl BernsteinProduct {
    pub fn get(m: usize, n: usize) -> &'static Self {
        static T: OnceLock<Vec<OnceLock<BernsteinProduct>>> = OnceLock::new();
        let t = T.get_or_init(|| (0..MAXDEG * MAXDEG).map(|_| OnceLock::new()).collect());
        let key = m * MAXDEG + n;
        assert!(m < MAXDEG && n < MAXDEG, "ExtendCurving: table index out of range");
        t[key].get_or_init(|| {
            let ta = TetBernstein::get(m);
            let tb = TetBernstein::get(n);
            let tc = TetBernstein::get(m + n);
            let scale = 1.0 / binom((m + n) as i32, m as i32);
            let mut p = Self { ia: Vec::new(), ib: Vec::new(), ic: Vec::new(), w: Vec::new() };
            for i in 0..ta.n {
                for j in 0..tb.n {
                    let (a, b) = (ta.alpha[i], tb.alpha[j]);
                    let mut wij = scale;
                    for k in 0..4 {
                        wij *= binom((a[k] + b[k]) as i32, a[k] as i32);
                    }
                    p.ia.push(i);
                    p.ib.push(j);
                    p.ic.push(tc.index(a[0] + b[0], a[1] + b[1], a[2] + b[2]));
                    p.w.push(wij);
                }
            }
            p
        })
    }

    /// `c += sign * a * b` in Bernstein form (`MultAdd`).
    pub fn mult_add(&self, a: &[f64], b: &[f64], sign: f64, c: &mut [f64]) {
        for k in 0..self.ia.len() {
            c[self.ic[k]] += sign * self.w[k] * a[self.ia[k]] * b[self.ib[k]];
        }
    }
}

type V4 = [f64; 4];

/// One de Casteljau step with the barycentric point `u`, degree `e` to
/// `e - 1` (`DeCasteljauStep`).
fn de_casteljau_step(e: usize, inp: &[f64], u: V4, out: &mut [f64]) {
    let te = TetBernstein::get(e);
    let tl = TetBernstein::get(e - 1);
    for i in 0..tl.n {
        let b = tl.alpha[i];
        out[i] = u[0] * inp[te.index(b[0] + 1, b[1], b[2])]
            + u[1] * inp[te.index(b[0], b[1] + 1, b[2])]
            + u[2] * inp[te.index(b[0], b[1], b[2] + 1)]
            + u[3] * inp[te.index(b[0], b[1], b[2])];
    }
}

/// The Bernstein coefficients of the restriction to the sub-tet with
/// barycentric vertices `v` (`RestrictBernstein`).
fn restrict_bernstein(d: usize, c: &[f64], v: &[V4; 4], out: &mut [f64]) {
    let td = TetBernstein::get(d);
    let mut tmp = vec![0.0; c.len()];
    let mut tmp2 = vec![0.0; c.len()];
    for i in 0..td.n {
        tmp.copy_from_slice(c);
        let mut e = d;
        for k in 0..4 {
            for _ in 0..td.alpha[i][k] {
                let (ne, ne1) = (TetBernstein::get(e).n, TetBernstein::get(e - 1).n);
                de_casteljau_step(e, &tmp[..ne], v[k], &mut tmp2[..ne1]);
                e -= 1;
                std::mem::swap(&mut tmp, &mut tmp2);
            }
        }
        out[i] = tmp[0];
    }
}

/// The octasection of a tet, children in barycentric coordinates
/// (`TetChildren`).
fn tet_children(v: &[V4; 4]) -> [[V4; 4]; 8] {
    let mid = |i: usize, j: usize| -> V4 { std::array::from_fn(|k| 0.5 * (v[i][k] + v[j][k])) };
    let (m01, m02, m03, m12, m13, m23) = (mid(0, 1), mid(0, 2), mid(0, 3), mid(1, 2), mid(1, 3), mid(2, 3));
    [
        [v[0], m01, m02, m03],
        [m01, v[1], m12, m13],
        [m02, m12, v[2], m23],
        [m03, m13, m23, v[3]],
        [m02, m13, m01, m03],
        [m02, m13, m03, m23],
        [m02, m13, m23, m12],
        [m02, m13, m12, m01],
    ]
}

/// The coefficients of the 8 children as linear maps of the parent
/// coefficients (`SubdivisionMatrices`).
fn subdivision_matrices(d: usize) -> &'static [DenseMatrix] {
    static T: [OnceLock<Vec<DenseMatrix>>; MAXDEG] = [const { OnceLock::new() }; MAXDEG];
    assert!(d < MAXDEG, "ExtendCurving: table index out of range");
    T[d].get_or_init(|| {
        let td = TetBernstein::get(d);
        let rf = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]];
        let children = tet_children(&rf);
        let mut unit = vec![0.0; td.n];
        let mut col = vec![0.0; td.n];
        let mut res = Vec::new();
        for ch in &children {
            let mut m = DenseMatrix::new(td.n, td.n);
            for j in 0..td.n {
                unit.fill(0.0);
                unit[j] = 1.0;
                restrict_bernstein(d, &unit, ch, &mut col);
                for i in 0..td.n {
                    *m.at_mut(i, j) = col[i];
                }
            }
            res.push(m);
        }
        res
    })
}

/// The partial derivatives of a degree `p` polynomial, `out[k * n1 + i]`
/// for `d / dxi_k`, degree `p - 1` (`BernsteinGradient`).
pub(crate) fn bernstein_gradient(p: usize, b: &[f64], out: &mut [f64]) {
    let tp = TetBernstein::get(p);
    let tp1 = TetBernstein::get(p - 1);
    let pf = p as f64;
    for i in 0..tp1.n {
        let be = tp1.alpha[i];
        let i3 = tp.index(be[0], be[1], be[2]);
        out[i] = pf * (b[tp.index(be[0] + 1, be[1], be[2])] - b[i3]);
        out[tp1.n + i] = pf * (b[tp.index(be[0], be[1] + 1, be[2])] - b[i3]);
        out[2 * tp1.n + i] = pf * (b[tp.index(be[0], be[1], be[2] + 1)] - b[i3]);
    }
}

/// The cofactors `C(r, k) = d det J / d J(r, k)` of the first `nrows` rows,
/// `J(r, k)` at `(3r + k) n1` of degree `p - 1`, the cofactors at
/// `(3r + k) n2` of degree `2 (p - 1)` (`BernsteinCofactors`).
pub(crate) fn bernstein_cofactors(p: usize, j: &[f64], nrows: usize, cof: &mut [f64]) {
    let p11 = BernsteinProduct::get(p - 1, p - 1);
    let n1 = TetBernstein::get(p - 1).n;
    let n2 = TetBernstein::get(2 * (p - 1)).n;
    let jrk = |r: usize, k: usize| &j[(3 * r + k) * n1..(3 * r + k + 1) * n1];
    cof[..3 * nrows * n2].fill(0.0);
    for r in 0..nrows {
        for k in 0..3 {
            let (r1, r2, k1, k2) = ((r + 1) % 3, (r + 2) % 3, (k + 1) % 3, (k + 2) % 3);
            let c = &mut cof[(3 * r + k) * n2..(3 * r + k + 1) * n2];
            p11.mult_add(jrk(r1, k1), jrk(r2, k2), 1.0, c);
            p11.mult_add(jrk(r1, k2), jrk(r2, k1), -1.0, c);
        }
    }
}

/// Certified lower and upper bounds of the minimum of a polynomial in
/// Bernstein form by subdivision; `t` NaN means no threshold
/// (`BernsteinMinBounds`).
pub(crate) fn bernstein_min_bounds(d: usize, c: &[f64], depth: i32, t: f64) -> (f64, f64) {
    let td = TetBernstein::get(d);
    let mut lo = c[0];
    let mut cen = 0.0;
    for i in 0..td.n {
        lo = smin(lo, c[i]);
        cen += c[i] * td.multinom[i];
    }
    cen /= 4f64.powf(d as f64);
    let mut up = cen;
    for k in 0..4 {
        up = smin(up, c[td.vertex[k]]);
    }
    let decide = !t.is_nan();
    if (decide && (lo >= t || up < t)) || depth == 0 || up - lo <= 1e-3 * smax(1.0, up.abs()) {
        return (lo, up);
    }
    let sub = subdivision_matrices(d);
    let n = td.n;
    let mut cc = vec![0.0; 8 * n];
    let mut clo = [0.0; 8];
    for i in 0..8 {
        let m = &sub[i];
        for r in 0..n {
            let mut v = 0.0;
            for k in 0..n {
                v += m.at(r, k) * c[k];
            }
            cc[i * n + r] = v;
        }
        clo[i] = cc[i * n];
        for j in 1..n {
            clo[i] = smin(clo[i], cc[i * n + j]);
        }
    }
    let mut order: [usize; 8] = std::array::from_fn(|i| i);
    // upstream's std::sort of 8 entries is an insertion sort: stable
    order.sort_by(|&a, &b| clo[a].partial_cmp(&clo[b]).unwrap_or(std::cmp::Ordering::Equal));
    let mut lower = 1e300;
    let mut upper = up;
    for &i in &order {
        if (decide && clo[i] >= t) || clo[i] >= lower {
            lower = smin(lower, clo[i]);
            continue;
        }
        let (l, u) = bernstein_min_bounds(d, &cc[i * n..(i + 1) * n], depth - 1, t);
        lower = smin(lower, l);
        upper = smin(upper, u);
        if decide && upper < t {
            break;
        }
    }
    (lower, upper)
}

/// A quadrature rule on a reference element (`IntRule`).
pub(crate) struct IntRule {
    pub pts: Vec<[f64; 3]>,
    pub w: Vec<f64>,
}

/// The element types the quadrature rules know. Only tets are evaluated
/// so far (see the module documentation).
#[allow(dead_code)]
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum RuleType {
    Tet,
    Prism,
    Hex,
    Pyramid,
}

/// The Gauss rule with `n` points on (0, 1) (`GaussRule`).
fn gauss_rule(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut xi = vec![0.0; n];
    let mut wi = vec![0.0; n];
    let m = n.div_ceil(2);
    for i in 1..=m {
        let mut z = cos(std::f64::consts::PI * (i as f64 - 0.25) / (n as f64 + 0.5));
        let mut pp;
        loop {
            let (mut p1, mut p2) = (1.0, 0.0);
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / j as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-14 {
                break;
            }
        }
        xi[i - 1] = 0.5 * (1.0 - z);
        xi[n - i] = 0.5 * (1.0 + z);
        let w = 1.0 / ((1.0 - z * z) * pp * pp);
        wi[i - 1] = w;
        wi[n - i] = w;
    }
    (xi, wi)
}

/// Collapsed Gauss rules in netgen's reference coordinates, for tets the
/// Bernstein lattice (`GetIntRule`).
pub(crate) fn int_rule(et: RuleType, n: usize) -> &'static IntRule {
    static T: [[OnceLock<IntRule>; MAXDEG]; 4] = [const { [const { OnceLock::new() }; MAXDEG] }; 4];
    assert!(n < MAXDEG, "ExtendCurving: table index out of range");
    T[et as usize][n].get_or_init(|| {
        let mut p = IntRule { pts: Vec::new(), w: Vec::new() };
        if et == RuleType::Tet {
            // the lattice includes vertices, edges and faces: the barrier
            // has to see folds there, Gauss points never do
            let tb = TetBernstein::get(n);
            for i in 0..tb.n {
                p.pts.push(tb.lattice(i));
                p.w.push(1.0 / 6.0 / tb.n as f64);
            }
            return p;
        }
        let (x, w) = gauss_rule(n);
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let (u, v, s, wgt) = (x[i], x[j], x[k], w[i] * w[j] * w[k]);
                    match et {
                        RuleType::Prism => {
                            p.pts.push([u, v * (1.0 - u), s]);
                            p.w.push(wgt * (1.0 - u));
                        }
                        RuleType::Hex => {
                            p.pts.push([u, v, s]);
                            p.w.push(wgt);
                        }
                        RuleType::Pyramid => {
                            p.pts.push([u * (1.0 - s), v * (1.0 - s), s]);
                            p.w.push(wgt * (1.0 - s) * (1.0 - s));
                        }
                        RuleType::Tet => unreachable!(),
                    }
                }
            }
        }
        p
    })
}

/// ngcore's `AutoDiffDiff<9>`: a value, 9 first and 81 second derivatives.
#[derive(Clone, Copy)]
struct Add9 {
    v: f64,
    d: [f64; 9],
    dd: [f64; 81],
}

impl Add9 {
    fn cst(v: f64) -> Self {
        Self { v, d: [0.0; 9], dd: [0.0; 81] }
    }
    fn var(v: f64, i: usize) -> Self {
        let mut r = Self::cst(v);
        r.d[i] = 1.0;
        r
    }
    fn add(&self, y: &Self) -> Self {
        Self {
            v: self.v + y.v,
            d: std::array::from_fn(|i| self.d[i] + y.d[i]),
            dd: std::array::from_fn(|i| self.dd[i] + y.dd[i]),
        }
    }
    fn sub(&self, y: &Self) -> Self {
        Self {
            v: self.v - y.v,
            d: std::array::from_fn(|i| self.d[i] - y.d[i]),
            dd: std::array::from_fn(|i| self.dd[i] - y.dd[i]),
        }
    }
    /// `y + x` for a number `x`
    fn adds(&self, x: f64) -> Self {
        Self { v: x + self.v, d: self.d, dd: self.dd }
    }
    /// `x * y` for a number `x`
    fn smul(&self, x: f64) -> Self {
        Self { v: x * self.v, d: std::array::from_fn(|i| x * self.d[i]), dd: std::array::from_fn(|i| x * self.dd[i]) }
    }
    fn mul(&self, y: &Self) -> Self {
        let (hx, hy) = (self.v, y.v);
        let mut r = Self::cst(hx * hy);
        for i in 0..9 {
            r.d[i] = hx * y.d[i] + hy * self.d[i];
        }
        for i in 0..9 {
            for j in 0..9 {
                r.dd[i * 9 + j] =
                    hx * y.dd[i * 9 + j] + hy * self.dd[i * 9 + j] + self.d[i] * y.d[j] + self.d[j] * y.d[i];
            }
        }
        r
    }
    fn inv(&self) -> Self {
        let x = self.v;
        let mut r = Self::cst(1.0 / x);
        for i in 0..9 {
            r.d[i] = -self.d[i] / (x * x);
        }
        let fac1 = 2.0 / (x * x * x);
        let fac2 = 1.0 / (x * x);
        for i in 0..9 {
            for j in 0..9 {
                r.dd[i * 9 + j] = fac1 * self.d[i] * self.d[j] - fac2 * self.dd[i * 9 + j];
            }
        }
        r
    }
    fn div(&self, y: &Self) -> Self {
        self.mul(&y.inv())
    }
    fn sqrt(&self) -> Self {
        let mut r = Self::cst(self.v.sqrt());
        let rv = r.v;
        for j in 0..9 {
            r.d[j] = if self.d[j] == 0.0 { 0.0 } else { 0.5 / rv * self.d[j] };
        }
        for i in 0..9 {
            for j in 0..9 {
                let ddvalue = 0.5 / rv * self.dd[i * 9 + j] - 0.25 / (self.v * rv) * self.d[i] * self.d[j];
                r.dd[i * 9 + j] = if self.dd[i * 9 + j] == 0.0 {
                    if self.d[i] * self.d[j] == 0.0 {
                        0.0
                    } else {
                        ddvalue
                    }
                } else {
                    ddvalue
                };
            }
        }
        r
    }
    fn exp(&self) -> Self {
        let mut r = Self::cst(self.v.exp());
        for k in 0..9 {
            r.d[k] = self.d[k] * r.v;
        }
        for k in 0..9 {
            for l in 0..9 {
                r.dd[k * 9 + l] = (self.d[k] * self.d[l] + self.dd[k * 9 + l]) * r.v;
            }
        }
        r
    }
    fn ln(&self) -> Self {
        let mut r = Self::cst(self.v.ln());
        let xinv = 1.0 / self.v;
        for k in 0..9 {
            r.d[k] = self.d[k] * xinv;
        }
        for k in 0..9 {
            for l in 0..9 {
                r.dd[k * 9 + l] = -xinv * xinv * self.d[k] * self.d[l] + xinv * self.dd[k * 9 + l];
            }
        }
        r
    }
    /// `pow (x, y) = exp (log (x) * y)`
    fn pow(&self, y: &Self) -> Self {
        self.ln().mul(y).exp()
    }
}

/// The distortion energy density
/// `f(F) = |F|^2 / (3 h(det F)^{2/3})`, `h(s) = (s + sqrt(s^2 + 4 delta^2)) / 2`
/// (`Distortion`).
#[derive(Clone, Copy, Default)]
pub(crate) struct Distortion {
    pub delta2: f64,
}

impl Distortion {
    fn value(&self, f: &[f64; 9]) -> f64 {
        let mut n = f[0] * f[0];
        for v in f.iter().skip(1) {
            n += v * v;
        }
        let s = f[0] * (f[4] * f[8] - f[5] * f[7]) - f[1] * (f[3] * f[8] - f[5] * f[6])
            + f[2] * (f[3] * f[7] - f[4] * f[6]);
        let h = 0.5 * (s + (s * s + 4.0 * self.delta2).sqrt());
        if h <= 0.0 {
            return 1e300;
        }
        n / (3.0 * h.powf(2.0 / 3.0))
    }

    fn value_ad(&self, f: &[Add9; 9]) -> Add9 {
        let mut n = f[0].mul(&f[0]);
        for v in f.iter().skip(1) {
            n = n.add(&v.mul(v));
        }
        let t1 = f[0].mul(&f[4].mul(&f[8]).sub(&f[5].mul(&f[7])));
        let t2 = f[1].mul(&f[3].mul(&f[8]).sub(&f[5].mul(&f[6])));
        let t3 = f[2].mul(&f[3].mul(&f[7]).sub(&f[4].mul(&f[6])));
        let s = t1.sub(&t2).add(&t3);
        let h = s.add(&s.mul(&s).adds(4.0 * self.delta2).sqrt()).smul(0.5);
        if h.v <= 0.0 {
            return Add9::cst(1e300);
        }
        n.div(&h.pow(&Add9::cst(2.0 / 3.0)).smul(3.0))
    }

    /// The energy density at `F`, its gradient into `g` and its Hessian
    /// into `d2` when asked for (`Eval`). With an infinite energy `g` and
    /// `d2` keep their values.
    pub fn eval(&self, fm: &Mat3, g: Option<&mut Mat3>, d2: Option<&mut [f64; 81]>) -> f64 {
        let fv: [f64; 9] = std::array::from_fn(|i| fm[(i / 3, i % 3)]);
        if g.is_none() && d2.is_none() {
            return self.value(&fv);
        }
        let fa: [Add9; 9] = std::array::from_fn(|i| Add9::var(fv[i], i));
        let f = self.value_ad(&fa);
        if f.v >= 1e300 {
            return 1e300;
        }
        if let Some(g) = g {
            for i in 0..9 {
                g[(i / 3, i % 3)] = f.d[i];
            }
        }
        if let Some(d2) = d2 {
            d2.copy_from_slice(&f.dd);
        }
        f.v
    }
}

/// Solves a small dense SPD system, false if not positive definite
/// (`CholeskySolve`).
pub(crate) fn cholesky_solve(n: usize, a: &[f64], b: &[f64], x: &mut [f64]) -> bool {
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut s = a[j * n + j];
        for k in 0..j {
            s -= l[j * n + k] * l[j * n + k];
        }
        if s <= 0.0 {
            return false;
        }
        l[j * n + j] = s.sqrt();
        for i in j + 1..n {
            let mut t = a[i * n + j];
            for k in 0..j {
                t -= l[i * n + k] * l[j * n + k];
            }
            l[i * n + j] = t / l[j * n + j];
        }
    }
    for i in 0..n {
        let mut t = b[i];
        for k in 0..i {
            t -= l[i * n + k] * x[k];
        }
        x[i] = t / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut t = x[i];
        for k in i + 1..n {
            t -= l[k * n + i] * x[k];
        }
        x[i] = t / l[i * n + i];
    }
    true
}
