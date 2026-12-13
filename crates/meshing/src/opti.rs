//! Unconstrained minimization (`opti.hpp`, `bfgs.cpp`, `linsearch.cpp` of
//! `libsrc/linalg`): BFGS with an `L D L^T` factored approximate Hessian and
//! the line search of algorithm 2.1 (Gfrerer).
//!
//! Vectors are slices; every operation keeps upstream's arithmetic form
//! (e.g. `s = 1 * xneu + (-1) * x`).

/// A function to minimize (`MinFunction`).
pub trait MinFunction {
    /// The value at `x` (`Func`).
    fn func(&self, x: &[f64]) -> f64;
    /// The value and gradient at `x` (`FuncGrad`).
    fn func_grad(&self, x: &[f64], g: &mut [f64]) -> f64;
    /// The value and the derivative in direction `dir` (`FuncDeriv`).
    fn func_deriv(&self, x: &[f64], dir: &[f64], deriv: &mut f64) -> f64 {
        let mut g = vec![0.0; x.len()];
        let f = self.func_grad(x, &mut g);
        *deriv = dot(&g, dir);
        f
    }
    /// Gradient norm below which BFGS stops (`GradStopping`).
    fn grad_stopping(&self, _x: &[f64]) -> f64 {
        0.0
    }
}

/// Parameters of the minimizers (`OptiParameters`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OptiParameters {
    /// Maximal line search iterations.
    pub maxit_linsearch: i32,
    /// Maximal BFGS iterations.
    pub maxit_bfgs: i32,
    /// Typical size of the function value.
    pub typf: f64,
    /// Typical size of the variables.
    pub typx: f64,
}

impl Default for OptiParameters {
    fn default() -> Self {
        Self { maxit_linsearch: 100, maxit_bfgs: 100, typf: 1.0, typx: 1.0 }
    }
}

/// `v1 * v2`, summed from 0.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut sum = 0.0;
    for i in 0..a.len() {
        sum += a[i] * b[i];
    }
    sum
}

fn l2norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// `p = L D L^T g` (`MultLDLt`); `l` row-major `n x n`.
fn mult_ldlt(l: &[f64], d: &[f64], g: &[f64], p: &mut [f64]) {
    let n = d.len();
    p.copy_from_slice(g);
    for i in 0..n {
        let mut val = 0.0;
        for j in i..n {
            val += p[j] * l[j * n + i];
        }
        p[i] = val;
    }
    for i in 0..n {
        p[i] *= d[i];
    }
    for i in (0..n).rev() {
        let mut val = 0.0;
        for j in 0..=i {
            val += p[j] * l[i * n + j];
        }
        p[i] = val;
    }
}

/// Solves `L D L^T p = g` (`SolveLDLt`).
fn solve_ldlt(l: &[f64], d: &[f64], g: &[f64], p: &mut [f64]) {
    let n = d.len();
    p.copy_from_slice(g);
    for i in 0..n {
        let mut val = 0.0;
        for j in 0..i {
            val += p[j] * l[i * n + j];
        }
        p[i] -= val;
    }
    for i in 0..n {
        p[i] /= d[i];
    }
    for i in (0..n).rev() {
        let mut val = 0.0;
        for j in i + 1..n {
            val += p[j] * l[j * n + i];
        }
        p[i] -= val;
    }
}

/// Rank-one update `L D L^T += a u u^T` (`LDLtUpdate`); `false` if the
/// result would not be positive definite.
fn ldlt_update(l: &mut [f64], d: &mut [f64], a: f64, u: &[f64]) -> bool {
    let n = d.len();
    // a copy of u, on the stack for small n
    let mut small = [0.0; 8];
    let mut large = Vec::new();
    let v: &mut [f64] = if n <= small.len() {
        small[..n].copy_from_slice(u);
        &mut small[..n]
    } else {
        large.extend_from_slice(u);
        &mut large
    };
    let mut told = 1.0;
    for j in 1..=n {
        let t = told + a * (v[j - 1] * v[j - 1]) / d[j - 1];
        if t <= 0.0 {
            return false;
        }
        let xi = a * v[j - 1] / (d[j - 1] * t);
        d[j - 1] *= t / told;
        for i in j + 1..=n {
            v[i - 1] -= v[j - 1] * l[(i - 1) * n + j - 1];
            l[(i - 1) * n + j - 1] += xi * v[i - 1];
        }
        told = t;
    }
    true
}

/// `min2` / `max2`
fn min2(a: f64, b: f64) -> f64 {
    if a < b {
        a
    } else {
        b
    }
}
fn max2(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}

/// `eps0` of the line search.
const EPS0: f64 = 1e-15;

/// Line search along `p` from `x` (`lines`); returns `ifail` (0 success,
/// 1 failure, -1 below `fmin`). `f` and `g` are updated to the new point
/// `xneu`.
#[allow(clippy::too_many_arguments)]
fn lines(
    x: &[f64],
    xneu: &mut [f64],
    p: &[f64],
    f: &mut f64,
    g: &mut [f64],
    fun: &impl MinFunction,
    par: &OptiParameters,
    alphahat: &mut f64,
    fmin: f64,
    mu1: f64,
    sigma: f64,
    xi1: f64,
    xi2: f64,
    tau: f64,
    tau1: f64,
    tau2: f64,
) -> i32 {
    let mut alpha1 = 0.0;
    let mut alpha2 = 1e50;
    let phi0 = *f;
    let mut phi1 = *f;
    let phi0prime = dot(g, p);
    if phi0prime > 0.0 {
        return 1;
    }
    let mut ifail = 1;
    let mut phi1prime = phi0prime;
    let mut flag = true;
    let mut it = 0;
    let mut phihatprime = 0.0;
    while {
        let c = it <= par.maxit_linsearch;
        it += 1;
        c
    } {
        for i in 0..x.len() {
            xneu[i] = 1.0 * x[i] + *alphahat * p[i];
        }
        *f = fun.func_deriv(xneu, p, &mut phihatprime);
        if *f < fmin {
            ifail = -1;
            break;
        }
        if alpha2 - alpha1 < EPS0 * alpha2 {
            ifail = 0;
            break;
        }
        if *f - phi0 > mu1 * *alphahat * phi1prime + EPS0 * phi0.abs() {
            flag = false;
            alpha2 = *alphahat;
            let c = (*f - phi1 - phi1prime * (*alphahat - alpha1)) / ((*alphahat - alpha1) * (*alphahat - alpha1));
            *alphahat = alpha1 - 0.5 * phi1prime / c;
            if *alphahat > alpha2 {
                let s = phi1prime - mu1 * phi0prime;
                *alphahat = alpha1
                    + 1.0 / (4.0 * c)
                        * ((sigma + mu1) * phi0prime - 2.0 * phi1prime
                            + (s * s - 4.0 * (phi1 - phi0 - mu1 * alpha1 * phi0prime) * c).sqrt());
            }
            *alphahat = max2(*alphahat, alpha1 + tau * (alpha2 - alpha1));
            *alphahat = min2(*alphahat, alpha2 - tau * (alpha2 - alpha1));
        } else {
            *f = fun.func_deriv(xneu, p, &mut phihatprime);
            if phihatprime < sigma * phi0prime * (1.0 + EPS0) {
                let mut alphaincr = if phi1prime < phihatprime {
                    (*alphahat - alpha1) * phihatprime / (phi1prime - phihatprime)
                } else {
                    1e99
                };
                if flag {
                    alphaincr = max2(alphaincr, xi1 * (*alphahat - alpha1));
                    alphaincr = min2(alphaincr, xi2 * (*alphahat - alpha1));
                } else {
                    alphaincr = max2(alphaincr, tau1 * (alpha2 - *alphahat));
                    alphaincr = min2(alphaincr, tau2 * (alpha2 - *alphahat));
                }
                alpha1 = *alphahat;
                *alphahat += alphaincr;
                phi1 = *f;
                phi1prime = phihatprime;
            } else {
                ifail = 0;
                break;
            }
        }
    }
    fun.func_grad(xneu, g);
    ifail
}

/// Minimizes `fun` from `x` with BFGS (`BFGS`); `x` becomes the minimizer
/// (or stays if the run made things worse or failed). Returns the value.
#[allow(unused_assignments)]
pub fn bfgs(x: &mut [f64], fun: &impl MinFunction, par: &OptiParameters, eps: f64) -> f64 {
    let n = x.len();
    // the work arrays in one buffer, on the stack for small n
    let need = 9 * n + n * n;
    let mut small = [0.0; 9 * 4 + 4 * 4];
    let mut large = Vec::new();
    let buf: &mut [f64] = if need <= small.len() {
        &mut small[..need]
    } else {
        large.resize(need, 0.0);
        &mut large
    };
    let (d, buf) = buf.split_at_mut(n);
    let (g, buf) = buf.split_at_mut(n);
    let (p, buf) = buf.split_at_mut(n);
    let (bs, buf) = buf.split_at_mut(n);
    let (xneu, buf) = buf.split_at_mut(n);
    let (y, buf) = buf.split_at_mut(n);
    let (s, buf) = buf.split_at_mut(n);
    let (typx, buf) = buf.split_at_mut(n);
    let (x0, l) = buf.split_at_mut(n);
    let (mu1, sigma, xi1, xi2) = (0.1, 0.1, 1.0, 10.0);
    let (tau, tau1, tau2) = (0.1, 0.1, 0.6);
    typx.fill(par.typx);
    let typf = par.typf;
    let fmin = -1e5;
    let tauf = 0.1;
    let mut ifail = 0;

    for i in 0..n {
        l[i * n + i] = 1.0;
    }
    let mut f = fun.func_grad(x, g);
    let f0 = f;
    x0.copy_from_slice(x);
    let mut it: i64 = 0;
    loop {
        if it % (5 * n as i64) == 0 {
            for i in 0..n {
                d[i] = typf / (typx[i] * typx[i]);
            }
            for i in 2..=n {
                for j in 1..i {
                    l[(i - 1) * n + j - 1] = 0.0;
                }
            }
        }
        it += 1;
        if it > i64::from(par.maxit_bfgs) {
            ifail = 2;
            break;
        }
        solve_ldlt(l, d, g, p);
        for v in p.iter_mut() {
            *v *= -1.0;
        }
        y.copy_from_slice(g);
        let fold = f;
        let mut alphahat = 1.0;
        ifail = lines(x, xneu, p, &mut f, g, fun, par, &mut alphahat, fmin, mu1, sigma, xi1, xi2, tau, tau1, tau2);

        for i in 0..n {
            // `1 * xneu + (-1) * x`, which is exactly `xneu - x`
            s[i] = xneu[i] - x[i];
        }
        for i in 0..n {
            y[i] *= -1.0;
        }
        for i in 0..n {
            y[i] += 1.0 * g[i];
        }
        x.copy_from_slice(xneu);
        mult_ldlt(l, d, s, bs);
        let a1 = dot(y, s);
        let a2 = dot(s, bs);
        if a1 > 0.0 && a2 > 0.0 {
            if !ldlt_update(l, d, 1.0 / a1, y) {
                ifail = 1;
                break;
            }
            if !ldlt_update(l, d, -1.0 / a2, bs) {
                ifail = 1;
                break;
            }
        }

        let hd = eps * max2(typf, f.abs());
        let mut a1crit = true;
        for i in 0..n {
            if g[i].abs() * max2(typx[i], x[i].abs()) > hd {
                a1crit = false;
            }
        }
        let a3acrit = fold - f <= tauf * max2(typf, f.abs());
        if l2norm(g) < fun.grad_stopping(x) {
            break;
        }
        if a1crit && a3acrit {
            break;
        }
    }
    if f0 < f || ifail == 1 {
        f = f0;
        x.copy_from_slice(x0);
    }
    f
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Quad;
    impl MinFunction for Quad {
        fn func(&self, x: &[f64]) -> f64 {
            (x[0] - 1.0).powi(2) + 10.0 * (x[1] + 2.0).powi(2)
        }
        fn func_grad(&self, x: &[f64], g: &mut [f64]) -> f64 {
            g[0] = 2.0 * (x[0] - 1.0);
            g[1] = 20.0 * (x[1] + 2.0);
            self.func(x)
        }
    }

    #[test]
    fn bfgs_finds_minimum() {
        let mut x = [0.0, 0.0];
        let f = bfgs(&mut x, &Quad, &OptiParameters::default(), 1e-8);
        assert!(f < 1e-10, "{f} {x:?}");
        assert!((x[0] - 1.0).abs() < 1e-5 && (x[1] + 2.0).abs() < 1e-5);
    }
}
