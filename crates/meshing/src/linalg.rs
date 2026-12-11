//! The parts of netgen's `linalg` (`densemat.hpp/.cpp`, `vector.hpp`) the
//! meshers use: a dense row-major matrix and matrix-vector products, with
//! upstream's summation order.
//!
//! This belongs to `libsrc/linalg` and will move to its own crate when more
//! of it is ported.

/// A dense row-major matrix (`DenseMatrix`).
#[derive(Clone, PartialEq, Debug, Default)]
pub struct DenseMatrix {
    height: usize,
    width: usize,
    data: Vec<f64>,
}

impl DenseMatrix {
    /// A zero matrix of `h` rows and `w` columns (`DenseMatrix(h, w)`).
    pub fn new(h: usize, w: usize) -> Self {
        Self { height: h, width: w, data: vec![0.0; h * w] }
    }

    /// A zero square matrix (`DenseMatrix(n)`).
    pub fn square(n: usize) -> Self {
        Self::new(n, n)
    }

    /// Number of rows.
    pub fn height(&self) -> usize {
        self.height
    }

    /// Number of columns.
    pub fn width(&self) -> usize {
        self.width
    }

    /// Resizes (`SetSize`). Unlike upstream, new contents are zero rather
    /// than uninitialized; same-size calls keep the contents, like upstream.
    pub fn set_size(&mut self, h: usize, w: usize) {
        if self.height == h && self.width == w {
            return;
        }
        *self = Self::new(h, w);
    }

    /// Sets all entries (`operator= (double)`).
    pub fn fill(&mut self, v: f64) {
        self.data.fill(v);
    }

    /// Entry `(i, j)`, 0-based.
    #[inline]
    pub fn at(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.width + j]
    }

    /// Entry `(i, j)`, 0-based, mutable.
    #[inline]
    pub fn at_mut(&mut self, i: usize, j: usize) -> &mut f64 {
        &mut self.data[i * self.width + j]
    }

    /// Entry `(i, j)`, 1-based (`Get`).
    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data[(i - 1) * self.width + j - 1]
    }

    /// Entry `(i, j)`, 1-based, mutable (`Elem`).
    #[inline]
    pub fn elem(&mut self, i: usize, j: usize) -> &mut f64 {
        &mut self.data[(i - 1) * self.width + j - 1]
    }

    /// Sets entry `(i, j)`, 1-based (`Set`).
    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        *self.elem(i, j) = v;
    }

    /// Entry `k` in storage order (`operator()(int)`).
    #[inline]
    pub fn lin(&self, k: usize) -> f64 {
        self.data[k]
    }

    /// Determinant of a matrix up to 3x3 (`Det`).
    ///
    /// # Panics
    ///
    /// For non-square or larger matrices.
    pub fn det(&self) -> f64 {
        assert_eq!(self.width, self.height, "Det: width != height");
        let d = &self.data;
        match self.width {
            1 => d[0],
            2 => d[0] * d[3] - d[1] * d[2],
            3 => {
                d[0] * d[4] * d[8] + d[1] * d[5] * d[6] + d[2] * d[3] * d[7]
                    - d[0] * d[5] * d[7]
                    - d[1] * d[3] * d[8]
                    - d[2] * d[4] * d[6]
            }
            n => panic!("Det: general size not implemented (size={n})"),
        }
    }

    /// `prod = self * v` (`Mult`), summing from 0 in column order.
    pub fn mult(&self, v: &[f64], prod: &mut [f64]) {
        for i in 0..self.height {
            let mut sum = 0.0;
            let row = &self.data[i * self.width..(i + 1) * self.width];
            for j in 0..self.width {
                sum += row[j] * v[j];
            }
            prod[i] = sum;
        }
    }

    /// Solves `self * sol = v` by Gaussian elimination without pivoting,
    /// leaving the eliminated matrix behind (`SolveDestroy`; upstream's
    /// Cholesky branch is disabled).
    ///
    /// # Panics
    ///
    /// If the matrix is not square or `v` does not fit.
    pub fn solve_destroy(&mut self, v: &[f64]) -> Vec<f64> {
        assert!(self.width == self.height, "SolveDestroy: matrix not square");
        assert!(self.width == v.len(), "SolveDestroy: matrix and vector don't fit");
        let n = self.height;
        let w = self.width;
        let mut sol = v.to_vec();
        for i in 0..n {
            for j in i + 1..n {
                let q = self.data[j * w + i] / self.data[i * w + i];
                if q != 0.0 {
                    for k in i + 1..n {
                        self.data[j * w + k] -= q * self.data[i * w + k];
                    }
                    sol[j] -= q * sol[i];
                }
            }
        }
        for i in (0..n).rev() {
            let mut q = sol[i];
            for j in i + 1..n {
                q -= self.data[i * w + j] * sol[j];
            }
            sol[i] = q / self.data[i * w + i];
        }
        sol
    }

    /// [`solve_destroy`](Self::solve_destroy) on a copy (`Solve`).
    pub fn solve(&self, v: &[f64]) -> Vec<f64> {
        let mut temp = Self { height: self.height, width: self.width, data: self.data.clone() };
        temp.solve_destroy(v)
    }
}

/// `m2 = m1^-1` (`CalcInverse(DenseMatrix, DenseMatrix)`).
///
/// Up to 3x3 by cofactors; a singular matrix leaves `m2` **unchanged** (no
/// error), like upstream, so callers that reuse `m2` see the previous inverse.
/// Larger matrices use Gauss-Jordan, where upstream's pivot search is
/// overridden (`r = j`) so no rows are exchanged; with a pivot below `1e-20`
/// `m2` is left as a partially transformed copy of `m1`.
///
/// # Panics
///
/// If `m1` is not square or the sizes differ.
pub fn calc_inverse(m1: &DenseMatrix, m2: &mut DenseMatrix) {
    assert_eq!(m1.width, m1.height, "CalcInverse: matrix not square");
    assert!(m1.width == m2.width && m1.height == m2.height, "CalcInverse: dim(m2) != dim(m1)");
    let n = m1.width;
    if n <= 3 {
        let det = m1.det();
        if det == 0.0 {
            return;
        }
        let det = 1.0 / det;
        let m = |k: usize| m1.data[k];
        match n {
            1 => *m2.at_mut(0, 0) = det,
            2 => {
                *m2.at_mut(0, 0) = det * m(3);
                *m2.at_mut(1, 1) = det * m(0);
                *m2.at_mut(0, 1) = -det * m(1);
                *m2.at_mut(1, 0) = -det * m(2);
            }
            3 => {
                *m2.at_mut(0, 0) = det * (m(4) * m(8) - m(5) * m(7));
                *m2.at_mut(1, 0) = -det * (m(3) * m(8) - m(5) * m(6));
                *m2.at_mut(2, 0) = det * (m(3) * m(7) - m(4) * m(6));

                *m2.at_mut(0, 1) = -det * (m(1) * m(8) - m(2) * m(7));
                *m2.at_mut(1, 1) = det * (m(0) * m(8) - m(2) * m(6));
                *m2.at_mut(2, 1) = -det * (m(0) * m(7) - m(1) * m(6));

                *m2.at_mut(0, 2) = det * (m(1) * m(5) - m(2) * m(4));
                *m2.at_mut(1, 2) = -det * (m(0) * m(5) - m(2) * m(3));
                *m2.at_mut(2, 2) = det * (m(0) * m(4) - m(1) * m(3));
            }
            _ => {}
        }
        return;
    }

    // Gauss-Jordan (Stoer), without row exchanges (see above)
    let p: Vec<usize> = (1..=n).collect();
    *m2 = m1.clone();
    for j in 1..=n {
        let max = m2.get(j, j).abs();
        // upstream searches the pivot row, then resets r = j
        if max < 1e-20 {
            return;
        }
        let hr = 1.0 / m2.get(j, j);
        for i in 1..=n {
            *m2.elem(i, j) *= hr;
        }
        *m2.elem(j, j) = hr;
        for k in 1..=n {
            if k != j {
                for i in 1..=n {
                    if i != j {
                        let v = m2.get(i, j) * m2.get(j, k);
                        *m2.elem(i, k) -= v;
                    }
                }
                *m2.elem(j, k) *= -hr;
            }
        }
    }
    // column exchange (the identity, as no rows were exchanged)
    let mut hv = vec![0.0; n];
    for i in 1..=n {
        for k in 1..=n {
            hv[p[k - 1] - 1] = m2.get(i, k);
        }
        for k in 1..=n {
            *m2.elem(i, k) = hv[k - 1];
        }
    }
}

/// `v += scal * v2` (`FlatVector::Add`).
pub fn vec_add(v: &mut [f64], scal: f64, v2: &[f64]) {
    for i in 0..v.len() {
        v[i] += scal * v2[i];
    }
}

/// `v *= scal`.
pub fn vec_scale(v: &mut [f64], scal: f64) {
    for x in v {
        *x *= scal;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_3x3_and_general() {
        let mut a = DenseMatrix::square(3);
        for (k, v) in [2.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0].into_iter().enumerate() {
            *a.at_mut(k / 3, k % 3) = v;
        }
        let mut inv = DenseMatrix::square(3);
        calc_inverse(&a, &mut inv);
        let mut prod = [0.0; 3];
        let col0: Vec<f64> = (0..3).map(|i| inv.at(i, 0)).collect();
        a.mult(&col0, &mut prod);
        assert!((prod[0] - 1.0).abs() < 1e-14 && prod[1].abs() < 1e-14);

        let mut b = DenseMatrix::square(4);
        for i in 0..4 {
            *b.at_mut(i, i) = 2.0;
        }
        *b.at_mut(0, 3) = 1.0;
        let mut binv = DenseMatrix::square(4);
        calc_inverse(&b, &mut binv);
        assert_eq!(binv.at(0, 0), 0.5);
        assert_eq!(binv.at(0, 3), -0.25);
    }

    #[test]
    fn singular_leaves_target() {
        let a = DenseMatrix::square(3);
        let mut inv = DenseMatrix::square(3);
        inv.fill(7.0);
        calc_inverse(&a, &mut inv);
        assert_eq!(inv.at(1, 2), 7.0);
    }
}

/// `res = b - m x` (`DenseMatrix::Residuum`).
pub fn residuum(m: &DenseMatrix, x: &[f64], b: &[f64], res: &mut [f64]) {
    for i in 0..m.height {
        let mut sum = b[i];
        for j in 0..m.width {
            sum -= m.data[i * m.width + j] * x[j];
        }
        res[i] = sum;
    }
}

/// Minimizes `c x` over the vertices `a_I x = b_I` (`I` three rows) of
/// `a x <= b` with three unknowns: the best vertex with all residuals
/// `b - a x >= -1e-8`, zero if there is none (`LinearOptimize`,
/// `linopt.cpp`).
///
/// # Panics
///
/// If `a` does not have three columns (upstream prints an error and
/// returns).
pub fn linear_optimize(a: &DenseMatrix, b: &[f64], c: &[f64], x: &mut [f64]) {
    assert_eq!(a.width, 3, "LinearOptimize only implemented for 3 unknowns");
    let mut m = DenseMatrix::square(3);
    let mut inv = DenseMatrix::square(3);
    let mut rs = [0.0; 3];
    let mut hx = [0.0; 3];
    let mut res = vec![0.0; a.height];
    let mut fmin = 1e10;
    x.fill(0.0);
    let nrest = a.height;
    for i1 in 1..=nrest {
        for i2 in i1 + 1..=nrest {
            for i3 in i2 + 1..=nrest {
                for j in 1..=3 {
                    *m.elem(1, j) = a.get(i1, j);
                    *m.elem(2, j) = a.get(i2, j);
                    *m.elem(3, j) = a.get(i3, j);
                }
                rs[0] = b[i1 - 1];
                rs[1] = b[i2 - 1];
                rs[2] = b[i3 - 1];
                if m.det().abs() < 1e-12 {
                    continue;
                }
                calc_inverse(&m, &mut inv);
                inv.mult(&rs, &mut hx);
                residuum(a, &hx, b, &mut res);
                let mut f = 0.0;
                for k in 0..3 {
                    f += c[k] * hx[k];
                }
                let mut rmin = res[0];
                for &r in res.iter().skip(1) {
                    if r < rmin {
                        rmin = r;
                    }
                }
                if f < fmin && rmin >= -1e-8 {
                    fmin = f;
                    x.copy_from_slice(&hx);
                }
            }
        }
    }
}

/// `c + cx x + cxx x^2` (`QuadraticPolynomial1V`, `polynomial.cpp`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct QuadraticPolynomial1V {
    c: f64,
    cx: f64,
    cxx: f64,
}

impl QuadraticPolynomial1V {
    /// The polynomial with these coefficients.
    pub fn new(c: f64, cx: f64, cxx: f64) -> Self {
        Self { c, cx, cxx }
    }

    /// The value at `x` (`Value`).
    pub fn value(&self, x: f64) -> f64 {
        self.c + self.cx * x + self.cxx * x * x
    }

    /// The maximum on [0, 1] (`MaxUnitInterval`).
    pub fn max_unit_interval(&self) -> f64 {
        // inner max
        if self.cxx < 0.0 && self.cx > 0.0 && self.cx < -2.0 * self.cxx {
            return self.c - 0.25 * self.cx * self.cx / self.cxx;
        }
        if self.cx + self.cxx > 0.0 {
            // right edge
            return self.c + self.cx + self.cxx;
        }
        // left end
        self.c
    }
}

/// `c + cx x + cy y` (`LinearPolynomial2V`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LinearPolynomial2V {
    c: f64,
    cx: f64,
    cy: f64,
}

impl LinearPolynomial2V {
    /// The polynomial with these coefficients.
    pub fn new(c: f64, cx: f64, cy: f64) -> Self {
        Self { c, cx, cy }
    }
}

/// `c + cx x + cy y + cxx x^2 + cxy x y + cyy y^2`
/// (`QuadraticPolynomial2V`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct QuadraticPolynomial2V {
    c: f64,
    cx: f64,
    cy: f64,
    cxx: f64,
    cxy: f64,
    cyy: f64,
}

impl QuadraticPolynomial2V {
    /// The polynomial with these coefficients.
    pub fn new(c: f64, cx: f64, cy: f64, cxx: f64, cxy: f64, cyy: f64) -> Self {
        Self { c, cx, cy, cxx, cxy, cyy }
    }

    /// Becomes the square of `lp` (`Square`).
    pub fn square(&mut self, lp: &LinearPolynomial2V) {
        self.c = lp.c * lp.c;
        self.cx = 2.0 * lp.c * lp.cx;
        self.cy = 2.0 * lp.c * lp.cy;
        self.cxx = lp.cx * lp.cx;
        self.cxy = 2.0 * lp.cx * lp.cy;
        self.cyy = lp.cy * lp.cy;
    }

    /// Adds `lam` times `qp2` (`Add`).
    pub fn add(&mut self, lam: f64, qp2: &Self) {
        self.c += lam * qp2.c;
        self.cx += lam * qp2.cx;
        self.cy += lam * qp2.cy;
        self.cxx += lam * qp2.cxx;
        self.cxy += lam * qp2.cxy;
        self.cyy += lam * qp2.cyy;
    }

    /// The value at `(x, y)` (`Value`).
    pub fn value(&self, x: f64, y: f64) -> f64 {
        self.c + self.cx * x + self.cy * y + self.cxx * x * x + self.cxy * x * y + self.cyy * y * y
    }

    fn critical_point(&self) -> Option<(f64, f64)> {
        let det = 4.0 * self.cxx * self.cyy - self.cxy * self.cxy;
        let x0 = (-2.0 * self.cyy * self.cx + self.cxy * self.cy) / det;
        let y0 = (self.cxy * self.cx - 2.0 * self.cxx * self.cy) / det;
        (det > 0.0).then_some((x0, y0))
    }

    /// The maximum on the unit square (`MaxUnitSquare`).
    pub fn max_unit_square(&self) -> f64 {
        let mut maxv = self.c;
        if let Some((x0, y0)) = self.critical_point() {
            // definite surface
            if (0.0..=1.0).contains(&x0) && (0.0..=1.0).contains(&y0) {
                let hv = self.value(x0, y0);
                if hv > maxv {
                    maxv = hv;
                }
            }
        }
        let (c, cx, cy, cxx, cxy, cyy) = (self.c, self.cx, self.cy, self.cxx, self.cxy, self.cyy);
        for e in [
            QuadraticPolynomial1V::new(c, cx, cxx),
            QuadraticPolynomial1V::new(c, cy, cyy),
            QuadraticPolynomial1V::new(c + cy + cyy, cx + cxy, cxx),
            QuadraticPolynomial1V::new(c + cx + cxx, cy + cxy, cyy),
        ] {
            let hv = e.max_unit_interval();
            if hv > maxv {
                maxv = hv;
            }
        }
        maxv
    }

    /// The maximum on the unit triangle (`MaxUnitTriangle`).
    pub fn max_unit_triangle(&self) -> f64 {
        let mut maxv = self.c;
        if self.cxx < 0.0 {
            if let Some((x0, y0)) = self.critical_point() {
                // definite surface
                if x0 >= 0.0 && y0 >= 0.0 && x0 + y0 <= 1.0 {
                    return self.value(x0, y0);
                }
            }
        }
        let (c, cx, cy, cxx, cxy, cyy) = (self.c, self.cx, self.cy, self.cxx, self.cxy, self.cyy);
        for e in [
            QuadraticPolynomial1V::new(c, cx, cxx),
            QuadraticPolynomial1V::new(c, cy, cyy),
            QuadraticPolynomial1V::new(c + cy + cyy, cx - cy + cxy - 2.0 * cyy, cxx - cxy + cyy),
        ] {
            let hv = e.max_unit_interval();
            if hv > maxv {
                maxv = hv;
            }
        }
        maxv
    }
}
