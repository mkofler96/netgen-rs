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
