//! The Jacobian badness of volume elements (`ElementRef::CalcJacobianBadness`
//! and its derivatives, `GetTransformation`, `GetIntegrationPoint` and the
//! shape-function derivatives of `meshtype.cpp`).
//!
//! The badness of an element is the mean over its integration points of
//! `(|J|_F / 3)^3 / det J`, 1 for a regular tet, `1e12` where the element
//! is inverted. Upstream has integration points for linear and quadratic
//! tets only: other elements have none, and their badness is `0 / 0`, NaN,
//! which the port keeps.

use netgen_gprim::Vec3;

use crate::element::{Element, ElementType, MeshPoint};

/// A 3 x 3 matrix, row-major like netgen's `DenseMatrix`.
type Mat3 = [f64; 9];

/// `DenseMatrix::Det` of a 3 x 3 matrix.
fn det3(d: &Mat3) -> f64 {
    d[0] * d[4] * d[8] + d[1] * d[5] * d[6] + d[2] * d[3] * d[7]
        - d[0] * d[5] * d[7]
        - d[1] * d[3] * d[8]
        - d[2] * d[4] * d[6]
}

/// The integration points of the element type (`GetNIP`,
/// `GetIntegrationPoint`), without weights.
fn integration_points(typ: ElementType) -> &'static [[f64; 3]] {
    const TET: [[f64; 3]; 1] = [[0.25, 0.25, 0.25]];
    const TET10: [[f64; 3]; 8] = [
        [0.585410196624969, 0.138196601125011, 0.138196601125011],
        [0.138196601125011, 0.585410196624969, 0.138196601125011],
        [0.138196601125011, 0.138196601125011, 0.585410196624969],
        [0.138196601125011, 0.138196601125011, 0.138196601125011],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 0.0],
    ];
    match typ {
        ElementType::Tet => &TET,
        ElementType::Tet10 => &TET10,
        _ => &[],
    }
}

/// The shape functions' derivatives at `p` (`GetDShape`), `dshape[j][k]`
/// the derivative of shape `j` by coordinate `k`. Quadratic tets as
/// upstream's automatic differentiation computes them.
fn dshape(typ: ElementType, p: &[f64; 3]) -> Vec<[f64; 3]> {
    match typ {
        ElementType::Tet => vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, -1.0, -1.0]],
        ElementType::Tet10 => {
            // (value, derivatives) of the barycentric coordinates
            let lam = [
                (p[0], [1.0, 0.0, 0.0]),
                (p[1], [0.0, 1.0, 0.0]),
                (p[2], [0.0, 0.0, 1.0]),
                (1.0 - p[0] - p[1] - p[2], [-1.0, -1.0, -1.0]),
            ];
            // (c * a) * b with automatic differentiation
            let prod = |c: f64, a: (f64, [f64; 3]), b: (f64, [f64; 3])| {
                let (ca, cda) = (c * a.0, [c * a.1[0], c * a.1[1], c * a.1[2]]);
                [0, 1, 2].map(|i| ca * b.1[i] + b.0 * cda[i])
            };
            let vertex = |l: (f64, [f64; 3])| prod(2.0, l, (l.0 - 0.5, l.1));
            let edge = |a: usize, b: usize| prod(4.0, lam[a], lam[b]);
            vec![
                vertex(lam[0]),
                vertex(lam[1]),
                vertex(lam[2]),
                vertex(lam[3]),
                edge(0, 1),
                edge(0, 2),
                edge(0, 3),
                edge(1, 2),
                edge(1, 3),
                edge(2, 3),
            ]
        }
        _ => Vec::new(),
    }
}

/// `trans = pmat * dshape^T` (`CalcABt`), the point matrix given by
/// column.
fn transformation(pmat: &[[f64; 3]], ds: &[[f64; 3]]) -> Mat3 {
    let mut trans = [0.0; 9];
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = 0.0;
            for k in 0..pmat.len() {
                sum += pmat[k][i] * ds[k][j];
            }
            trans[3 * i + j] = sum;
        }
    }
    trans
}

/// The Frobenius norm of `m`, summed in storage order.
fn frobenius(m: &Mat3) -> f64 {
    let mut frob = 0.0;
    for x in m {
        frob += x * x;
    }
    frob.sqrt()
}

impl Element {
    /// The coordinates of the element's points (`GetPointMatrix`).
    fn point_matrix(&self, points: &[MeshPoint]) -> Vec<[f64; 3]> {
        self.pnums()
            .iter()
            .map(|pi| {
                let p = points[pi.idx().expect("invalid point")].point();
                [p[0], p[1], p[2]]
            })
            .collect()
    }

    /// The determinants of the element's Jacobian at its integration points
    /// (`GetTransformation` with `GetNIP`): one for linear tets, eight for
    /// quadratic ones, none for other types.
    pub fn transformation_dets(&self, points: &[MeshPoint]) -> Vec<f64> {
        let pmat = self.point_matrix(points);
        integration_points(self.typ()).iter().map(|ip| det3(&transformation(&pmat, &dshape(self.typ(), ip)))).collect()
    }

    /// The Jacobian badness (`CalcJacobianBadness`).
    pub fn calc_jacobian_badness(&self, points: &[MeshPoint]) -> f64 {
        let ips = integration_points(self.typ());
        let pmat = self.point_matrix(points);
        let mut err = 0.0;
        for ip in ips {
            let trans = transformation(&pmat, &dshape(self.typ(), ip));
            let frob = frobenius(&trans) / 3.0;
            let det = det3(&trans);
            if det <= 0.0 {
                err += 1e12;
            } else {
                err += frob * frob * frob / det;
            }
        }
        err / ips.len() as f64
    }

    /// The Jacobian badness and its derivative when point `pi` (1-based)
    /// moves in direction `dir` (`CalcJacobianBadnessDirDeriv`).
    pub fn calc_jacobian_badness_dir_deriv(&self, points: &[MeshPoint], pi: usize, dir: &Vec3) -> (f64, f64) {
        let ips = integration_points(self.typ());
        let pmat = self.point_matrix(points);
        let mut vmat = vec![[0.0; 3]; self.np()];
        vmat[pi - 1] = [dir[0], dir[1], dir[2]];
        let (mut err, mut dd) = (0.0, 0.0);
        for ip in ips {
            let ds = dshape(self.typ(), ip);
            let trans = transformation(&pmat, &ds);
            let dtrans = transformation(&vmat, &ds);

            let mut frob = frobenius(&trans);
            let mut dfrob = 0.0;
            for j in 0..9 {
                dfrob += trans[j] * dtrans[j];
            }
            dfrob /= frob;
            frob /= 3.0;
            dfrob /= 3.0;

            let det = det3(&trans);
            let mut ddet = 0.0;
            for j in 0..3 {
                let mut hmat = trans;
                for k in 0..3 {
                    hmat[3 * k + j] = dtrans[3 * k + j];
                }
                ddet += det3(&hmat);
            }

            if det <= 0.0 {
                err += 1e12;
            } else {
                err += frob * frob * frob / det;
                dd += (3.0 * frob * frob * dfrob * det - frob * frob * frob * ddet) / (det * det);
            }
        }
        let nip = ips.len() as f64;
        (err / nip, dd / nip)
    }

    /// The Jacobian badness and its gradient with respect to point `pi`
    /// (1-based) (`CalcJacobianBadnessGradient`).
    pub fn calc_jacobian_badness_gradient(&self, points: &[MeshPoint], pi: usize) -> (f64, Vec3) {
        let ips = integration_points(self.typ());
        let pmat = self.point_matrix(points);
        let mut vmat = vec![[0.0; 3]; self.np()];
        vmat[pi - 1] = [1.0; 3];
        let mut err = 0.0;
        let mut grad = Vec3::splat(0.0);
        let get = |m: &Mat3, r: usize, c: usize| m[3 * (r - 1) + (c - 1)];
        for ip in ips {
            let ds = dshape(self.typ(), ip);
            let trans = transformation(&pmat, &ds);
            let dtrans = transformation(&vmat, &ds);

            let frob = frobenius(&trans);
            let mut dfrob = [0.0; 3];
            for (k, df) in dfrob.iter_mut().enumerate() {
                for j in 1..=3 {
                    *df += get(&trans, k + 1, j) * get(&dtrans, k + 1, j);
                }
                *df /= 3.0 * frob;
            }
            let frob = frob / 3.0;

            let det = det3(&trans);
            let mut ddet = [0.0; 3];
            for k in 1..=3 {
                let km1 = if k > 1 { k - 1 } else { 3 };
                let kp1 = if k < 3 { k + 1 } else { 1 };
                for j in 1..=3 {
                    let jm1 = if j > 1 { j - 1 } else { 3 };
                    let jp1 = if j < 3 { j + 1 } else { 1 };
                    ddet[k - 1] += get(&dtrans, k, j)
                        * (get(&trans, km1, jm1) * get(&trans, kp1, jp1)
                            - get(&trans, km1, jp1) * get(&trans, kp1, jm1));
                }
            }

            if det <= 0.0 {
                err += 1e12;
            } else {
                err += frob * frob * frob / det;
                let fac = (frob * frob) / (det * det);
                for j in 0..3 {
                    grad[j] += fac * (3.0 * dfrob[j] * det - frob * ddet[j]);
                }
            }
        }
        let nip = ips.len() as f64;
        err /= nip;
        grad *= 1.0 / nip;
        (err, grad)
    }
}

/// The integration points of a triangle or quad (`Element2d::GetNIP`,
/// `GetIntegrationPoint`), by point count.
fn integration_points_2d(np: usize) -> &'static [[f64; 2]] {
    const TRIG: [[f64; 2]; 1] = [[1.0 / 3.0, 1.0 / 3.0]];
    const QUAD: [[f64; 2]; 4] = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
    match np {
        3 => &TRIG,
        4 => &QUAD,
        _ => &[],
    }
}

/// The shape derivatives of a triangle or quad at `p`
/// (`Element2d::GetDShape`), `dshape[j][k]` shape `j` by coordinate `k`.
fn dshape_2d(np: usize, p: &[f64; 2]) -> Vec<[f64; 2]> {
    match np {
        3 => vec![[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]],
        4 => vec![[-(1.0 - p[1]), -(1.0 - p[0])], [1.0 - p[1], -p[0]], [p[1], p[0]], [-p[1], 1.0 - p[0]]],
        _ => Vec::new(),
    }
}

/// The Jacobian badness of the plane triangle or quad with the corners
/// `pts` (`Element2d::CalcJacobianBadness`): the mean over the integration
/// points of `(|J|_F / 2)^2 / det J`, 1 for a square or an equilateral
/// triangle, `1e12` where inverted.
pub fn jacobian_badness_2d(pts: &[[f64; 2]]) -> f64 {
    let np = pts.len();
    let ips = integration_points_2d(np);
    let mut err = 0.0;
    for ip in ips {
        let ds = dshape_2d(np, ip);
        // CalcABt (pmat, dshape, trans)
        let mut trans = [0.0; 4];
        for i in 0..2 {
            for j in 0..2 {
                let mut sum = 0.0;
                for k in 0..np {
                    sum += pts[k][i] * ds[k][j];
                }
                trans[2 * i + j] = sum;
            }
        }
        let mut frob = 0.0;
        for x in &trans {
            frob += x * x;
        }
        let frob = frob.sqrt() / 2.0;
        let det = trans[0] * trans[3] - trans[1] * trans[2];
        if det <= 0.0 {
            err += 1e12;
        } else {
            err += frob * frob / det;
        }
    }
    err / ips.len() as f64
}

impl crate::element::Element2d {
    /// The Jacobian badness of the surface element projected onto the plane
    /// normal to `n` (`Element2d::CalcJacobianBadness(points, n)`), with
    /// upstream's unnormalized in-plane axes `n.GetNormal()` and
    /// `n x n.GetNormal()`.
    pub fn calc_jacobian_badness_n(&self, points: &[MeshPoint], n: &Vec3) -> f64 {
        let t1 = n.normal();
        let t2 = n.cross(&t1);
        let pts: Vec<[f64; 2]> = self
            .pnums()
            .iter()
            .map(|pi| {
                let p = points[pi.idx().expect("invalid point")].point();
                [p[0] * t1[0] + p[1] * t1[1] + p[2] * t1[2], p[0] * t2[0] + p[1] * t2[1] + p[2] * t2[2]]
            })
            .collect();
        jacobian_badness_2d(&pts)
    }
}

/// The Jacobian badness of a plane triangle or quad and its derivative when
/// corner `pi` (1-based) moves in direction `dir`
/// (`Element2d::CalcJacobianBadnessDirDeriv`): quads by their corner
/// differences, returning `1e12` (and derivative 0) as soon as one corner is
/// inverted.
pub fn jacobian_badness_dir_deriv_2d(pts: &[[f64; 2]], pi: usize, dir: [f64; 2]) -> (f64, f64) {
    let np = pts.len();
    let mut vmat = vec![[0.0; 2]; np];
    vmat[pi - 1] = dir;
    if np == 4 {
        const QIP: [[usize; 4]; 4] = [[0, 1, 0, 3], [0, 1, 1, 2], [3, 2, 0, 3], [3, 2, 1, 2]];
        let (mut err, mut dd) = (0.0, 0.0);
        for q in &QIP {
            let [ix1, ix2, iy1, iy2] = *q;
            // row-major: (0,0), (0,1), (1,0), (1,1)
            let jac = |m: &[[f64; 2]]| {
                [m[ix2][0] - m[ix1][0], m[iy2][0] - m[iy1][0], m[ix2][1] - m[ix1][1], m[iy2][1] - m[iy1][1]]
            };
            let trans = jac(pts);
            let det = trans[0] * trans[3] - trans[2] * trans[1];
            if det <= 0.0 {
                return (1e12, 0.0);
            }
            let dtrans = jac(&vmat);
            let (frob, dfrob) = frob_dfrob(&trans, &dtrans);
            let ddet = dtrans[0] * trans[3] - trans[1] * dtrans[2] + trans[0] * dtrans[3] - dtrans[1] * trans[2];
            err += frob * frob / det;
            dd += (2.0 * frob * dfrob * det - frob * frob * ddet) / (det * det);
        }
        return (err / 4.0, dd / 4.0);
    }

    let ips = integration_points_2d(np);
    let (mut err, mut dd) = (0.0, 0.0);
    for ip in ips {
        let ds = dshape_2d(np, ip);
        let tr = |m: &[[f64; 2]]| {
            let mut t = [0.0; 4];
            for i in 0..2 {
                for j in 0..2 {
                    let mut sum = 0.0;
                    for k in 0..np {
                        sum += m[k][i] * ds[k][j];
                    }
                    t[2 * i + j] = sum;
                }
            }
            t
        };
        let trans = tr(pts);
        let dtrans = tr(&vmat);
        let (frob, dfrob) = frob_dfrob(&trans, &dtrans);
        let det = trans[0] * trans[3] - trans[2] * trans[1];
        let ddet = dtrans[0] * trans[3] - trans[1] * dtrans[2] + trans[0] * dtrans[3] - dtrans[1] * trans[2];
        if det <= 0.0 {
            err += 1e12;
        } else {
            err += frob * frob / det;
            dd += (2.0 * frob * dfrob * det - frob * frob * ddet) / (det * det);
        }
    }
    let nip = ips.len() as f64;
    (err / nip, dd / nip)
}

/// Half the Frobenius norm of `trans` and its derivative along `dtrans`.
fn frob_dfrob(trans: &[f64; 4], dtrans: &[f64; 4]) -> (f64, f64) {
    let mut frob = 0.0;
    for x in trans {
        frob += x * x;
    }
    let frob = frob.sqrt();
    let mut dfrob = 0.0;
    for j in 0..4 {
        dfrob += trans[j] * dtrans[j];
    }
    let dfrob = dfrob / frob;
    (frob / 2.0, dfrob / 2.0)
}
