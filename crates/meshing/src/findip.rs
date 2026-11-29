//! Inner point of a closed group of triangles (`findip.hpp`): minimizes
//! `max_i (a_i . x + c_i)` over the face planes (outward unit normals
//! `a_i`) with a simplex-like active-set iteration.

use netgen_gprim::mat::Inverse;
use netgen_gprim::{dist, Mat3, Point3, Vec3};

use crate::index::LocalPointIndex;
use crate::mini::MiniElement2d;

/// `Minimize`: the best vertex of the active set `act` (5 constraints) when
/// dropping one of them; updates `x`, `f` and the kept constraints `sol`.
fn minimize(a: &[Vec3], c: &[f64], act: &[usize; 5], x: &mut Vec3, f: &mut f64, sol: &mut [usize; 4]) {
    *f = 1e99;
    for j in 0..5 {
        let mut act1 = [0; 4];
        let mut k = 0;
        for hk in 0..4 {
            if hk == j {
                k += 1;
            }
            act1[hk] = act[k];
            k += 1;
        }
        let mut m = Mat3::splat(0.0);
        let mut rs = Vec3::splat(0.0);
        for k in 0..3 {
            for l in 0..3 {
                m[(k, l)] = a[act1[0]][l] - a[act1[k + 1]][l];
            }
            rs[k] = c[act1[k + 1]] - c[act1[0]];
        }
        if m.det().abs() > 1e-10 {
            let inv = m.inverse();
            let xmax = inv * rs;
            let mut fmax = -1e10;
            for k in 0..5 {
                let ak = a[act[k]];
                let hd = xmax[0] * ak[0] + xmax[1] * ak[1] + xmax[2] * ak[2] + c[act[k]];
                if hd > fmax {
                    fmax = hd;
                }
            }
            if fmax < *f {
                *f = fmax;
                *x = xmax;
                sol.copy_from_slice(&act1);
            }
        }
    }
}

/// A point inside the closed group of triangles `faces` over `points`, if
/// one is found clearly inside (`FindInnerPoint`). The point is returned
/// even when the test fails, like upstream's output parameter.
pub fn find_inner_point(points: &[Point3], faces: &[MiniElement2d<LocalPointIndex>]) -> (bool, Point3) {
    let pt = |li: LocalPointIndex| points[li.idx().expect("invalid local point")];
    let nf = faces.len();
    let mut a = vec![Vec3::splat(0.0); nf + 4];
    let mut c = vec![0.0; nf + 4];
    for (i, f) in faces.iter().enumerate() {
        let p1 = pt(f[0]);
        a[i] = (pt(f[1]) - p1).cross(&(pt(f[2]) - p1));
        let l = a[i].length();
        a[i] /= l;
        c[i] = -(a[i][0] * p1[0] + a[i][1] * p1[1] + a[i][2] * p1[2]);
    }

    let mut center = Vec3::splat(0.0);
    for f in faces {
        for j in 0..3 {
            center += pt(f[j]).to_vector();
        }
    }
    center /= (3 * faces.len()) as f64;

    let mut hmax: f64 = 0.0;
    for f in faces {
        for j in 0..3 {
            let hi = dist(&pt(f[j % 3]), &pt(f[(j + 1) % 3]));
            if hi > hmax {
                hmax = hi;
            }
        }
    }

    a[nf] = Vec3::new(1.0, 0.0, 0.0);
    c[nf] = -center[0] - hmax;
    a[nf + 1] = Vec3::new(0.0, 1.0, 0.0);
    c[nf + 1] = -center[1] - hmax;
    a[nf + 2] = Vec3::new(0.0, 0.0, 1.0);
    c[nf + 2] = -center[2] - hmax;
    a[nf + 3] = Vec3::new(-1.0, -1.0, -1.0);
    c[nf + 3] = center[0] + center[1] + center[2] - 3.0 * hmax;

    let mut act = [0, nf, nf + 1, nf + 2, nf + 3];
    let mut sol = [0; 4];
    let mut x = Vec3::splat(0.0);
    let mut f = 0.0;
    loop {
        minimize(&a, &c, &act, &mut x, &mut f, &mut sol);
        act[..4].copy_from_slice(&sol);
        let mut found = false;
        let mut maxval = f;
        for j in 0..nf {
            let val = x[0] * a[j][0] + x[1] * a[j][1] + x[2] * a[j][2] + c[j];
            if val > maxval + hmax * 1e-6 {
                found = true;
                maxval = val;
                act[4] = j;
            }
        }
        if !found {
            break;
        }
    }
    (f < -1e-5 * hmax, Point3::new(x[0], x[1], x[2]))
}
