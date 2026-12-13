//! Element quality measures (`meshtool.cpp`, and `WrongOrientation` from
//! `smoothing3.cpp`).

use netgen_gprim::point::determinant;
use netgen_gprim::{dist2, Point3, Vec3};
use netgen_mesh::{Element, ElementType, MeshPoint};

use crate::params::MeshingParameters;
use netgen_gprim::math::libm;

/// Badness of a tet (`CalcTetBadness`): 1 for the regular tet, growing as it
/// degenerates, `1e24` for inverted ones; with `h > 0` plus a size term.
/// Raised to `mp.opterrpow` (at least 1).
pub fn calc_tet_badness(p1: &Point3, p2: &Point3, p3: &Point3, p4: &Point3, h: f64, mp: &MeshingParameters) -> f64 {
    let v1: Vec3 = *p2 - *p1;
    let v2: Vec3 = *p3 - *p1;
    let v3: Vec3 = *p4 - *p1;
    let vol = determinant(&v1, &v2, &v3) * (-0.166666666666666);
    let ll1 = v1.length2();
    let ll2 = v2.length2();
    let ll3 = v3.length2();
    let ll4 = dist2(p2, p3);
    let ll5 = dist2(p2, p4);
    let ll6 = dist2(p3, p4);
    let ll = ll1 + ll2 + ll3 + ll4 + ll5 + ll6;
    let l = ll.sqrt();
    let lll = l * ll;
    if vol <= 1e-24 * lll {
        return 1e24;
    }
    let mut err = 0.0080187537 * lll / vol;
    if h > 0.0 {
        err += ll / (h * h) + h * h * (1.0 / ll1 + 1.0 / ll2 + 1.0 / ll3 + 1.0 / ll4 + 1.0 / ll5 + 1.0 / ll6) - 12.0;
    }
    let mut teterrpow = mp.opterrpow;
    if teterrpow < 1.0 {
        teterrpow = 1.0;
    }
    if teterrpow == 1.0 {
        return err;
    }
    if teterrpow == 2.0 {
        return err * err;
    }
    libm::pow(err, teterrpow)
}

fn pt(points: &[MeshPoint], el: &Element, i: usize) -> Point3 {
    *points[el[i].idx().expect("invalid point")].point()
}

/// Badness of a volume element: [`calc_tet_badness`] for tets, 0 otherwise
/// (`CalcBad`).
pub fn calc_bad(points: &[MeshPoint], el: &Element, h: f64, mp: &MeshingParameters) -> f64 {
    if el.typ() == ElementType::Tet {
        calc_tet_badness(&pt(points, el, 0), &pt(points, el, 1), &pt(points, el, 2), &pt(points, el, 3), h, mp)
    } else {
        0.0
    }
}

/// Is the tet inverted (positive `(v1 x v2) . v3`)? (`WrongOrientation`)
pub fn wrong_orientation(points: &[MeshPoint], el: &Element) -> bool {
    let p1 = pt(points, el, 0);
    let v1: Vec3 = pt(points, el, 1) - p1;
    let v2: Vec3 = pt(points, el, 2) - p1;
    let v3: Vec3 = pt(points, el, 3) - p1;
    v1.cross(&v2) * v3 > 0.0
}

/// [`wrong_orientation`] for four points (`WrongOrientation(p1, p2, p3, p4)`
/// of `improve3.cpp`).
pub fn wrong_orientation_pts(p: &[Point3; 4]) -> bool {
    let v1: Vec3 = p[1] - p[0];
    let v2: Vec3 = p[2] - p[0];
    let v3: Vec3 = p[3] - p[0];
    v1.cross(&v2) * v3 > 0.0
}
