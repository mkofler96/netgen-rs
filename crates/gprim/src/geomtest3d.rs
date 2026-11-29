//! Intersection tests, circumcenters and distances (`geomtest3d.hpp` /
//! `geomtest3d.cpp`).
//!
//! Upstream passes arrays of `const Point<3>*`; here they are arrays of
//! references, so callers can pass points that live anywhere without copying.
//! Upstream's debug output to `testout` is dropped.

use crate::geom3d::{solve_linear_system, transpose};
use crate::mat::{Inverse, Mat, Mat2};
use crate::point::{dist, dist2, Point2, Point3, Vec2, Vec3};

/// Does the segment `line` intersect the closed triangle `tri`?
/// (`IntersectTriangleLine`)
///
/// Returns `false` if the segment is (nearly) parallel to the triangle.
pub fn intersect_triangle_line(tri: [&Point3; 3], line: [&Point3; 2]) -> bool {
    let vl = *line[1] - *line[0];
    let vt1 = *tri[1] - *tri[0];
    let vt2 = *tri[2] - *tri[0];
    let vrs = *line[0] - *tri[0];

    let mut a = crate::mat::Mat3::splat(0.0);
    for i in 0..3 {
        a[(i, 0)] = -vl[i];
        a[(i, 1)] = vt1[i];
        a[(i, 2)] = vt2[i];
    }
    let det = a.det();
    let arel = vl.length() * vt1.length() * vt2.length();
    if det.abs() <= 1e-10 * arel {
        return false;
    }
    let lami = a.inverse() * vrs;
    lami[0] >= 0.0 && lami[0] <= 1.0 && lami[1] >= 0.0 && lami[2] >= 0.0 && lami[1] + lami[2] <= 1.0
}

/// Point identities for [`intersect_tet_triangle`]: corners with equal ids are
/// treated as the same point.
pub type TetTriIds<'a, T> = (&'a [T; 4], &'a [T; 3]);

/// Does the closed tet intersect the closed triangle in more than a shared
/// corner, edge or face? (`IntersectTetTriangle`)
///
/// Shared corners are detected through `ids` if given, otherwise by distance
/// (relative to the length of the first triangle edge).
pub fn intersect_tet_triangle<T: PartialEq>(
    tet: [&Point3; 4],
    tri: [&Point3; 3],
    ids: Option<TetTriIds<'_, T>>,
) -> bool {
    let diam = dist(tri[0], tri[1]);
    let epsrel = 1e-8;
    let eps = diam * epsrel;
    let eps2 = eps * eps;

    let mut cnt = 0;
    let (mut tetp1, mut tetp2) = (usize::MAX, usize::MAX);
    let (mut trip1, mut trip2) = (usize::MAX, usize::MAX);

    for i in 0..3 {
        for j in 0..4 {
            let same = match ids {
                None => dist2(tet[j], tri[i]) < eps2,
                Some((tetpi, tripi)) => tetpi[j] == tripi[i],
            };
            if same {
                cnt += 1;
                tetp2 = tetp1;
                tetp1 = j;
                trip2 = trip1;
                trip1 = i;
                break;
            }
        }
    }

    match cnt {
        0 => {
            let mut inpi = [true; 3];
            for i in 1..=4 {
                let pi1 = i % 4;
                let pi2 = (i + 1) % 4;
                let pi3 = (i + 2) % 4;
                let pi4 = (i + 3) % 4;
                let v1 = *tet[pi2] - *tet[pi1];
                let v2 = *tet[pi3] - *tet[pi1];
                let v3 = *tet[pi4] - *tet[pi1];
                let mut n = v1.cross(&v2);
                let nl = n.length();
                if v3 * n > 0.0 {
                    n *= -1.0;
                }
                let mut outeri = true;
                for j in 0..3 {
                    let v = *tri[j] - *tet[pi1];
                    if v * n < eps * nl {
                        outeri = false;
                    } else {
                        inpi[j] = false;
                    }
                }
                if outeri {
                    return false;
                }
            }
            if inpi.iter().any(|&b| b) {
                return true;
            }
            for i in 0..3 {
                for j in i + 1..4 {
                    if intersect_triangle_line(tri, [tet[i], tet[j]]) {
                        return true;
                    }
                }
            }
            for i in 0..4 {
                let tetf = [tet[i % 4], tet[(i + 1) % 4], tet[(i + 2) % 4]];
                for j in 0..3 {
                    if intersect_triangle_line(tetf, [tri[j], tri[(j + 1) % 3]]) {
                        return true;
                    }
                }
            }
            false
        }
        1 => {
            let mut trip2 = 0;
            while trip2 == trip1 {
                trip2 += 1;
            }
            let trip3 = 3 - trip1 - trip2;
            let mut tetp2 = 0;
            while tetp2 == tetp1 {
                tetp2 += 1;
            }
            let mut tetp3 = 0;
            while tetp3 == tetp1 || tetp3 == tetp2 {
                tetp3 += 1;
            }
            let tetp4 = 6 - tetp1 - tetp2 - tetp3;

            let vtri1 = *tri[trip2] - *tri[trip1];
            let vtri2 = *tri[trip3] - *tri[trip1];
            let ntri = vtri1.cross(&vtri2);

            let o = tet[tetp1];
            let faces = [(tetp2, tetp3), (tetp3, tetp4), (tetp4, tetp2)];
            for (a, b) in faces {
                let vtet1 = *tet[a] - *o;
                let vtet2 = *tet[b] - *o;
                let ntet = vtet1.cross(&vtet2);
                let mut crline = ntri.cross(&ntet);
                let lcrline = crline.length();
                if lcrline < eps * eps * eps * eps {
                    continue;
                }
                if vtri1 * crline + vtri2 * crline < 0.0 {
                    crline *= -1.0;
                }
                crline /= lcrline;
                let (lam1, lam2) = local_coordinates(&vtri1, &vtri2, &crline);
                let (lam3, lam4) = local_coordinates(&vtet1, &vtet2, &crline);
                if lam1 > -epsrel && lam2 > -epsrel && lam3 > -epsrel && lam4 > -epsrel {
                    return true;
                }
            }
            false
        }
        2 => {
            let mut tetp3 = 0;
            while tetp3 == tetp1 || tetp3 == tetp2 {
                tetp3 += 1;
            }
            let tetp4 = 6 - tetp1 - tetp2 - tetp3;
            let trip3 = 3 - trip1 - trip2;

            let vtri = *tri[trip3] - *tri[trip1];
            let mut vtet1 = *tet[tetp3] - *tri[trip1];
            let mut vtet2 = *tet[tetp4] - *tri[trip1];
            let mut n = *tri[trip2] - *tri[trip1];
            n /= n.length();
            vtet1 -= (n * vtet1) * n;
            vtet2 -= (n * vtet2) * n;
            let (lam1, lam2) = local_coordinates(&vtet1, &vtet2, &vtri);
            !(lam1 < -epsrel || lam2 < -epsrel)
        }
        3 => false,
        _ => true,
    }
}

/// Do two triangles that share no corner intersect? Triangles sharing a corner
/// (by distance) are reported as not intersecting (`IntersectTriangleTriangle`).
pub fn intersect_triangle_triangle(tri1: [&Point3; 3], tri2: [&Point3; 3]) -> bool {
    let diam = dist(tri1[0], tri1[1]);
    let eps = diam * 1e-8;
    let eps2 = eps * eps;
    let shared = (0..3).filter(|&i| (0..3).any(|j| dist2(tri1[j], tri2[i]) < eps2)).count();
    if shared != 0 {
        return false;
    }
    (0..3).any(|i| intersect_triangle_line(tri1, [tri2[i], tri2[(i + 1) % 3]]))
        || (0..3).any(|i| intersect_triangle_line(tri2, [tri1[i], tri1[(i + 1) % 3]]))
}

/// Coefficients `(lam1, lam2)` of the projection of `v` onto the span of
/// `e1, e2` (`LocalCoordinates`).
pub fn local_coordinates(e1: &Vec3, e2: &Vec3, v: &Vec3) -> (f64, f64) {
    let m11 = *e1 * *e1;
    let m12 = *e1 * *e2;
    let m22 = *e2 * *e2;
    let rs1 = *v * *e1;
    let rs2 = *v * *e2;
    let det = m11 * m22 - m12 * m12;
    ((rs1 * m22 - rs2 * m12) / det, (m11 * rs2 - m12 * rs1) / det)
}

/// Center of the sphere through four points, `None` if degenerate
/// (`CalcSphereCenter`).
pub fn calc_sphere_center(pts: [&Point3; 4]) -> Option<Point3> {
    let mut row1 = *pts[1] - *pts[0];
    let mut row2 = *pts[2] - *pts[0];
    let mut row3 = *pts[3] - *pts[0];
    let rhs = Vec3::new(0.5 * (row1 * row1), 0.5 * (row2 * row2), 0.5 * (row3 * row3));
    transpose(&mut row1, &mut row2, &mut row3);
    let sol = solve_linear_system(&row1, &row2, &row3, &rhs)?;
    Some(*pts[0] + sol)
}

/// Circumcenter of a triangle in 3D, `None` if degenerate (`CalcTriangleCenter`).
pub fn calc_triangle_center(pts: [&Point3; 3]) -> Option<Point3> {
    let h = dist(pts[0], pts[1]);
    let v1 = *pts[1] - *pts[0];
    let v2 = *pts[2] - *pts[0];
    let rs = Vec2::new(v1 * v1, v2 * v2);
    let a12 = 2. * (v1 * v2);
    let a: Mat2 = Mat([[2. * rs[0], a12], [a12, 2. * rs[1]]]);
    if a.det().abs() <= 1e-12 * h * h {
        return None;
    }
    let sol = a.inverse() * rs;
    let mut c = *pts[0];
    c += sol[0] * v1;
    c += sol[1] * v2;
    Some(c)
}

/// Radius of the cylinder with axis direction `p2 - p1` through all four
/// points (`ComputeCylinderRadius(p1, p2, p3, p4)`).
pub fn compute_cylinder_radius(p1: &Point3, p2: &Point3, p3: &Point3, p4: &Point3) -> f64 {
    let v12 = *p2 - *p1;
    let v13 = *p3 - *p1;
    let v14 = *p4 - *p1;
    let mut n1 = v12.cross(&v13);
    let mut n2 = v14.cross(&v12);
    let n1l = n1.length();
    let n2l = n2.length();
    n1 /= n1l;
    n2 /= n2l;
    let v12len = v12.length();
    compute_cylinder_radius_normals(&n1, &n2, n1l / v12len, n2l / v12len)
}

/// Radius of the cylinder fitting two triangles with normals `n1, n2` and
/// heights `h1, h2` over their common edge; `1e20` if (nearly) flat
/// (`ComputeCylinderRadius(n1, n2, h1, h2)`).
pub fn compute_cylinder_radius_normals(n1: &Vec3, n2: &Vec3, h1: f64, h2: f64) -> f64 {
    let n11 = *n1 * *n1;
    let n12 = *n1 * *n2;
    let n22 = *n2 * *n2;
    let det = n11 * n22 - n12 * n12;
    if det.abs() < 1e-14 * n11 * n22 {
        return 1e20;
    }
    let mut t1 = (n22 / det) * *n1 + (-n12 / det) * *n2;
    let mut t2 = (-n12 / det) * *n1 + (n11 / det) * *n2;
    t1 /= t1.length();
    t2 /= t2.length();
    let lam1 = 0.5 * h2 / (*n1 * t1);
    let lam2 = 0.5 * h1 / (*n2 * t2);
    (lam1 * *n1 + lam2 * *n2).length()
}

macro_rules! min_dist_lp2 {
    ($lp1:expr, $lp2:expr, $p:expr) => {{
        let v = *$lp2 - *$lp1;
        let vlp = *$p - *$lp1;
        let num = v * vlp;
        let den = v * v;
        if num <= 0.0 {
            dist2($lp1, $p)
        } else if num >= den {
            dist2($lp2, $p)
        } else if den > 0.0 {
            vlp.length2() - num * num / den
        } else {
            vlp.length2()
        }
    }};
}

/// Squared distance of `p` to the segment `[lp1, lp2]` in 2D (`MinDistLP2`).
pub fn min_dist_lp2_2d(lp1: &Point2, lp2: &Point2, p: &Point2) -> f64 {
    min_dist_lp2!(lp1, lp2, p)
}

/// Squared distance of `p` to the segment `[lp1, lp2]` (`MinDistLP2`).
pub fn min_dist_lp2(lp1: &Point3, lp2: &Point3, p: &Point3) -> f64 {
    min_dist_lp2!(lp1, lp2, p)
}

/// Like [`min_dist_lp2`], also returning the segment parameter `lam` in
/// `[0, 1]` of the closest point (`MinDistLP2(..., double & lam)`).
pub fn min_dist_lp2_lam(lp1: &Point3, lp2: &Point3, p: &Point3) -> (f64, f64) {
    let v = *lp2 - *lp1;
    let vlp = *p - *lp1;
    let num = v * vlp;
    let den = v * v;
    if num <= 0.0 {
        return (dist2(lp1, p), 0.0);
    }
    if num >= den {
        return (dist2(lp2, p), 1.0);
    }
    let lam = num / den;
    let d = if den > 0.0 { vlp.length2() - num * num / den } else { vlp.length2() };
    (d, lam)
}

/// Squared distance of `p` to the triangle `[tp1, tp2, tp3]` (`MinDistTP2`).
pub fn min_dist_tp2(tp1: &Point3, tp2: &Point3, tp3: &Point3, p: &Point3) -> f64 {
    let e1 = *tp2 - *tp1;
    let e2 = *tp3 - *tp1;
    let (lam1, lam2) = local_coordinates(&e1, &e2, &(*p - *tp1));
    let in1 = lam1 >= 0.0;
    let in2 = lam2 >= 0.0;
    let in3 = lam1 + lam2 <= 1.0;
    if in1 && in2 && in3 {
        let pp = *tp1 + lam1 * e1 + lam2 * e2;
        return dist2(p, &pp);
    }
    // explicit comparisons rather than f64::min, to match upstream with NaNs
    let mut res = dist2(tp1, p);
    for (skip, a, b) in [(in1, tp1, tp3), (in2, tp1, tp2), (in3, tp2, tp3)] {
        if !skip {
            let hv = min_dist_lp2(a, b, p);
            if hv < res {
                res = hv;
            }
        }
    }
    res
}

/// Squared distance of `p` to the triangle `[tp1, tp2, tp3]` in 2D
/// (`MinDistTP2` for `Point<2>`).
pub fn min_dist_tp2_2d(tp1: &Point2, tp2: &Point2, tp3: &Point2, p: &Point2) -> f64 {
    let lift = |q: &Point2| Point3::new(q[0], q[1], 0.0);
    min_dist_tp2(&lift(tp1), &lift(tp2), &lift(tp3), &lift(p))
}

/// Squared distance between the segments `[l1p1, l1p2]` and `[l2p1, l2p2]`,
/// with the segment parameters `(lam1, lam2)` of the closest points
/// (`MinDistLL2`).
///
/// Quirk kept from upstream: when the closest points are not both interior,
/// the returned parameters are not always those of the closest pair, because
/// upstream's intermediate `MinDistLP2` calls overwrite them even when they
/// don't win. Only the distance is reliable in that case.
pub fn min_dist_ll2(l1p1: &Point3, l1p2: &Point3, l2p1: &Point3, l2p2: &Point3) -> (f64, f64, f64) {
    let l1l2 = *l2p1 - *l1p1;
    let v1 = *l1p2 - *l1p1;
    let v2 = *l2p2 - *l2p1;

    let a11 = v1 * v1;
    let a12 = -(v1 * v2);
    let a22 = v2 * v2;
    let rs1 = l1l2 * v1;
    let rs2 = -(l1l2 * v2);

    let mut det = a11 * a22 - a12 * a12;
    if det < 1e-14 * a11 * a22 {
        det = 1e-14 * a11 * a22; // regularization should be stable
    }
    if det < 1e-20 {
        det = 1e-20;
    }

    let mut lam1 = (a22 * rs1 - a12 * rs2) / det;
    let mut lam2 = (-a12 * rs1 + a11 * rs2) / det;

    if (0.0..=1.0).contains(&lam1) && (0.0..=1.0).contains(&lam2) {
        let v = l1l2 + (-lam1) * v1 + lam2 * v2;
        return (v.length2(), lam1, lam2);
    }

    // Equivalent to upstream's sequence of MinDistLP2 calls writing into
    // lam1/lam2 by reference: lam1 ends up as the parameter of l2p2 on segment
    // 1 (unless an endpoint of segment 1 wins), and lam2 always as the
    // parameter of l1p2 on segment 2.
    let (mut minv, _) = min_dist_lp2_lam(l1p1, l1p2, l2p1);
    let (hv, l1) = min_dist_lp2_lam(l1p1, l1p2, l2p2);
    lam1 = l1;
    if hv < minv {
        minv = hv;
    }
    let (hv, _) = min_dist_lp2_lam(l2p1, l2p2, l1p1);
    if hv < minv {
        lam1 = 0.;
        minv = hv;
    }
    let (hv, l2) = min_dist_lp2_lam(l2p1, l2p2, l1p2);
    lam2 = l2;
    if hv < minv {
        lam1 = 1.;
        minv = hv;
    }
    (minv, lam1, lam2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    #[test]
    fn triangle_line() {
        let (a, b, c) = (p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 0.));
        assert!(intersect_triangle_line([&a, &b, &c], [&p(0.2, 0.2, -1.), &p(0.2, 0.2, 1.)]));
        assert!(!intersect_triangle_line([&a, &b, &c], [&p(0.8, 0.8, -1.), &p(0.8, 0.8, 1.)]));
        assert!(!intersect_triangle_line([&a, &b, &c], [&p(0.2, 0.2, 0.5), &p(0.2, 0.2, 1.)]));
    }

    #[test]
    fn centers() {
        let (a, b, c, d) = (p(0., 0., 0.), p(2., 0., 0.), p(0., 2., 0.), p(0., 0., 2.));
        let s = calc_sphere_center([&a, &b, &c, &d]).unwrap();
        assert!((s - p(1., 1., 1.)).length() < 1e-14);
        let t = calc_triangle_center([&a, &b, &c]).unwrap();
        assert!((t - p(1., 1., 0.)).length() < 1e-14);
        assert!(calc_triangle_center([&a, &b, &p(4., 0., 0.)]).is_none());
    }

    #[test]
    fn distances() {
        assert_eq!(min_dist_lp2(&p(0., 0., 0.), &p(2., 0., 0.), &p(1., 3., 0.)), 9.0);
        assert_eq!(min_dist_lp2(&p(0., 0., 0.), &p(2., 0., 0.), &p(-1., 0., 0.)), 1.0);
        assert_eq!(min_dist_tp2(&p(0., 0., 0.), &p(1., 0., 0.), &p(0., 1., 0.), &p(0.2, 0.2, 2.)), 4.0);
        let (d, l1, l2) = min_dist_ll2(&p(0., 0., 0.), &p(2., 0., 0.), &p(1., -1., 1.), &p(1., 1., 1.));
        assert!((d - 1.0).abs() < 1e-14 && (l1 - 0.5).abs() < 1e-14 && (l2 - 0.5).abs() < 1e-14);
    }

    #[test]
    fn cylinder_radius() {
        // four points on a cylinder of radius 2 around the z-axis
        let r = compute_cylinder_radius(&p(2., 0., 0.), &p(2., 0., 1.), &p(0., 2., 0.), &p(0., -2., 0.5));
        assert!((r - 2.0).abs() < 1e-12, "{r}");
    }

    #[test]
    fn tet_triangle() {
        let tet = [&p(0., 0., 0.), &p(1., 0., 0.), &p(0., 1., 0.), &p(0., 0., 1.)];
        let inside = [&p(0.1, 0.1, 0.1), &p(0.2, 0.1, 0.1), &p(0.1, 0.2, 0.1)];
        let outside = [&p(2., 2., 2.), &p(3., 2., 2.), &p(2., 3., 2.)];
        assert!(intersect_tet_triangle::<i32>(tet, inside, None));
        assert!(!intersect_tet_triangle::<i32>(tet, outside, None));
        // a triangle sharing a tet face doesn't count
        let face = [tet[0], tet[1], tet[2]];
        assert!(!intersect_tet_triangle::<i32>(tet, face, None));
    }
}
