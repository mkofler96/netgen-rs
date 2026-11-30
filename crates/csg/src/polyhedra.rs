//! Polyhedra (`polyhedra.hpp` / `polyhedra.cpp`): closed triangulated
//! surfaces; each triangle is a face with its own plane.

use std::any::Any;

use netgen_gprim::geomtest3d::min_dist_tp2;
use netgen_gprim::{dist, BBox, BoxSphere, Inverse, Mat, Point3, Vec3};

use crate::algprim::Plane;
use crate::surface::{InSolid, Primitive, PrimitiveData, Surface};

/// A triangle of a polyhedron (`Polyhedra::Face`).
#[derive(Clone, Debug)]
struct Face {
    pnums: [usize; 3],
    planenr: usize,
    inputnr: i32,
    bbox: BBox<3>,
    w1: Vec3,
    w2: Vec3,
    n: Vec3,
    nn: Vec3,
}

impl Face {
    fn new(pi1: usize, pi2: usize, pi3: usize, points: &[Point3], inputnr: i32) -> Self {
        let mut bbox = BBox::new(points[pi1], points[pi1]);
        bbox.add(&points[pi2]);
        bbox.add(&points[pi3]);
        let v1 = points[pi2] - points[pi1];
        let v2 = points[pi3] - points[pi1];
        let n = v1.cross(&v2);
        let mut nn = n;
        nn.normalize();
        let mut mat: Mat<2, 3> = Mat::splat(0.0);
        for i in 0..3 {
            mat[(0, i)] = v1[i];
            mat[(1, i)] = v2[i];
        }
        let inv = mat.inverse();
        let w1 = Vec3::new(inv[(0, 0)], inv[(1, 0)], inv[(2, 0)]);
        let w2 = Vec3::new(inv[(0, 1)], inv[(1, 1)], inv[(2, 1)]);
        Self { pnums: [pi1, pi2, pi3], planenr: 0, inputnr, bbox, w1, w2, n, nn }
    }
}

const EPS_BASE1: f64 = 1e-8;

fn ray_dir() -> Vec3 {
    Vec3::new(-0.424621, 0.1543, 0.89212238)
}

fn box_intersects(a: &BBox<3>, b: &BBox<3>) -> bool {
    for i in 0..3 {
        if a.pmin()[i] > b.pmax()[i] || a.pmax()[i] < b.pmin()[i] {
            return false;
        }
    }
    true
}

/// A polyhedron (`Polyhedra`).
#[derive(Clone, Debug)]
pub struct Polyhedra {
    pd: PrimitiveData,
    points: Vec<Point3>,
    faces: Vec<Face>,
    planes: Vec<Plane>,
    poly_bbox: BBox<3>,
}

impl Default for Polyhedra {
    fn default() -> Self {
        Self::new()
    }
}

impl Polyhedra {
    /// `Polyhedra ()`
    pub fn new() -> Self {
        Self {
            pd: PrimitiveData { surfaceids: Vec::new(), surfaceactive: Vec::new() },
            points: Vec::new(),
            faces: Vec::new(),
            planes: Vec::new(),
            poly_bbox: BBox::empty(),
        }
    }

    /// `AddPoint`, returns the 1-based number.
    pub fn add_point(&mut self, p: Point3) -> usize {
        if self.points.is_empty() {
            self.poly_bbox = BBox::new(p, p);
        } else {
            self.poly_bbox.add(&p);
        }
        self.points.push(p);
        self.points.len()
    }

    /// `AddFace` with 0-based point numbers.
    ///
    /// # Errors
    ///
    /// If two point numbers are equal.
    pub fn add_face(&mut self, pi1: usize, pi2: usize, pi3: usize, inputnum: i32) -> Result<usize, String> {
        if pi1 == pi2 || pi2 == pi3 || pi3 == pi1 {
            return Err(format!("Illegal point numbers for polyhedron face: {}, {}, {}", pi1 + 1, pi2 + 1, pi3 + 1));
        }
        self.faces.push(Face::new(pi1, pi2, pi3, &self.points, inputnum));
        let (p1, p2, p3) = (self.points[pi1], self.points[pi2], self.points[pi3]);
        let mut n = (p2 - p1).cross(&(p3 - p1));
        n.normalize();
        self.planes.push(Plane::new(p1, n));
        self.pd.surfaceactive.push(1);
        self.pd.surfaceids.push(0);
        self.faces.last_mut().unwrap_or_else(|| unreachable!()).planenr = self.planes.len() - 1;
        Ok(self.faces.len())
    }

    /// The planes of each input face (`GetPolySurfs`).
    pub fn poly_surfs(&self) -> Vec<Vec<usize>> {
        let maxnum = self.faces.iter().map(|f| f.inputnr).max().unwrap_or(-1);
        let mut polysurfs = vec![Vec::new(); (maxnum + 1) as usize];
        for f in &self.faces {
            polysurfs[f.inputnr as usize].push(f.planenr);
        }
        polysurfs
    }

    fn face_box_intersection(&self, fnr: usize, b: &BoxSphere<3>) -> bool {
        let f = &self.faces[fnr];
        if !box_intersects(&f.bbox, b.bbox()) {
            return false;
        }
        let (p1, p2, p3) = (self.points[f.pnums[0]], self.points[f.pnums[1]], self.points[f.pnums[2]]);
        min_dist_tp2(&p1, &p2, &p3, b.center()) < (b.diam() / 2.) * (b.diam() / 2.)
    }

    /// The tangent of the edge between faces of planes `s1` and `s2`
    /// (surface numbers) at `p` (`SpecialPointTangentialVector`).
    pub fn tangential_vector(&self, p: &Point3, s1: i32, s2: i32) -> Vec3 {
        let eps = 1e-10 * self.poly_bbox.diam();
        for f1 in &self.faces {
            for f2 in &self.faces {
                let (si1, si2) = (f1.planenr, f2.planenr);
                if self.pd.surfaceids[si1] != s1 || self.pd.surfaceids[si2] != s2 {
                    continue;
                }
                let n1 = self.planes[si1].normal_vector(p);
                let n2 = self.planes[si2].normal_vector(p);
                let mut t = n1.cross(&n2);
                let pts = &self.points;
                let mut shareedge = false;
                for j in 0..3 {
                    if shareedge {
                        break;
                    }
                    let pj = pts[f1.pnums[j]];
                    let mut v1 = pts[f1.pnums[(j + 1) % 3]] - pj;
                    let smax = v1.length();
                    v1 *= 1. / smax;
                    let pospos = if v1[0].abs() > 0.5 {
                        0
                    } else if v1[1].abs() > 0.5 {
                        1
                    } else {
                        2
                    };
                    let sp = (p[pospos] - pj[pospos]) / v1[pospos];
                    if sp < -eps || sp > smax + eps {
                        continue;
                    }
                    for k in 0..3 {
                        if shareedge {
                            break;
                        }
                        let qk = pts[f2.pnums[k]];
                        let qk1 = pts[f2.pnums[(k + 1) % 3]];
                        let mut v2 = qk1 - qk;
                        v2.normalize();
                        if v2 * v1 > 0.0 {
                            v2 -= v1;
                        } else {
                            v2 += v1;
                        }
                        if v2.length2() > 1e-18 {
                            continue;
                        }
                        let mut sa = (qk[pospos] - pj[pospos]) / v1[pospos];
                        let mut sb = (qk1[pospos] - pj[pospos]) / v1[pospos];
                        if dist(&(pj + sa * v1), &qk) > eps {
                            continue;
                        }
                        if sa > sb {
                            std::mem::swap(&mut sa, &mut sb);
                        }
                        shareedge = (sa < -eps && sb > eps)
                            || (sa < smax - eps && sb > smax + eps)
                            || (sa > -eps && sb < smax + eps);
                        if !shareedge {
                            continue;
                        }
                        sa = if sa > 0. { sa } else { 0. };
                        sb = if sb < smax { sb } else { smax };
                        if sp < sa + eps {
                            shareedge = t * v1 > 0.0;
                        } else if sp > sb - eps {
                            shareedge = t * v1 < 0.0;
                        }
                    }
                }
                if !shareedge {
                    continue;
                }
                t.normalize();
                return t;
            }
        }
        Vec3::new(0., 0., 0.)
    }
}

impl Primitive for Polyhedra {
    fn pdata(&self) -> &PrimitiveData {
        &self.pd
    }
    fn pdata_mut(&mut self) -> &mut PrimitiveData {
        &mut self.pd
    }
    fn as_any_prim(&self) -> &dyn Any {
        self
    }

    fn box_in_solid(&self, b: &BoxSphere<3>) -> InSolid {
        for f in &self.faces {
            if !box_intersects(&f.bbox, b.bbox()) {
                continue;
            }
            let (p1, p2, p3) = (self.points[f.pnums[0]], self.points[f.pnums[1]], self.points[f.pnums[2]]);
            if (f.nn * (p1 - *b.center())).abs() > b.diam() / 2. {
                continue;
            }
            if min_dist_tp2(&p1, &p2, &p3, b.center()) < (b.diam() / 2.) * (b.diam() / 2.) {
                return InSolid::Intersect;
            }
        }
        self.point_in_solid(b.center(), 1e-3 * b.diam())
    }

    fn point_in_solid(&self, p: &Point3, eps: f64) -> InSolid {
        if !self.poly_bbox.contains_eps(p, eps) {
            return InSolid::Outside;
        }
        let n = ray_dir();
        let mut cnt = 0;
        for face in &self.faces {
            let v0 = *p - self.points[face.pnums[0]];
            let lam3 = face.nn * v0;
            if lam3.abs() < eps {
                let lam1 = face.w1 * v0;
                let lam2 = face.w2 * v0;
                if lam1 >= -EPS_BASE1 && lam2 >= -EPS_BASE1 && lam1 + lam2 <= 1. + EPS_BASE1 {
                    return InSolid::Intersect;
                }
            } else {
                let lam3 = -(face.n * v0) / (face.n * n);
                if lam3 < 0.0 {
                    continue;
                }
                let rs = v0 + lam3 * n;
                let lam1 = face.w1 * rs;
                let lam2 = face.w2 * rs;
                if lam1 >= 0. && lam2 >= 0. && lam1 + lam2 <= 1. {
                    cnt += 1;
                }
            }
        }
        if cnt % 2 == 1 {
            InSolid::Inside
        } else {
            InSolid::Outside
        }
    }

    fn tangential_surface_indices(&self, p: &Point3, surfind: &mut Vec<i32>, eps: f64) {
        for (i, face) in self.faces.iter().enumerate() {
            let v0 = *p - self.points[face.pnums[0]];
            let lam3 = -(face.nn * v0);
            if lam3.abs() > eps {
                continue;
            }
            let lam1 = face.w1 * v0;
            let lam2 = face.w2 * v0;
            if lam1 >= -EPS_BASE1 && lam2 >= -EPS_BASE1 && lam1 + lam2 <= 1. + EPS_BASE1 {
                let id = self.pd.surfaceids[i];
                if !surfind.contains(&id) {
                    surfind.push(id);
                }
            }
        }
    }

    /// `VecInSolidNew`
    fn vec_in_solid(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        if !self.poly_bbox.contains_eps(p, eps) {
            return InSolid::Outside;
        }
        let n = ray_dir();
        let mut cnt = 0;
        for face in &self.faces {
            let v0 = *p - self.points[face.pnums[0]];
            let lamn = face.nn * v0;
            if lamn.abs() < eps {
                let lam1 = face.w1 * v0;
                let lam2 = face.w2 * v0;
                let lam3 = 1. - lam1 - lam2;
                if lam1 >= -EPS_BASE1 && lam2 >= -EPS_BASE1 && lam3 >= -EPS_BASE1 {
                    let dlamn = face.nn * *v;
                    if dlamn.abs() < 1e-8 {
                        let dlam1 = face.w1 * *v;
                        let dlam2 = face.w2 * *v;
                        let dlam3 = -dlam1 - dlam2;
                        let in1 = lam1 > EPS_BASE1 || dlam1 > -EPS_BASE1;
                        let in2 = lam2 > EPS_BASE1 || dlam2 > -EPS_BASE1;
                        let in3 = lam3 > EPS_BASE1 || dlam3 > -EPS_BASE1;
                        if in1 && in2 && in3 {
                            return InSolid::Intersect;
                        }
                    } else {
                        let dlamn = -(face.n * *v) / (face.n * n);
                        if dlamn < 0.0 {
                            continue;
                        }
                        let drs = *v + dlamn * n;
                        let dlam1 = face.w1 * drs;
                        let dlam2 = face.w2 * drs;
                        let dlam3 = -dlam1 - dlam2;
                        let in1 = lam1 > EPS_BASE1 || dlam1 > -EPS_BASE1;
                        let in2 = lam2 > EPS_BASE1 || dlam2 > -EPS_BASE1;
                        let in3 = lam3 > EPS_BASE1 || dlam3 > -EPS_BASE1;
                        if in1 && in2 && in3 {
                            cnt += 1;
                        }
                    }
                }
            } else {
                let lamn = -(face.n * v0) / (face.n * n);
                if lamn < 0.0 {
                    continue;
                }
                let rs = v0 + lamn * n;
                let lam1 = face.w1 * rs;
                let lam2 = face.w2 * rs;
                let lam3 = 1. - lam1 - lam2;
                if lam1 >= 0. && lam2 >= 0. && lam3 >= 0. {
                    cnt += 1;
                }
            }
        }
        if cnt % 2 == 1 {
            InSolid::Inside
        } else {
            InSolid::Outside
        }
    }

    fn vec_in_solid2(&self, p: &Point3, v: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        if !self.poly_bbox.contains_eps(p, eps) {
            return InSolid::Outside;
        }
        let n = ray_dir();
        let mut cnt = 0;
        for face in &self.faces {
            let v0 = *p - self.points[face.pnums[0]];
            let lamn = face.nn * v0;
            if lamn.abs() < eps {
                let lam1 = face.w1 * v0;
                let lam2 = face.w2 * v0;
                let lam3 = 1. - lam1 - lam2;
                if lam1 >= -EPS_BASE1 && lam2 >= -EPS_BASE1 && lam3 >= -EPS_BASE1 {
                    let dlamn = face.nn * *v;
                    if dlamn.abs() < 1e-8 {
                        let dlam1 = face.w1 * *v;
                        let dlam2 = face.w2 * *v;
                        let dlam3 = -dlam1 - dlam2;
                        let in1 = lam1 > EPS_BASE1 || dlam1 > -EPS_BASE1;
                        let in2 = lam2 > EPS_BASE1 || dlam2 > -EPS_BASE1;
                        let in3 = lam3 > EPS_BASE1 || dlam3 > -EPS_BASE1;
                        if in1 && in2 && in3 {
                            let ddlamn = face.nn * *v2;
                            if ddlamn.abs() < 1e-8 {
                                let ddlam1 = face.w1 * *v2;
                                let ddlam2 = face.w2 * *v2;
                                let ddlam3 = -ddlam1 - ddlam2;
                                let ddin1 = lam1 > EPS_BASE1 || dlam1 > EPS_BASE1 || ddlam1 > -EPS_BASE1;
                                let ddin2 = lam2 > EPS_BASE1 || dlam2 > EPS_BASE1 || ddlam2 > -EPS_BASE1;
                                let ddin3 = lam3 > EPS_BASE1 || dlam3 > EPS_BASE1 || ddlam3 > -EPS_BASE1;
                                if ddin1 && ddin2 && ddin3 {
                                    return InSolid::Intersect;
                                }
                            } else {
                                let ddlamn = -(face.n * *v2) / (face.n * n);
                                if ddlamn < 0.0 {
                                    continue;
                                }
                                let drs = *v;
                                let ddrs = *v2 + ddlamn * n;
                                let dlam1 = face.w1 * drs;
                                let dlam2 = face.w2 * drs;
                                let dlam3 = -dlam1 - dlam2;
                                let ddlam1 = face.w1 * ddrs;
                                let ddlam2 = face.w2 * ddrs;
                                let ddlam3 = -ddlam1 - ddlam2;
                                let ddin1 = lam1 > EPS_BASE1 || dlam1 > EPS_BASE1 || ddlam1 > -EPS_BASE1;
                                let ddin2 = lam2 > EPS_BASE1 || dlam2 > EPS_BASE1 || ddlam2 > -EPS_BASE1;
                                let ddin3 = lam3 > EPS_BASE1 || dlam3 > EPS_BASE1 || ddlam3 > -EPS_BASE1;
                                if ddin1 && ddin2 && ddin3 {
                                    cnt += 1;
                                }
                            }
                        }
                    } else {
                        let dlamn = -(face.n * *v) / (face.n * n);
                        if dlamn < 0.0 {
                            continue;
                        }
                        let drs = *v + dlamn * n;
                        let dlam1 = face.w1 * drs;
                        let dlam2 = face.w2 * drs;
                        let dlam3 = -dlam1 - dlam2;
                        let in1 = lam1 > EPS_BASE1 || dlam1 > -EPS_BASE1;
                        let in2 = lam2 > EPS_BASE1 || dlam2 > -EPS_BASE1;
                        let in3 = lam3 > EPS_BASE1 || dlam3 > -EPS_BASE1;
                        if in1 && in2 && in3 {
                            cnt += 1;
                        }
                    }
                }
            } else {
                let lamn = -(face.n * v0) / (face.n * n);
                if lamn < 0.0 {
                    continue;
                }
                let rs = v0 + lamn * n;
                let lam1 = face.w1 * rs;
                let lam2 = face.w2 * rs;
                let lam3 = 1. - lam1 - lam2;
                if lam1 >= 0. && lam2 >= 0. && lam3 >= 0. {
                    cnt += 1;
                }
            }
        }
        if cnt % 2 == 1 {
            InSolid::Inside
        } else {
            InSolid::Outside
        }
    }

    fn vec_in_solid3(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        self.vec_in_solid2(p, v1, v2, eps)
    }

    fn vec_in_solid4(&self, p: &Point3, v: &Vec3, v2: &Vec3, m: &Vec3, eps: f64) -> InSolid {
        let res = self.vec_in_solid2(p, v, v2, eps);
        if res == InSolid::Intersect {
            return self.vec_in_solid2(p, v, m, eps);
        }
        res
    }

    fn tangential_vec_surface_indices2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, surfind: &mut Vec<i32>, eps: f64) {
        let mut v1n = *v1;
        v1n.normalize();
        let mut v2n = *v2;
        v2n.normalize();
        for face in &self.faces {
            let v0 = *p - self.points[face.pnums[0]];
            if (v0 * face.nn).abs() > eps || (v1n * face.nn).abs() > EPS_BASE1 || (v2n * face.nn).abs() > EPS_BASE1 {
                continue;
            }
            let lam01 = face.w1 * v0;
            let lam02 = face.w2 * v0;
            let lam03 = 1. - lam01 - lam02;
            let lam11 = face.w1 * *v1;
            let lam12 = face.w2 * *v1;
            let lam13 = -lam11 - lam12;
            let lam21 = face.w1 * *v2;
            let lam22 = face.w2 * *v2;
            let lam23 = -lam21 - lam22;
            let ok = |l0: f64, l1: f64, l2: f64| {
                l0 > EPS_BASE1
                    || (l0 > -EPS_BASE1 && l1 > EPS_BASE1)
                    || (l0 > -EPS_BASE1 && l1 > -EPS_BASE1 && l2 > EPS_BASE1)
            };
            if ok(lam01, lam11, lam21) && ok(lam02, lam12, lam22) && ok(lam03, lam13, lam23) {
                let id = self.pd.surfaceids[face.planenr];
                if !surfind.contains(&id) {
                    surfind.push(id);
                }
            }
        }
    }

    fn calc_special_points(&self, pts: &mut Vec<Point3>) {
        pts.extend_from_slice(&self.points);
    }

    fn special_point_tangential_vector(&self, p: &Point3, s1: i32, s2: i32) -> Vec3 {
        self.tangential_vector(p, s1, s2)
    }

    fn n_surfaces(&self) -> usize {
        self.planes.len()
    }
    fn surface(&self, i: usize) -> &dyn Surface {
        &self.planes[i]
    }
    fn surface_mut(&mut self, i: usize) -> &mut dyn Surface {
        &mut self.planes[i]
    }

    fn reduce_prim(&mut self, b: &BoxSphere<3>) {
        self.pd.surfaceactive.fill(0);
        for i in 0..self.faces.len() {
            if self.face_box_intersection(i, b) {
                let pn = self.faces[i].planenr;
                self.pd.surfaceactive[pn] = 1;
            }
        }
    }
    fn unreduce_prim(&mut self) {
        self.pd.surfaceactive.fill(1);
    }
}
