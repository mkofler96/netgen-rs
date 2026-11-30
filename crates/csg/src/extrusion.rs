//! Extrusions (`extrusion.hpp` / `extrusion.cpp`): a closed 2D profile
//! swept along a 3D spline path; each profile segment becomes a face.
//!
//! The faces cache the latest projection and the local frames of the path
//! segments, like upstream's `mutable` members, so results depend on the
//! order of queries exactly as there.

use std::any::Any;
use std::cell::{Cell, RefCell};
use std::rc::Rc;

use netgen_gprim::geomtest3d::{min_dist_lp2, min_dist_tp2};
use netgen_gprim::spline::SplineSeg;
use netgen_gprim::spline3d::SplineSeg3dEnum;
use netgen_gprim::{dist, dist2, BoxSphere, Mat, Point2, Point3, Vec2, Vec3};

use crate::surface::{InSolid, Primitive, PrimitiveData, Surface, SurfaceData, TangentPlane};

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

fn orthogonalize(v1: &Vec3, v2: &mut Vec3) {
    *v2 -= (*v1 * *v2) * *v1;
    v2.normalize();
}

#[derive(Clone, Debug)]
struct Frames {
    x_dir: Vec<Vec3>,
    y_dir: Vec<Vec3>,
    loc_z_dir: Vec<Vec3>,
    p0: Vec<Point3>,
}

/// A face of an extrusion (`ExtrusionFace`).
#[derive(Clone, Debug)]
pub struct ExtrusionFace {
    sd: SurfaceData,
    profile: SplineSeg,
    path: Rc<Vec<SplineSeg3dEnum>>,
    glob_z_direction: Vec3,
    angles: Vec<f64>,
    tangential_plane_seg: Cell<usize>,
    z_dir: Vec<Vec3>,
    fr: RefCell<Frames>,
    profile_tangent: Cell<Vec3>,
    profile_par: Cell<f64>,
    profile_spline_coeff: [f64; 6],
    latest_seg: Cell<usize>,
    latest_t: Cell<f64>,
    latest_point2d: Cell<Point2>,
    latest_point3d: Cell<Point3>,
}

impl ExtrusionFace {
    /// `ExtrusionFace (profile, path, z_direction)`
    pub fn new(profile: SplineSeg, path: Rc<Vec<SplineSeg3dEnum>>, glob_z_direction: Vec3) -> Self {
        let n = path.len();
        let mut fr = Frames {
            x_dir: vec![Vec3::default(); n],
            y_dir: vec![Vec3::default(); n],
            loc_z_dir: vec![Vec3::default(); n],
            p0: vec![Point3::default(); n],
        };
        let mut z_dir = vec![Vec3::default(); n];
        for (i, seg) in path.iter().enumerate() {
            if let SplineSeg3dEnum::Line { p1, p2 } = seg {
                fr.y_dir[i] = *p2 - *p1;
                fr.y_dir[i].normalize();
                z_dir[i] = glob_z_direction;
                orthogonalize(&fr.y_dir[i], &mut z_dir[i]);
                fr.x_dir[i] = fr.y_dir[i].cross(&z_dir[i]);
                fr.loc_z_dir[i] = z_dir[i];
            } else {
                z_dir[i] = glob_z_direction;
                fr.loc_z_dir[i] = glob_z_direction;
            }
        }
        let mut angles = Vec::new();
        let mut cum_angle = 0.;
        for sp in path.iter() {
            let mut t1 = sp.tangent(0.);
            t1.normalize();
            let mut t2 = sp.tangent(1.);
            t2.normalize();
            cum_angle += netgen_gprim::math::acos(t1 * t2);
            angles.push(cum_angle);
        }
        let profile_spline_coeff = profile.coeff();
        // SplineSeg's default maximal mesh size and boundary condition name
        let sd = SurfaceData { maxh: 1e99, bcname: "default".into(), ..SurfaceData::default() };
        Self {
            sd,
            profile,
            path,
            glob_z_direction,
            angles,
            tangential_plane_seg: Cell::new(0),
            z_dir,
            fr: RefCell::new(fr),
            profile_tangent: Cell::new(Vec3::default()),
            profile_par: Cell::new(0.0),
            profile_spline_coeff,
            latest_seg: Cell::new(0),
            latest_t: Cell::new(0.0),
            latest_point2d: Cell::new(Point2::default()),
            latest_point3d: Cell::new(Point3::new(-1.111e30, -1.111e30, -1.111e30)),
        }
    }

    /// The profile parameter of the latest projection (`GetProfilePar`).
    pub fn profile_par(&self) -> f64 {
        self.profile_par.get()
    }

    /// The path tangent at the latest projection (`GetYDir`).
    pub fn y_dir(&self) -> Vec3 {
        self.fr.borrow().y_dir[self.latest_seg.get()]
    }

    /// `CalcProj (point3d, point2d, seg)`: projection onto the plane of
    /// path segment `seg`, returning the path parameter.
    fn calc_proj_seg(&self, point3d: &Point3, seg: usize) -> (Point2, f64) {
        let mut fr = self.fr.borrow_mut();
        match &self.path[seg] {
            SplineSeg3dEnum::Line { p1, p2 } => {
                let d = *point3d - *p1;
                let p2d = Point2::new(d * fr.x_dir[seg], d * self.z_dir[seg]);
                let l = dist(p1, p2);
                let mut t = min2(max2(d * fr.y_dir[seg], 0.), l);
                fr.p0[seg] = *p1 + t * fr.y_dir[seg];
                t *= 1. / l;
                (p2d, t)
            }
            SplineSeg3dEnum::Spline3(s) => {
                let (poc, t) = s.project(*point3d);
                fr.p0[seg] = poc;
                fr.y_dir[seg] = s.tangent(t);
                fr.y_dir[seg].normalize();
                fr.loc_z_dir[seg] = self.z_dir[seg];
                let y = fr.y_dir[seg];
                orthogonalize(&y, &mut fr.loc_z_dir[seg]);
                fr.x_dir[seg] = fr.y_dir[seg].cross(&fr.loc_z_dir[seg]);
                let dir = *point3d - fr.p0[seg];
                (Point2::new(fr.x_dir[seg] * dir, fr.loc_z_dir[seg] * dir), t)
            }
        }
    }

    /// `CalcProj (point3d, point2d, seg, t)`: projection onto the closest
    /// path segment.
    pub fn calc_proj(&self, point3d: &Point3) -> (Point2, usize, f64) {
        let eps = 1e-25 * dist2(&self.path[0].start_pi(), &self.path[0].end_pi());
        if dist2(point3d, &self.latest_point3d.get()) < eps {
            return (self.latest_point2d.get(), self.latest_seg.get(), self.latest_t.get());
        }
        let n = self.path.len();
        let mut cutdist = -1.0;
        let mut mindist = vec![0.0; n];
        for (i, seg) in self.path.iter().enumerate() {
            let (auxmin, auxcut) = match seg {
                SplineSeg3dEnum::Spline3(s) => {
                    let (startp, endp, tanp) = (s.p1, s.p3, s.p2);
                    (
                        min_dist_tp2(&startp, &endp, &tanp, point3d).sqrt(),
                        dist(&startp, point3d).min(dist(&endp, point3d)),
                    )
                }
                SplineSeg3dEnum::Line { p1, p2 } => {
                    let d = min_dist_lp2(p1, p2, point3d).sqrt();
                    (d, d)
                }
            };
            mindist[i] = auxmin;
            if i == 0 || auxcut < cutdist {
                cutdist = auxcut;
            }
        }
        let mut point2d = Point2::default();
        let mut t = 0.0;
        let mut seg = 0;
        let mut minproj = -1.0;
        let mut minproj_set = false;
        for (i, &md) in mindist.iter().enumerate() {
            if md > cutdist * (1. + 1e-10) {
                continue;
            }
            let (tp2d, thist) = self.calc_proj_seg(point3d, i);
            let fr = self.fr.borrow();
            let tp3d = fr.p0[i] + tp2d[0] * fr.x_dir[i] + tp2d[1] * fr.loc_z_dir[i];
            let d = dist2(point3d, &tp3d);
            if !minproj_set || d < minproj {
                minproj_set = true;
                minproj = d;
                point2d = tp2d;
                t = thist;
                seg = i;
            }
        }
        self.latest_seg.set(seg);
        self.latest_t.set(t);
        self.latest_point2d.set(point2d);
        self.latest_point3d.set(*point3d);
        (point2d, seg, t)
    }

    /// `CalcLocalCoordinatesDeriv`
    fn calc_local_coordinates_deriv(&self, seg: usize, t: f64) -> [Vec3; 6] {
        let (_, first, second) = self.path[seg].derivatives(t);
        let mut ey = first;
        let mut ex = ey.cross(&self.glob_z_direction);
        let mut ez = ex.cross(&ey);
        let mut dey = second;
        let mut dex = dey.cross(&self.glob_z_direction);
        let mut dez = dex.cross(&ey) + ex.cross(&dey);
        let lenx = ex.length();
        let leny = ey.length();
        let lenz = ez.length();
        ex /= lenx;
        ey /= leny;
        ez /= lenz;
        dex /= lenx;
        dex -= (dex * ex) * ex;
        dey /= leny;
        dey -= (dey * ey) * ey;
        dez /= lenz;
        dez -= (dez * ez) * ez;
        [ex, ey, ez, dex, dey, dez]
    }

    /// Does the box (as a plain box) meet the face? (`BoxIntersectsFace`)
    pub fn box_intersects_face(&self, b: &BoxSphere<3>) -> bool {
        let c0 = b.bbox().center();
        let mut center = c0;
        self.project(&mut center);
        dist(&c0, &center) < 0.5 * b.bbox().diam()
    }

    /// Is `p` on the face, within `eps`? (`PointInFace`)
    pub fn point_in_face(&self, p: &Point3, eps: f64) -> bool {
        let mut hp = *p;
        self.project(&mut hp);
        dist2(p, &hp) < eps * eps
    }

    /// Counts the intersections of the ray `p + t v` with the face before
    /// and after `p` (`LineIntersections`); `true` if `p` is on it.
    pub fn line_intersections(&self, p: &Point3, v: &Vec3, eps: f64, before: &mut i32, after: &mut i32) -> bool {
        let mut intersecting = false;
        let (p2d, seg, segt) = self.calc_proj(p);
        let n = self.path.len();
        let fr = self.fr.borrow().clone();
        if seg == 0 && segt < 1e-20 {
            let v1 = self.path[0].tangent(0.);
            let v2 = *p - fr.p0[seg];
            if v1 * v2 < -eps {
                return intersecting;
            }
        }
        if seg == n - 1 && 1. - segt < 1e-20 {
            let v1 = self.path[seg].tangent(1.);
            let v2 = *p - fr.p0[seg];
            if v1 * v2 > eps {
                return intersecting;
            }
        }
        let v2d = Vec2::new(*v * fr.x_dir[seg], *v * fr.loc_z_dir[seg]);
        let ips = self.profile.line_intersections(v2d[1], -v2d[0], -v2d[1] * p2d[0] + v2d[0] * p2d[1], eps);
        let comp = if v2d[0].abs() >= v2d[1].abs() { 0 } else { 1 };
        for ip in ips {
            let t = (ip[comp] - p2d[comp]) / v2d[comp];
            if t < -eps {
                *before += 1;
            } else if t > eps {
                *after += 1;
            } else {
                intersecting = true;
            }
        }
        intersecting
    }

    /// `VecInFace`
    pub fn vec_in_face(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        let mut normal1 = self.calc_gradient(p);
        normal1.normalize();
        let d1 = normal1 * *v;
        if d1 > eps {
            InSolid::Outside
        } else if d1 < -eps {
            InSolid::Inside
        } else {
            InSolid::Intersect
        }
    }
}

impl Surface for ExtrusionFace {
    /// Updates the frames of curved path segments as it goes, like
    /// upstream.
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        let nf = f64::from(n);
        for k in 0..self.path.len() {
            let line = matches!(self.path[k], SplineSeg3dEnum::Line { .. });
            for i in 0..=n {
                let t = f64::from(i) / nf;
                let origin = self.path[k].point(t);
                let mut fr = self.fr.borrow_mut();
                if !line {
                    fr.y_dir[k] = self.path[k].tangent(t);
                    fr.y_dir[k].normalize();
                }
                fr.loc_z_dir[k] = self.z_dir[k];
                let y = fr.y_dir[k];
                orthogonalize(&y, &mut fr.loc_z_dir[k]);
                if !line {
                    fr.x_dir[k] = fr.y_dir[k].cross(&fr.loc_z_dir[k]);
                }
                for j in 0..=n {
                    let locp = self.profile.point(f64::from(j) / nf);
                    tas.add_point(origin + locp[0] * fr.x_dir[k] + locp[1] * fr.loc_z_dir[k]);
                }
            }
        }
        for k in 0..self.path.len() as i32 {
            for i in 0..n {
                for j in 0..n {
                    let pi = k * (n + 1) * (n + 1) + (n + 1) * i + j;
                    tas.add_triangle(crate::triapprox::TaTriangle::new(0, pi, pi + 1, pi + n + 1), false);
                    tas.add_triangle(crate::triapprox::TaTriangle::new(0, pi + 1, pi + n + 1, pi + n + 2), false);
                }
            }
        }
    }
    fn data(&self) -> &SurfaceData {
        &self.sd
    }
    fn data_mut(&mut self) -> &mut SurfaceData {
        &mut self.sd
    }
    fn as_any(&self) -> &dyn Any {
        self
    }

    /// `extrusionface` with `GetRawData`, for `SaveSurfaces`.
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        let mut data = Vec::new();
        match &self.profile {
            SplineSeg::Line { p1, p2 } => data.extend([2.0, p1.p[0], p1.p[1], p2.p[0], p2.p[1]]),
            SplineSeg::Spline3(s) => {
                data.extend([3.0, s.p1.p[0], s.p1.p[1], s.p2.p[0], s.p2.p[1], s.p3.p[0], s.p3.p[1]])
            }
            _ => {}
        }
        data.push(3.0);
        data.push(self.path.len() as f64);
        for s in self.path.iter() {
            s.raw_data(&mut data);
        }
        data.extend([self.glob_z_direction[0], self.glob_z_direction[1], self.glob_z_direction[2]]);
        Some(("extrusionface", data))
    }

    fn is_identic(&self, s2: &dyn Surface, _inv: &mut bool, _eps: f64) -> bool {
        std::ptr::eq(self as *const Self as *const u8, s2 as *const dyn Surface as *const u8)
    }

    fn calc_function_value(&self, point: &Point3) -> f64 {
        let (p, _, _) = self.calc_proj(point);
        let c = &self.profile_spline_coeff;
        c[0] * p[0] * p[0] + c[1] * p[1] * p[1] + c[2] * p[0] * p[1] + c[3] * p[0] + c[4] * p[1] + c[5]
    }

    fn calc_gradient(&self, point: &Point3) -> Vec3 {
        let (p2d, seg, t_path) = self.calc_proj(point);
        let (phi, phip, phipp) = self.path[seg].derivatives(t_path);
        let phi_minus_point = phi - *point;
        let grad_t = (1.0 / (phipp * phi_minus_point + phip * phip)) * phip;
        let [hex, _hey, hez, dex, _dey, dez] = self.calc_local_coordinates_deriv(seg, t_path);
        let grad_xbar = hex - (phi_minus_point * dex + hex * phip) * grad_t;
        let grad_ybar = hez - (phi_minus_point * dez + hez * phip) * grad_t;
        let c = &self.profile_spline_coeff;
        let dfdxbar = 2. * c[0] * p2d[0] + c[2] * p2d[1] + c[3];
        let dfdybar = 2. * c[1] * p2d[1] + c[2] * p2d[0] + c[4];
        dfdxbar * grad_xbar + dfdybar * grad_ybar
    }

    fn calc_hesse(&self, point: &Point3) -> Mat<3, 3> {
        let eps = 1e-7 * dist(&self.path[0].start_pi(), &self.path[0].end_pi());
        let mut hesse: Mat<3, 3> = Mat::splat(0.0);
        let mut auxpoint1 = *point;
        let mut auxpoint2 = *point;
        for i in 0..3 {
            auxpoint1[i] -= eps;
            auxpoint2[i] += eps;
            let auxgrad1 = self.calc_gradient(&auxpoint1);
            let auxgrad2 = self.calc_gradient(&auxpoint2);
            let auxvec = (1. / (2. * eps)) * (auxgrad2 - auxgrad1);
            for j in 0..3 {
                hesse[(i, j)] = auxvec[j];
            }
            auxpoint1[i] = point[i];
            auxpoint2[i] = point[i];
        }
        for i in 0..3 {
            for j in i + 1..3 {
                let v = 0.5 * (hesse[(i, j)] + hesse[(j, i)]);
                hesse[(i, j)] = v;
                hesse[(j, i)] = v;
            }
        }
        hesse
    }

    fn hesse_norm(&self) -> f64 {
        let c = &self.profile_spline_coeff;
        (c[0] + c[1]).abs() + ((c[0] + c[1]) * (c[0] + c[1]) + 4. * c[2] * c[2]).sqrt()
    }

    fn max_curvature(&self) -> f64 {
        let mut retval = self.profile.max_curvature();
        for s in self.path.iter() {
            let actmax = s.max_curvature();
            if actmax > retval {
                retval = actmax;
            }
        }
        2. * retval
    }

    fn project(&self, p: &mut Point3) {
        let (p2d, seg, _) = self.calc_proj(p);
        let (p2d, par) = self.profile.project(p2d).expect("projection onto line or spline");
        self.profile_par.set(par);
        let fr = self.fr.borrow();
        *p = fr.p0[seg] + p2d[0] * fr.x_dir[seg] + p2d[1] * fr.loc_z_dir[seg];
        let tangent2d = self.profile.tangent(par);
        self.profile_tangent.set(tangent2d[0] * fr.x_dir[seg] + tangent2d[1] * fr.y_dir[seg]);
    }

    fn surface_point(&self) -> Point3 {
        let mut fr = self.fr.borrow_mut();
        fr.p0[0] = self.path[0].point(0.5);
        if !matches!(self.path[0], SplineSeg3dEnum::Line { .. }) {
            fr.y_dir[0] = self.path[0].tangent(0.5);
            fr.y_dir[0].normalize();
            fr.loc_z_dir[0] = self.z_dir[0];
            let y = fr.y_dir[0];
            orthogonalize(&y, &mut fr.loc_z_dir[0]);
            fr.x_dir[0] = fr.y_dir[0].cross(&fr.loc_z_dir[0]);
        }
        let locpoint = self.profile.point(0.5);
        fr.p0[0] + locpoint[0] * fr.x_dir[0] + locpoint[1] * fr.loc_z_dir[0]
    }

    fn define_tangential_plane(&self, tp: &mut TangentPlane, ap1: &Point3, ap2: &Point3) {
        tp.p1 = *ap1;
        tp.p2 = *ap2;
        tp.ez = self.normal_vector(&tp.p1);
        tp.ex = tp.p2 - tp.p1;
        tp.ex -= (tp.ex * tp.ez) * tp.ez;
        tp.ex.normalize();
        tp.ey = tp.ez.cross(&tp.ex);
        self.tangential_plane_seg.set(self.latest_seg.get());
    }

    #[allow(clippy::approx_constant)] // upstream compares with 3.14/2
    fn to_plane(&self, tp: &TangentPlane, p3d: &Point3, h: f64) -> (Point2, i32) {
        let n = self.normal_vector(p3d);
        let (p2d, mut zone) = if n * tp.ez < 0.0 {
            (Point2::new(1e8, 1e9), -1)
        } else {
            let p1p = *p3d - tp.p1;
            (Point2::new((p1p * tp.ex) / h, (p1p * tp.ey) / h), 0)
        };
        let angle = self.angles[self.tangential_plane_seg.get()] - self.angles[self.latest_seg.get()];
        if angle.abs() > 3.14 / 2. {
            zone = -1;
        }
        (p2d, zone)
    }
}

/// An extrusion (`Extrusion`).
#[derive(Clone, Debug)]
pub struct Extrusion {
    pd: PrimitiveData,
    faces: Vec<ExtrusionFace>,
    latestfacenum: Cell<i32>,
}

impl Extrusion {
    /// `Extrusion (path, profile, z_dir)`
    pub fn new(path: Rc<Vec<SplineSeg3dEnum>>, profile: &[SplineSeg], z_direction: Vec3) -> Self {
        let faces: Vec<ExtrusionFace> =
            profile.iter().map(|s| ExtrusionFace::new(s.clone(), path.clone(), z_direction)).collect();
        let n = faces.len();
        Self {
            pd: PrimitiveData { surfaceids: vec![0; n], surfaceactive: vec![1; n] },
            faces,
            latestfacenum: Cell::new(0),
        }
    }

    fn point_in_solid_faces(&self, p: &Point3, eps: f64, mut facenums: Option<&mut Vec<usize>>) -> InSolid {
        let random_vec = Vec3::new(-0.4561, 0.7382, 0.4970247);
        let mut before = 0;
        let mut after = 0;
        let mut does_intersect = false;
        for (i, f) in self.faces.iter().enumerate() {
            let intersects = f.line_intersections(p, &random_vec, eps, &mut before, &mut after);
            if intersects {
                match facenums.as_deref_mut() {
                    Some(fns) => {
                        fns.push(i);
                        does_intersect = true;
                    }
                    None => return InSolid::Intersect,
                }
            }
        }
        if does_intersect {
            return InSolid::Intersect;
        }
        if before % 2 == 0 {
            InSolid::Outside
        } else {
            InSolid::Inside
        }
    }
}

impl Primitive for Extrusion {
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
        if self.faces.iter().any(|f| f.box_intersects_face(b)) {
            return InSolid::Intersect;
        }
        self.point_in_solid(b.center(), 0.0)
    }

    fn point_in_solid(&self, p: &Point3, eps: f64) -> InSolid {
        self.point_in_solid_faces(p, eps, None)
    }

    fn tangential_surface_indices(&self, p: &Point3, surfind: &mut Vec<i32>, eps: f64) {
        for (j, f) in self.faces.iter().enumerate() {
            if f.point_in_face(p, eps) {
                let id = self.pd.surfaceids[j];
                if !surfind.contains(&id) {
                    surfind.push(id);
                }
            }
        }
    }

    fn vec_in_solid(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        let mut facenums = Vec::new();
        let p_in_solid = self.point_in_solid_faces(p, eps, Some(&mut facenums));
        if p_in_solid != InSolid::Intersect {
            return p_in_solid;
        }
        let mut d = 0.0;
        if facenums.len() == 1 {
            let mut normal = self.faces[facenums[0]].calc_gradient(p);
            normal.normalize();
            d = normal * *v;
            self.latestfacenum.set(facenums[0] as i32);
        } else if facenums.len() == 2 {
            let mut dummy = *p;
            self.faces[facenums[0]].project(&mut dummy);
            if self.faces[facenums[0]].profile_par().abs() < 0.1 {
                facenums.swap(0, 1);
            }
            let checkvec = self.faces[facenums[0]].y_dir();
            let mut n0 = self.faces[facenums[0]].calc_gradient(p);
            let mut n1 = self.faces[facenums[1]].calc_gradient(p);
            n0.normalize();
            n1.normalize();
            let mut t = n0.cross(&n1);
            if checkvec * t < 0.0 {
                t *= -1.;
            }
            let mut t0 = n0.cross(&t);
            let mut t1 = t.cross(&n1);
            t0.normalize();
            t1.normalize();
            let t0v = t0 * *v;
            let t1v = t1 * *v;
            if t0v > t1v {
                self.latestfacenum.set(facenums[0] as i32);
                d = n0 * *v;
            } else {
                self.latestfacenum.set(facenums[1] as i32);
                d = n1 * *v;
            }
            if t0v.abs() < eps && t1v.abs() < eps {
                self.latestfacenum.set(-1);
            }
        } else {
            eprintln!("WHY ARE THERE {} FACES?", facenums.len());
        }
        if d > eps {
            InSolid::Outside
        } else if d < -eps {
            InSolid::Inside
        } else {
            InSolid::Intersect
        }
    }

    fn vec_in_solid2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        let retval = self.vec_in_solid(p, v1, eps);
        if retval != InSolid::Intersect {
            return retval;
        }
        let lf = self.latestfacenum.get();
        if lf >= 0 {
            self.faces[lf as usize].vec_in_face(p, v2, eps)
        } else {
            self.vec_in_solid(p, v2, eps)
        }
    }

    fn n_surfaces(&self) -> usize {
        self.faces.len()
    }
    fn surface(&self, i: usize) -> &dyn Surface {
        &self.faces[i]
    }
    fn surface_mut(&mut self, i: usize) -> &mut dyn Surface {
        &mut self.faces[i]
    }

    fn reduce_prim(&mut self, b: &BoxSphere<3>) {
        for i in 0..self.faces.len() {
            self.pd.surfaceactive[i] = i32::from(self.faces[i].box_intersects_face(b));
        }
    }
    fn unreduce_prim(&mut self) {
        self.pd.surfaceactive.fill(1);
    }
}
