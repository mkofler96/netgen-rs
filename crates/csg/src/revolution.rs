//! Solids of revolution (`revolution.hpp` / `revolution.cpp`): a closed or
//! axis-ending 2D spline curve rotated about an axis; each spline segment
//! becomes a face.

use std::any::Any;

use netgen_gprim::spline::SplineSeg;
use netgen_gprim::{dist, dist2, BoxSphere, Mat, Point2, Point3, Vec2, Vec3};

use crate::surface::{InSolid, Primitive, PrimitiveData, Surface, SurfaceData};

/// A face of a solid of revolution (`RevolutionFace`).
#[derive(Clone, Debug)]
pub struct RevolutionFace {
    sd: SurfaceData,
    isfirst: bool,
    islast: bool,
    spline: SplineSeg,
    p0: Point3,
    v_axis: Vec3,
    spline_coefficient: [f64; 6],
    spline_coefficient_shifted: [f64; 6],
}

fn sqr(x: f64) -> f64 {
    x * x
}

impl RevolutionFace {
    /// `RevolutionFace (spline, p, vec, first, last)`
    pub fn new(spline: SplineSeg, p0: Point3, v_axis: Vec3, isfirst: bool, islast: bool) -> Self {
        let spline_coefficient = spline.coeff();
        let spline_coefficient_shifted = spline.coeff_shifted(spline.start_pi().p);
        // SplineSeg's default maximal mesh size and boundary condition name
        let sd = SurfaceData { maxh: 1e99, bcname: "default".into(), ..SurfaceData::default() };
        Self { sd, isfirst, islast, spline, p0, v_axis, spline_coefficient, spline_coefficient_shifted }
    }

    /// The axis point (`P0`).
    pub fn p0(&self) -> Point3 {
        self.p0
    }

    /// The axis direction (`Axis`).
    pub fn axis(&self) -> Vec3 {
        self.v_axis
    }

    /// The generating curve (`GetSpline`).
    pub fn spline(&self) -> &SplineSeg {
        &self.spline
    }

    /// Is this the first face of an axis-ending curve?
    pub fn is_first(&self) -> bool {
        self.isfirst
    }

    /// Is this the last face of an axis-ending curve?
    pub fn is_last(&self) -> bool {
        self.islast
    }

    /// `CalcProj0`: axial and radial coordinates of `point - p0`.
    fn calc_proj0(&self, pmp0: &Vec3) -> Point2 {
        let x = *pmp0 * self.v_axis;
        Point2::new(x, (*pmp0 * *pmp0 - x * x).sqrt())
    }

    /// `CalcProj (point3d, point2d)`
    pub fn calc_proj(&self, p: &Point3) -> Point2 {
        self.calc_proj0(&(*p - self.p0))
    }

    /// `CalcProj (point3d, point2d, vector3d, vector2d)`
    pub fn calc_proj_vec(&self, p: &Point3, v: &Vec3) -> (Point2, Vec2) {
        let pmp0 = *p - self.p0;
        let p2d = self.calc_proj0(&pmp0);
        let mut y = pmp0 - p2d[0] * self.v_axis;
        y.normalize();
        (p2d, Vec2::new(*v * self.v_axis, *v * y))
    }

    fn shifted_value(&self, p2d: &Point2) -> f64 {
        let c = &self.spline_coefficient_shifted;
        let pr = *p2d - self.spline.start_pi().p;
        c[0] * pr[0] * pr[0] + c[1] * pr[1] * pr[1] + c[2] * pr[0] * pr[1] + c[3] * pr[0] + c[4] * pr[1] + c[5]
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
        let p2d = self.calc_proj(p);
        if !self.spline.in_convex_hull(&p2d, eps) {
            return false;
        }
        self.shifted_value(&p2d).abs() < eps
    }
}

impl Surface for RevolutionFace {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let random_vec = Vec3::new(0.760320, -0.241175, 0.60311534);
        let mut v1 = self.v_axis.cross(&random_vec);
        v1.normalize();
        let mut v2 = v1.cross(&self.v_axis);
        v2.normalize();
        let n = (2. * facets) as i32 + 1;
        let nf = f64::from(n);
        for i in 0..=n {
            let sp = self.spline.point(f64::from(i) / nf);
            for j in 0..=n {
                let phi = 2. * std::f64::consts::PI * f64::from(j) / nf;
                tas.add_point(
                    self.p0
                        + sp[0] * self.v_axis
                        + (sp[1] * netgen_gprim::math::cos(phi)) * v1
                        + (sp[1] * netgen_gprim::math::sin(phi)) * v2,
                );
            }
        }
        for i in 0..n {
            for j in 0..n {
                let pi = (n + 1) * i + j;
                tas.add_triangle(crate::triapprox::TaTriangle::new(0, pi, pi + 1, pi + n + 1), false);
                tas.add_triangle(crate::triapprox::TaTriangle::new(0, pi + 1, pi + n + 1, pi + n + 2), false);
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

    /// `revolutionface` with `GetRawData`, for `SaveSurfaces`.
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        let mut data = Vec::new();
        match &self.spline {
            SplineSeg::Line { p1, p2 } => data.extend([2.0, p1.p[0], p1.p[1], p2.p[0], p2.p[1]]),
            SplineSeg::Spline3(s) => {
                data.extend([3.0, s.p1.p[0], s.p1.p[1], s.p2.p[0], s.p2.p[1], s.p3.p[0], s.p3.p[1]])
            }
            _ => {}
        }
        data.extend([self.p0[0], self.p0[1], self.p0[2], self.v_axis[0], self.v_axis[1], self.v_axis[2]]);
        data.push(if self.isfirst { 1. } else { 0. });
        data.push(if self.islast { 1. } else { 0. });
        Some(("revolutionface", data))
    }

    fn is_identic(&self, s2: &dyn Surface, _inv: &mut bool, _eps: f64) -> bool {
        std::ptr::eq(self as *const Self as *const u8, s2 as *const dyn Surface as *const u8)
    }

    fn calc_function_value(&self, point: &Point3) -> f64 {
        let p = self.calc_proj(point);
        self.shifted_value(&p)
    }

    fn calc_gradient(&self, point: &Point3) -> Vec3 {
        let c = &self.spline_coefficient_shifted;
        let pmp0 = *point - self.p0;
        let p = self.calc_proj0(&pmp0);
        let pr = p - self.spline.start_pi().p;
        let dfdxbar = 2. * c[0] * pr[0] + c[2] * pr[1] + c[3];
        let a = self.v_axis;
        if p[1].abs() > 1e-10 {
            let dfdybar = 2. * c[1] * pr[1] + c[2] * pr[0] + c[4];
            Vec3::new(
                dfdxbar * a[0] + dfdybar * (pmp0[0] - a[0] * p[0]) / p[1],
                dfdxbar * a[1] + dfdybar * (pmp0[1] - a[1] * p[0]) / p[1],
                dfdxbar * a[2] + dfdybar * (pmp0[2] - a[2] * p[0]) / p[1],
            )
        } else {
            Vec3::new(dfdxbar * a[0], dfdxbar * a[1], dfdxbar * a[2])
        }
    }

    fn calc_hesse(&self, point: &Point3) -> Mat<3, 3> {
        let c = &self.spline_coefficient;
        let a = self.v_axis;
        let pmp0 = *point - self.p0;
        let p = self.calc_proj0(&pmp0);
        let mut h: Mat<3, 3> = Mat::splat(0.0);
        if p[1].abs() > 1e-10 {
            let dfdybar = 2. * c[1] * p[1] + c[2] * p[0] + c[4];
            let aux = -(1.0 / (p[1] * p[1] * p[1]));
            let aux0 = pmp0[0] - a[0] * p[0];
            let aux1 = pmp0[1] - a[1] * p[0];
            let aux2 = pmp0[2] - a[2] * p[0];
            let dybardx = aux0 / p[1];
            let dybardy = aux1 / p[1];
            let dybardz = aux2 / p[1];
            let dybardxx = aux * aux0 * aux0 + (1. - a[0] * a[0]) / p[1];
            let dybardyy = aux * aux1 * aux1 + (1. - a[1] * a[1]) / p[1];
            let dybardzz = aux * aux2 * aux2 + (1. - a[2] * a[2]) / p[1];
            let dybardxy = aux * aux0 * aux1 - a[0] * a[1] / p[1];
            let dybardxz = aux * aux0 * aux2 - a[0] * a[2] / p[1];
            let dybardyz = aux * aux1 * aux2 - a[1] * a[2] / p[1];
            h[(0, 0)] = 2. * c[0] * a[0] * a[0]
                + 2. * c[2] * a[0] * dybardx
                + 2. * c[1] * dybardx * dybardx
                + dfdybar * dybardxx;
            h[(1, 1)] = 2. * c[0] * a[1] * a[1]
                + 2. * c[2] * a[1] * dybardy
                + 2. * c[1] * dybardy * dybardy
                + dfdybar * dybardyy;
            h[(2, 2)] = 2. * c[0] * a[2] * a[2]
                + 2. * c[2] * a[2] * dybardz
                + 2. * c[1] * dybardz * dybardz
                + dfdybar * dybardzz;
            let h01 = 2. * c[0] * a[0] * a[1]
                + c[2] * a[0] * dybardy
                + c[2] * dybardx * a[1]
                + 2. * c[2] * dybardx * dybardy
                + dfdybar * dybardxy;
            let h02 = 2. * c[0] * a[0] * a[2]
                + c[2] * a[0] * dybardz
                + c[2] * dybardx * a[2]
                + 2. * c[2] * dybardx * dybardz
                + dfdybar * dybardxz;
            let h12 = 2. * c[0] * a[1] * a[2]
                + c[2] * a[1] * dybardz
                + c[2] * dybardy * a[2]
                + 2. * c[2] * dybardy * dybardz
                + dfdybar * dybardyz;
            h[(0, 1)] = h01;
            h[(1, 0)] = h01;
            h[(0, 2)] = h02;
            h[(2, 0)] = h02;
            h[(1, 2)] = h12;
            h[(2, 1)] = h12;
        } else if c[2].abs() + c[4].abs() < 1.0e-9 && c[0].abs() > 1e-10 {
            // upstream sets (0,0) three times and leaves (1,1), (2,2) alone
            let aux = c[0] - c[1];
            h[(0, 0)] = aux * a[2] * a[2] + c[1];
            h[(0, 1)] = aux * a[0] * a[1];
            h[(1, 0)] = h[(0, 1)];
            h[(0, 2)] = aux * a[0] * a[2];
            h[(2, 0)] = h[(0, 2)];
            h[(1, 2)] = aux * a[1] * a[2];
            h[(2, 1)] = h[(1, 2)];
        }
        h
    }

    fn hesse_norm(&self) -> f64 {
        let c = &self.spline_coefficient;
        if c[1].abs() + c[3].abs() + c[4].abs() + c[5].abs() < 1.0e-9 {
            return 0.0;
        }
        if c[2].abs() + c[4].abs() < 1.0e-9 && c[0].abs() > 1e-10 {
            return 2. * c[0].abs().max(c[1].abs());
        }
        let sp = self.spline.start_pi().p;
        let ep = self.spline.end_pi().p;
        let alpha = (c[2] * (sp[0] - ep[0])).abs() / sp[1].abs().max(ep[1].abs());
        (2. * c[0].abs() + 2f64.sqrt() * c[2].abs()).max(2. * c[1].abs() + c[2] + 1.5 * alpha)
    }

    fn max_curvature(&self) -> f64 {
        let mut retval = self.spline.max_curvature();
        let checkpoints: Vec<Point2> = match &self.spline {
            SplineSeg::Spline3(s) => vec![s.p1.p, s.p2.p, s.p2.p, s.p3.p],
            SplineSeg::Line { p1, p2 } => vec![p1.p, p2.p],
            _ => Vec::new(),
        };
        for pair in checkpoints.chunks(2) {
            let v = pair[1] - pair[0];
            let mut n = Vec2::new(v[1], -v[0]);
            n.normalize();
            if n[1].abs() < 1e-15 {
                continue;
            }
            let t1 = -pair[0][1] / n[1];
            let t2 = -pair[1][1] / n[1];
            let c1 = if t1 > 0.0 { 1. / t1 } else { -1.0 };
            let c2 = if t2 > 0.0 { 1. / t2 } else { -1.0 };
            if c1 > retval {
                retval = c1;
            }
            if c2 > retval {
                retval = c2;
            }
        }
        retval
    }

    fn project(&self, p: &mut Point3) {
        let p2d = self.calc_proj(p);
        let y = (*p - self.p0) - p2d[0] * self.v_axis;
        let yl = y.length();
        let (p2d, _) = self.spline.project(p2d).expect("projection onto line or spline");
        *p = self.p0 + p2d[0] * self.v_axis;
        if yl > 1e-20 * dist(&self.spline.start_pi().p, &self.spline.end_pi().p) {
            *p += (p2d[1] / yl) * y;
        }
    }

    fn surface_point(&self) -> Point3 {
        let random_vec = Vec3::new(0.760320, -0.241175, 0.60311534);
        let mut n = self.v_axis.cross(&random_vec);
        n.normalize();
        let sp = self.spline.point(0.5);
        self.p0 + sp[0] * self.v_axis + sp[1] * n
    }
}

/// A solid of revolution (`Revolution`).
#[derive(Clone, Debug)]
pub struct Revolution {
    pd: PrimitiveData,
    faces: Vec<RevolutionFace>,
}

impl Revolution {
    /// `Revolution (p0, p1, spline)`
    pub fn new(p0: Point3, p1: Point3, splines: &[SplineSeg]) -> Self {
        let nsplines = splines.len();
        let mut v_axis = p1 - p0;
        v_axis.normalize();
        let mut typ = 0;
        if splines[0].start_pi().p[1] <= 0. && splines[nsplines - 1].end_pi().p[1] <= 0. {
            typ = 2;
        } else if dist(&splines[0].start_pi().p, &splines[nsplines - 1].end_pi().p) < 1e-7 {
            typ = 1;
        } else {
            eprintln!("Surface of revolution cannot be constructed");
        }
        let faces: Vec<RevolutionFace> = splines
            .iter()
            .enumerate()
            .map(|(i, s)| RevolutionFace::new(s.clone(), p0, v_axis, typ == 2 && i == 0, typ == 2 && i == nsplines - 1))
            .collect();
        let pd = PrimitiveData { surfaceids: vec![0; nsplines], surfaceactive: vec![1; nsplines] };
        Self { pd, faces }
    }

    /// The faces.
    pub fn faces(&self) -> &[RevolutionFace] {
        &self.faces
    }
}

impl Primitive for Revolution {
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
        let p2d = self.faces[0].calc_proj(p);
        let mut intersections_after = 0;
        let mut randomx: f64 = 7.42357;
        let mut randomy: f64 = 1.814756;
        let randomlen = (randomx * randomx + randomy * randomy).sqrt();
        randomx *= 1. / randomlen;
        randomy *= 1. / randomlen;
        let a = randomy;
        let b = -randomx;
        let c = -a * p2d[0] - b * p2d[1];
        for f in &self.faces {
            for q in f.spline.line_intersections(a, b, c, eps) {
                let t = (q[0] - p2d[0]) / randomx;
                if t < -eps {
                } else if t > eps {
                    intersections_after += 1;
                } else {
                    return InSolid::Intersect;
                }
            }
        }
        if intersections_after % 2 == 0 {
            InSolid::Outside
        } else {
            InSolid::Inside
        }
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
        let p_in_solid = self.point_in_solid(p, eps);
        if p_in_solid != InSolid::Intersect {
            return p_in_solid;
        }
        let mut intersecting: Vec<usize> =
            (0..self.faces.len()).filter(|&i| self.faces[i].point_in_face(p, eps)).collect();
        if intersecting.len() == 1 {
            let hv = self.faces[intersecting[0]].calc_gradient(p);
            let hv1 = *v * hv;
            if hv1 <= -eps {
                return InSolid::Inside;
            }
            if hv1 >= eps {
                return InSolid::Outside;
            }
            return InSolid::Intersect;
        } else if intersecting.len() == 2 {
            let (p2d, v2d) = self.faces[intersecting[0]].calc_proj_vec(p, v);
            let s0 = &self.faces[intersecting[0]].spline;
            if dist(&s0.start_pi().p, &p2d) < dist(&s0.end_pi().p, &p2d) {
                intersecting.swap(0, 1);
            }
            let mut t1 = match &self.faces[intersecting[0]].spline {
                SplineSeg::Line { p1, p2 } => p1.p - p2.p,
                SplineSeg::Spline3(s) => s.p2.p - s.p3.p,
                _ => Vec2::new(0., 0.),
            };
            let mut t2 = match &self.faces[intersecting[1]].spline {
                SplineSeg::Line { p1, p2 } => p2.p - p1.p,
                SplineSeg::Spline3(s) => s.p2.p - s.p1.p,
                _ => Vec2::new(0., 0.),
            };
            t1.normalize();
            t2.normalize();
            let d1 = v2d * t1;
            let d2 = v2d * t2;
            let n = if d1 > d2 { Vec2::new(t1[1], -t1[0]) } else { Vec2::new(-t2[1], t2[0]) };
            let d = v2d * n;
            if d > eps {
                return InSolid::Outside;
            } else if d < -eps {
                return InSolid::Inside;
            }
            return InSolid::Intersect;
        }
        eprintln!("Jo gibt's denn des?");
        InSolid::Intersect
    }

    fn vec_in_solid2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        let ret1 = self.vec_in_solid(p, v1, eps);
        if ret1 != InSolid::Intersect {
            return ret1;
        }
        self.vec_in_solid(p, &(*v1 + 0.01 * *v2), eps)
    }

    fn tangential_vec_surface_indices2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, surfind: &mut Vec<i32>, eps: f64) {
        for (i, f) in self.faces.iter().enumerate() {
            if !f.point_in_face(p, eps) {
                continue;
            }
            let (p2d, v12d) = f.calc_proj_vec(p, v1);
            let spline = &f.spline;
            let id = self.pd.surfaceids[i];
            if dist2(&spline.start_pi().p, &p2d) < sqr(eps) {
                let tang = spline.tangent(0.0);
                let ip = tang * v12d;
                if ip > eps {
                    surfind.push(id);
                } else if ip > -eps {
                    let (_, v22d) = f.calc_proj_vec(p, v2);
                    if tang * v22d > -eps {
                        surfind.push(id);
                    }
                }
            } else if dist2(&spline.end_pi().p, &p2d) < sqr(eps) {
                let tang = spline.tangent(1.0);
                let ip = tang * v12d;
                if ip < -eps {
                    surfind.push(id);
                } else if ip < eps {
                    let (_, v22d) = f.calc_proj_vec(p, v2);
                    if tang * v22d < eps {
                        surfind.push(id);
                    }
                }
            } else {
                surfind.push(id);
            }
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
