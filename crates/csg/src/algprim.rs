//! Algebraic primitives (`algprim.hpp` / `algprim.cpp`): quadrics (plane,
//! sphere, cylinder, elliptic cylinder, ellipsoid, cone, elliptic cone)
//! and the torus.

use std::any::Any;

use netgen_gprim::{dist, math, max2, min2, BoxSphere, Mat, Point2, Point3, Transformation, Vec2, Vec3};
use netgen_meshing::params::MeshingParameters;

use crate::one_surface_primitive;
use crate::surface::{InSolid, PrimitiveData, Surface, SurfaceData, TangentPlane};

/// The coefficients of a quadric
/// `cxx x^2 + cyy y^2 + czz z^2 + cxy xy + cxz xz + cyz yz + cx x + cy y + cz z + c1`
/// (`QuadraticSurface`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Quadric {
    /// `cxx`
    pub cxx: f64,
    /// `cyy`
    pub cyy: f64,
    /// `czz`
    pub czz: f64,
    /// `cxy`
    pub cxy: f64,
    /// `cxz`
    pub cxz: f64,
    /// `cyz`
    pub cyz: f64,
    /// `cx`
    pub cx: f64,
    /// `cy`
    pub cy: f64,
    /// `cz`
    pub cz: f64,
    /// `c1`
    pub c1: f64,
}

impl Quadric {
    /// `QuadraticSurface::CalcFunctionValue`
    pub fn value(&self, p: &Point3) -> f64 {
        p[0] * (self.cxx * p[0] + self.cxy * p[1] + self.cxz * p[2] + self.cx)
            + p[1] * (self.cyy * p[1] + self.cyz * p[2] + self.cy)
            + p[2] * (self.czz * p[2] + self.cz)
            + self.c1
    }
    /// `QuadraticSurface::CalcGradient`
    pub fn gradient(&self, p: &Point3) -> Vec3 {
        Vec3::new(
            2. * self.cxx * p[0] + self.cxy * p[1] + self.cxz * p[2] + self.cx,
            2. * self.cyy * p[1] + self.cxy * p[0] + self.cyz * p[2] + self.cy,
            2. * self.czz * p[2] + self.cxz * p[0] + self.cyz * p[1] + self.cz,
        )
    }
    /// `QuadraticSurface::CalcHesse`
    pub fn hesse(&self) -> Mat<3, 3> {
        let mut h: Mat<3, 3> = Mat::splat(0.0);
        h[(0, 0)] = 2. * self.cxx;
        h[(1, 1)] = 2. * self.cyy;
        h[(2, 2)] = 2. * self.czz;
        h[(0, 1)] = self.cxy;
        h[(1, 0)] = self.cxy;
        h[(0, 2)] = self.cxz;
        h[(2, 0)] = self.cxz;
        h[(1, 2)] = self.cyz;
        h[(2, 1)] = self.cyz;
        h
    }
    fn scale(&mut self, f: f64) {
        self.cxx /= f;
        self.cyy /= f;
        self.czz /= f;
        self.cxy /= f;
        self.cxz /= f;
        self.cyz /= f;
        self.cx /= f;
        self.cy /= f;
        self.cz /= f;
        self.c1 /= f;
    }
}

macro_rules! surface_common {
    () => {
        fn data(&self) -> &SurfaceData {
            &self.sd
        }
        fn data_mut(&mut self) -> &mut SurfaceData {
            &mut self.sd
        }
        fn as_any(&self) -> &dyn Any {
            self
        }
    };
}

macro_rules! quadric_fns {
    () => {
        fn is_quadratic(&self) -> bool {
            true
        }
        fn calc_function_value(&self, p: &Point3) -> f64 {
            self.q.value(p)
        }
        fn calc_gradient(&self, p: &Point3) -> Vec3 {
            self.q.gradient(p)
        }
        fn calc_hesse(&self, _p: &Point3) -> Mat<3, 3> {
            self.q.hesse()
        }
    };
}

/// A half space bounded by a plane through `p` with outer normal `n`
/// (`Plane`).
#[derive(Clone, Debug)]
pub struct Plane {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    p: Point3,
    n: Vec3,
    eps_base: f64,
}

impl Plane {
    /// `Plane (ap, an)`
    pub fn new(p: Point3, n: Vec3) -> Self {
        let mut s = Self {
            sd: SurfaceData::default(),
            pd: PrimitiveData::default(),
            q: Quadric::default(),
            p,
            n,
            eps_base: 1e-8,
        };
        s.calc_data();
        s
    }
    fn calc_data(&mut self) {
        self.n.normalize();
        self.q = Quadric {
            cx: self.n[0],
            cy: self.n[1],
            cz: self.n[2],
            c1: -(self.n[0] * self.p[0] + self.n[1] * self.p[1] + self.n[2] * self.p[2]),
            ..Quadric::default()
        };
    }
    /// `SetPrimitiveData`: point and normal.
    pub fn set_primitive_data(&mut self, p: Point3, n: Vec3) {
        self.p = p;
        self.n = n;
        self.calc_data();
    }
    /// The point (`P`).
    pub fn point(&self) -> Point3 {
        self.p
    }
    /// The unit normal (`N`).
    pub fn normal(&self) -> Vec3 {
        self.n
    }
    fn value(&self, p3d: &Point3) -> f64 {
        self.q.cx * p3d[0] + self.q.cy * p3d[1] + self.q.cz * p3d[2] + self.q.c1
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let val = self.value(b.center());
        if val > b.diam() / 2. {
            return InSolid::Outside;
        }
        if val < -b.diam() / 2. {
            return InSolid::Inside;
        }
        let vdiag = *b.bbox().pmax() - *b.bbox().pmin();
        let modify = (vdiag[0] * self.q.cx.abs() + vdiag[1] * self.q.cy.abs() + vdiag[2] * self.q.cz.abs()) / 2.;
        if val > 0.0 {
            if val - modify < 0.0 {
                return InSolid::Intersect;
            }
            InSolid::Outside
        } else {
            if val + modify > 0.0 {
                return InSolid::Intersect;
            }
            InSolid::Inside
        }
    }
    fn transform_impl(&mut self, trans: &Transformation<3>) {
        self.p = trans.apply(&self.p);
        self.n = trans.apply_vec(&self.n);
        self.calc_data();
    }
}

impl Surface for Plane {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        bbox: &netgen_gprim::bbox::BBox<3>,
        _facets: f64,
    ) {
        // a triangle containing the bounding box's section
        let mut c = bbox.center();
        let r = bbox.diam();
        self.project(&mut c);
        let mut t1 = self.n.normal();
        let mut t2 = self.n.cross(&t1);
        t1.normalize();
        t2.normalize();
        let s = 0.75f64.sqrt();
        tas.add_point(c + (-0.5 * r) * t2 + (s * r) * t1);
        tas.add_point(c + (-0.5 * r) * t2 + (-s * r) * t1);
        tas.add_point(c + r * t2);
        tas.add_triangle(crate::triapprox::TaTriangle::new(0, 0, 1, 2), false);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some(("plane", vec![self.p[0], self.p[1], self.p[2], self.n[0], self.n[1], self.n[2]]))
    }
    fn is_quadratic(&self) -> bool {
        true
    }
    fn calc_function_value(&self, p: &Point3) -> f64 {
        self.value(p)
    }
    fn calc_gradient(&self, _p: &Point3) -> Vec3 {
        Vec3::new(self.q.cx, self.q.cy, self.q.cz)
    }
    fn calc_hesse(&self, _p: &Point3) -> Mat<3, 3> {
        Mat::splat(0.0)
    }
    fn hesse_norm(&self) -> f64 {
        0.0
    }
    fn surface_point(&self) -> Point3 {
        self.p
    }
    fn is_identic(&self, s2: &dyn Surface, inv: &mut bool, eps: f64) -> bool {
        if let Some(ps2) = s2.as_any().downcast_ref::<Plane>() {
            let pp2 = ps2.surface_point();
            let n2 = s2.normal_vector(&pp2);
            if (self.n * n2).abs() < 1. - self.eps_base {
                return false;
            }
            if s2.calc_function_value(&self.p).abs() > eps {
                return false;
            }
        } else {
            if s2.calc_function_value(&self.p).abs() > eps {
                return false;
            }
            let hv1 = self.n.normal();
            let hv2 = self.n.cross(&hv1);
            if s2.calc_function_value(&(self.p + hv1)).abs() > eps {
                return false;
            }
            if s2.calc_function_value(&(self.p + hv2)).abs() > eps {
                return false;
            }
        }
        let n1 = self.normal_vector(&self.p);
        let n2 = s2.normal_vector(&self.p);
        *inv = n1 * n2 < 0.0;
        true
    }
    fn to_plane(&self, tp: &TangentPlane, p3d: &Point3, h: f64) -> (Point2, i32) {
        let mut p1p = *p3d - tp.p1;
        p1p /= h;
        (Point2::new(p1p * tp.ex, p1p * tp.ey), 0)
    }
    fn from_plane(&self, tp: &TangentPlane, pplane: &Point2, h: f64) -> Point3 {
        tp.p1 + (h * pplane[0]) * tp.ex + (h * pplane[1]) * tp.ey
    }
    fn project(&self, p3d: &mut Point3) {
        let val = self.value(p3d);
        *p3d -= val * self.n;
    }
}
one_surface_primitive!(Plane);

/// A ball (`Sphere`).
#[derive(Clone, Debug)]
pub struct Sphere {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    c: Point3,
    r: f64,
    invr: f64,
}

impl Sphere {
    /// `Sphere (ac, ar)`
    pub fn new(c: Point3, r: f64) -> Self {
        let mut s = Self {
            sd: SurfaceData::default(),
            pd: PrimitiveData::default(),
            q: Quadric::default(),
            c,
            r,
            invr: 1.0 / r,
        };
        s.calc_data();
        s
    }
    fn calc_data(&mut self) {
        let (c, r) = (self.c, self.r);
        self.q = Quadric {
            cxx: 0.5 / r,
            cyy: 0.5 / r,
            czz: 0.5 / r,
            cx: -c[0] / r,
            cy: -c[1] / r,
            cz: -c[2] / r,
            c1: (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) / (2. * r) - r / 2.,
            ..Quadric::default()
        };
    }
    /// The centre.
    pub fn center(&self) -> Point3 {
        self.c
    }
    /// The radius.
    pub fn radius(&self) -> f64 {
        self.r
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let d = dist(b.center(), &self.c);
        if d - b.diam() / 2. > self.r {
            return InSolid::Outside;
        }
        if d + b.diam() / 2. < self.r {
            return InSolid::Inside;
        }
        InSolid::Intersect
    }
    fn transform_impl(&mut self, trans: &Transformation<3>) {
        self.c = trans.apply(&self.c);
        self.calc_data();
    }
}

impl Surface for Sphere {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        let c = self.c;
        let r = self.r;
        for j in 0..=n {
            for i in 0..=n {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(n);
                let bg = std::f64::consts::PI * (f64::from(j) / f64::from(n) - 0.5);
                tas.add_point(Point3::new(
                    c[0] + r * netgen_gprim::math::cos(bg) * netgen_gprim::math::sin(lg),
                    c[1] + r * netgen_gprim::math::cos(bg) * netgen_gprim::math::cos(lg),
                    c[2] + r * netgen_gprim::math::sin(bg),
                ));
            }
        }
        crate::triapprox::grid_triangles(tas, n);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some(("sphere", vec![self.c[0], self.c[1], self.c[2], self.r]))
    }
    fn is_quadratic(&self) -> bool {
        true
    }
    fn calc_function_value(&self, p: &Point3) -> f64 {
        0.5 * (self.invr * (*p - self.c).length2() - self.r)
    }
    fn calc_gradient(&self, p: &Point3) -> Vec3 {
        self.q.gradient(p)
    }
    fn calc_hesse(&self, _p: &Point3) -> Mat<3, 3> {
        self.q.hesse()
    }
    fn hesse_norm(&self) -> f64 {
        2. / self.r
    }
    fn surface_point(&self) -> Point3 {
        self.c + self.r * Vec3::new(0.12345, 0.54321, 0.8304715488203073)
    }
    fn is_identic(&self, s2: &dyn Surface, inv: &mut bool, eps: f64) -> bool {
        let Some(sp2) = s2.as_any().downcast_ref::<Sphere>() else { return false };
        if dist(&sp2.c, &self.c) > eps || (sp2.r - self.r).abs() > eps {
            return false;
        }
        *inv = false;
        true
    }
    fn define_tangential_plane(&self, tp: &mut TangentPlane, ap1: &Point3, ap2: &Point3) {
        default_tangential_plane(self, tp, ap1, ap2);
        tp.ez = tp.p1 - self.c;
        tp.ez /= tp.ez.length();
        tp.ex = tp.p2 - tp.p1;
        tp.ex -= (tp.ex * tp.ez) * tp.ez;
        tp.ex /= tp.ex.length();
        tp.ey = tp.ez.cross(&tp.ex);
    }
    fn to_plane(&self, tp: &TangentPlane, p: &Point3, h: f64) -> (Point2, i32) {
        let p1top = self.c + (self.c - tp.p1);
        let p1topp = *p - p1top;
        let p1topp1 = tp.p1 - p1top;
        let mut m: Mat<3, 3> = Mat::splat(0.0);
        for i in 0..3 {
            m[(i, 0)] = tp.ex[i];
            m[(i, 1)] = tp.ey[i];
            m[(i, 2)] = p1topp[i];
        }
        let lam = m.solve(&p1topp1);
        let zone = if lam[2] > 2. { -1 } else { 0 };
        (Point2::new(-lam[0] / h, -lam[1] / h), zone)
    }
    fn from_plane(&self, tp: &TangentPlane, pplane: &Point2, h: f64) -> Point3 {
        plane_point_projected(self, tp, pplane, h)
    }
    fn project(&self, p: &mut Point3) {
        let mut v = *p - self.c;
        v *= self.r / v.length();
        *p = self.c + v;
    }
}
one_surface_primitive!(Sphere);

/// The default `DefineTangentialPlane` (`Surface::DefineTangentialPlane`).
fn default_tangential_plane(s: &dyn Surface, tp: &mut TangentPlane, ap1: &Point3, ap2: &Point3) {
    tp.p1 = *ap1;
    tp.p2 = *ap2;
    tp.ez = s.normal_vector(&tp.p1);
    tp.ex = tp.p2 - tp.p1;
    tp.ex -= (tp.ex * tp.ez) * tp.ez;
    tp.ex.normalize();
    tp.ey = tp.ez.cross(&tp.ex);
}

/// `FromPlane` of spheres and cylinders: componentwise, then projected.
fn plane_point_projected(s: &dyn Surface, tp: &TangentPlane, pplane: &Point2, h: f64) -> Point3 {
    let pp = [pplane[0] * h, pplane[1] * h];
    let mut p = Point3::default();
    for k in 0..3 {
        p[k] = tp.p1[k] + pp[0] * tp.ex[k] + pp[1] * tp.ey[k];
    }
    s.project(&mut p);
    p
}

/// A cylinder of radius `r` around the axis through `a` and `b`
/// (`Cylinder`).
#[derive(Clone, Debug)]
pub struct Cylinder {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    a: Point3,
    b: Point3,
    r: f64,
    vab: Vec3,
}

impl Cylinder {
    /// `Cylinder (aa, ab, ar)`
    pub fn new(a: Point3, b: Point3, r: f64) -> Self {
        let mut s = Self {
            sd: SurfaceData::default(),
            pd: PrimitiveData::default(),
            q: Quadric::default(),
            a,
            b,
            r,
            vab: Vec3::default(),
        };
        s.calc_data();
        s
    }
    fn calc_data(&mut self) {
        let (a, r) = (self.a, self.r);
        self.vab = self.b - self.a;
        let l = self.vab.length();
        self.vab /= l;
        let vab = self.vab;
        let mut q = Quadric {
            cxx: 0.5 / r,
            cyy: 0.5 / r,
            czz: 0.5 / r,
            cx: -a[0] / r,
            cy: -a[1] / r,
            cz: -a[2] / r,
            c1: (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]) / (2. * r),
            ..Quadric::default()
        };
        let hv = a[0] * vab[0] + a[1] * vab[1] + a[2] * vab[2];
        q.cxx -= vab[0] * vab[0] / (2. * r);
        q.cyy -= vab[1] * vab[1] / (2. * r);
        q.czz -= vab[2] * vab[2] / (2. * r);
        q.cxy -= vab[0] * vab[1] / r;
        q.cxz -= vab[0] * vab[2] / r;
        q.cyz -= vab[1] * vab[2] / r;
        q.cx += vab[0] * hv / r;
        q.cy += vab[1] * hv / r;
        q.cz += vab[2] * hv / r;
        q.c1 -= hv * hv / (2. * r);
        q.c1 -= r / 2.;
        self.q = q;
    }
    /// The axis point `a`.
    pub fn a(&self) -> Point3 {
        self.a
    }
    /// The axis point `b`.
    pub fn b(&self) -> Point3 {
        self.b
    }
    /// The radius.
    pub fn r(&self) -> f64 {
        self.r
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let mut d = 2. * self.q.value(b.center()) * self.r + self.r * self.r;
        if d <= 0.0 {
            d = 0.0;
        } else {
            d = (d + 1e-16).sqrt();
        }
        if d - b.diam() / 2. > self.r {
            return InSolid::Outside;
        }
        if d + b.diam() / 2. < self.r {
            return InSolid::Inside;
        }
        InSolid::Intersect
    }
    fn transform_impl(&mut self, trans: &Transformation<3>) {
        self.a = trans.apply(&self.a);
        self.b = trans.apply(&self.b);
        self.calc_data();
    }
}

impl Surface for Cylinder {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        let lvab = self.b - self.a;
        let mut n1 = lvab.normal();
        let mut n2 = lvab.cross(&n1);
        n1.normalize();
        n2.normalize();
        for j in 0..=n {
            for i in 0..=n {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(n);
                let bg = f64::from(j) / f64::from(n);
                tas.add_point(
                    self.a
                        + (bg * lvab)
                        + ((self.r * netgen_gprim::math::cos(lg)) * n1)
                        + ((self.r * netgen_gprim::math::sin(lg)) * n2),
                );
            }
        }
        crate::triapprox::grid_triangles(tas, n);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some(("cylinder", vec![self.a[0], self.a[1], self.a[2], self.b[0], self.b[1], self.b[2], self.r]))
    }
    quadric_fns!();
    fn hesse_norm(&self) -> f64 {
        2. / self.r
    }
    fn surface_point(&self) -> Point3 {
        let vab = self.vab;
        let mut vr =
            if vab[0].abs() > vab[2].abs() { Vec3::new(vab[1], -vab[0], 0.0) } else { Vec3::new(0.0, -vab[2], vab[1]) };
        vr *= self.r / vr.length();
        self.a + vr
    }
    fn is_identic(&self, s2: &dyn Surface, inv: &mut bool, eps: f64) -> bool {
        let Some(cyl2) = s2.as_any().downcast_ref::<Cylinder>() else { return false };
        if (cyl2.r - self.r).abs() > eps {
            return false;
        }
        let v1 = self.b - self.a;
        let v2 = cyl2.a - self.a;
        if v1.cross(&v2).length2() > 1e-20 * v1.length2() * v2.length2() {
            return false;
        }
        let v2 = cyl2.b - self.a;
        if v1.cross(&v2).length2() > 1e-20 * v1.length2() * v2.length2() {
            return false;
        }
        *inv = false;
        true
    }
    fn define_tangential_plane(&self, tp: &mut TangentPlane, ap1: &Point3, ap2: &Point3) {
        default_tangential_plane(self, tp, ap1, ap2);
        tp.ez = netgen_gprim::point::center2(&tp.p1, &tp.p2) - self.a;
        tp.ez -= (tp.ez * self.vab) * self.vab;
        tp.ez /= tp.ez.length();
        tp.ex = tp.p2 - tp.p1;
        tp.ex -= (tp.ex * tp.ez) * tp.ez;
        tp.ex /= tp.ex.length();
        tp.ey = tp.ez.cross(&tp.ex);
    }
    fn to_plane(&self, tp: &TangentPlane, p: &Point3, h: f64) -> (Point2, i32) {
        let vab = self.vab;
        let mut cp1p2 = netgen_gprim::point::center2(&tp.p1, &tp.p2);
        self.project(&mut cp1p2);
        let ccp1p2 = self.a + ((cp1p2 - self.a) * vab) * vab;
        let mut er = cp1p2 - ccp1p2;
        er.normalize();
        let ephi = vab.cross(&er);
        let polar = |q: &Point3| -> (f64, f64) {
            let co = er * (*q - ccp1p2);
            let si = ephi * (*q - ccp1p2);
            (math::atan2(si, co), vab * (*q - ccp1p2))
        };
        let (phi1, z1) = polar(&tp.p1);
        let p1p = Point2::new(self.r * phi1, z1);
        let (phi2, z2) = polar(&tp.p2);
        let p2p = Point2::new(self.r * phi2, z2);
        let (phi, zz) = polar(p);
        let pp = Point2::new(self.r * phi, zz);
        let mut zone = 0;
        if phi > 1.57 {
            zone = 1;
        }
        if phi < -1.57 {
            zone = 2;
        }
        let mut e2x = p2p - p1p;
        e2x /= e2x.length();
        let e2y = Vec2::new(-e2x[1], e2x[0]);
        let p1pp = pp - p1p;
        (Point2::new((p1pp * e2x) / h, (p1pp * e2y) / h), zone)
    }
    fn from_plane(&self, tp: &TangentPlane, pplane: &Point2, h: f64) -> Point3 {
        plane_point_projected(self, tp, pplane, h)
    }
    fn project(&self, p: &mut Point3) {
        let c = self.a + ((*p - self.a) * self.vab) * self.vab;
        let mut v = *p - c;
        v *= self.r / v.length();
        *p = c + v;
    }
}
one_surface_primitive!(Cylinder);

/// A cylinder with elliptic cross section (`EllipticCylinder`).
#[derive(Clone, Debug)]
pub struct EllipticCylinder {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    a: Point3,
    vl: Vec3,
    vs: Vec3,
}

impl EllipticCylinder {
    /// The cylinder with the axes as given (`SetPrimitiveData`, which
    /// does not reorder them).
    pub fn from_axes(a: Point3, vl: Vec3, vs: Vec3) -> Self {
        let mut s = Self { sd: SurfaceData::default(), pd: PrimitiveData::default(), q: Quadric::default(), a, vl, vs };
        s.calc_data();
        s
    }

    /// `EllipticCylinder (aa, avl, avs)`: the longer axis first.
    pub fn new(a: Point3, avl: Vec3, avs: Vec3) -> Self {
        let (vl, vs) = if avl.length2() > avs.length2() { (avl, avs) } else { (avs, avl) };
        let mut s = Self { sd: SurfaceData::default(), pd: PrimitiveData::default(), q: Quadric::default(), a, vl, vs };
        s.calc_data();
        s
    }
    fn calc_data(&mut self) {
        let mut lvl = self.vl.length2();
        if lvl < 1e-32 {
            lvl = 1.;
        }
        let mut lvs = self.vs.length2();
        if lvs < 1e-32 {
            lvs = 1.;
        }
        let hvl = (1.0 / lvl) * self.vl;
        let hvs = (1.0 / lvs) * self.vs;
        let va = self.a.to_vector();
        let v = -2. * (va * hvl) * hvl - 2. * (va * hvs) * hvs;
        self.q = Quadric {
            cxx: hvl[0] * hvl[0] + hvs[0] * hvs[0],
            cyy: hvl[1] * hvl[1] + hvs[1] * hvs[1],
            czz: hvl[2] * hvl[2] + hvs[2] * hvs[2],
            cxy: 2. * (hvl[0] * hvl[1] + hvs[0] * hvs[1]),
            cxz: 2. * (hvl[0] * hvl[2] + hvs[0] * hvs[2]),
            cyz: 2. * (hvl[1] * hvl[2] + hvs[1] * hvs[2]),
            c1: (va * hvl) * (va * hvl) + (va * hvs) * (va * hvs) - 1.,
            cx: v[0],
            cy: v[1],
            cz: v[2],
        };
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let grad = 2.0 / self.vs.length();
        let ggrad = 1.0 / self.vs.length2();
        let val = self.q.value(b.center());
        let r = b.diam() / 2.;
        let maxval = grad * r + ggrad * r * r;
        if val > maxval {
            return InSolid::Outside;
        }
        if val < -maxval {
            return InSolid::Inside;
        }
        InSolid::Intersect
    }
    fn transform_impl(&mut self, _trans: &Transformation<3>) {
        panic!("Primitive::Transform not implemented for EllipticCylinder");
    }
}

impl Surface for EllipticCylinder {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        let axis = self.vl.cross(&self.vs);
        for j in 0..=n {
            for i in 0..=n {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(n);
                let bg = f64::from(j) / f64::from(n);
                tas.add_point(
                    self.a
                        + (bg * axis)
                        + netgen_gprim::math::cos(lg) * self.vl
                        + netgen_gprim::math::sin(lg) * self.vs,
                );
            }
        }
        crate::triapprox::grid_triangles(tas, n);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some((
            "ellipticcylinder",
            vec![
                self.a[0], self.a[1], self.a[2], self.vl[0], self.vl[1], self.vl[2], self.vs[0], self.vs[1], self.vs[2],
            ],
        ))
    }
    quadric_fns!();
    fn hesse_norm(&self) -> f64 {
        1.0 / min2(self.vs.length2(), self.vl.length2())
    }
    fn max_curvature(&self) -> f64 {
        let aa = self.vs.length();
        let bb = self.vl.length();
        max2(bb / (aa * aa), aa / (bb * bb))
    }
    fn max_curvature_loc(&self, _p: &Point3, _rad: f64) -> f64 {
        self.max_curvature()
    }
    fn surface_point(&self) -> Point3 {
        self.a + self.vl
    }
    fn is_identic(&self, s2: &dyn Surface, _inv: &mut bool, eps: f64) -> bool {
        let Some(ps2) = s2.as_any().downcast_ref::<EllipticCylinder>() else { return false };
        !((self.vl - ps2.vl).length() > eps || (self.vs - ps2.vs).length() > eps || (self.a - ps2.a).length() > eps)
    }
}
one_surface_primitive!(EllipticCylinder);

/// An ellipsoid with centre `a` and semi-axes `v1`, `v2`, `v3`
/// (`Ellipsoid`).
#[derive(Clone, Debug)]
pub struct Ellipsoid {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    a: Point3,
    v1: Vec3,
    v2: Vec3,
    v3: Vec3,
    rmin: f64,
}

impl Ellipsoid {
    /// `Ellipsoid (aa, av1, av2, av3)`
    pub fn new(a: Point3, v1: Vec3, v2: Vec3, v3: Vec3) -> Self {
        let mut s = Self {
            sd: SurfaceData::default(),
            pd: PrimitiveData::default(),
            q: Quadric::default(),
            a,
            v1,
            v2,
            v3,
            rmin: 0.0,
        };
        s.calc_data();
        s
    }
    fn calc_data(&mut self) {
        let fix = |l: f64| if l < 1e-32 { 1. } else { l };
        let lv1 = fix(self.v1.length2());
        let lv2 = fix(self.v2.length2());
        let lv3 = fix(self.v3.length2());
        self.rmin = min2(lv1, min2(lv2, lv3)).sqrt();
        let hv1 = (1.0 / lv1) * self.v1;
        let hv2 = (1.0 / lv2) * self.v2;
        let hv3 = (1.0 / lv3) * self.v3;
        let va = self.a.to_vector();
        let v = -2. * (va * hv1) * hv1 - 2. * (va * hv2) * hv2 - 2. * (va * hv3) * hv3;
        self.q = Quadric {
            cxx: hv1[0] * hv1[0] + hv2[0] * hv2[0] + hv3[0] * hv3[0],
            cyy: hv1[1] * hv1[1] + hv2[1] * hv2[1] + hv3[1] * hv3[1],
            czz: hv1[2] * hv1[2] + hv2[2] * hv2[2] + hv3[2] * hv3[2],
            cxy: 2. * (hv1[0] * hv1[1] + hv2[0] * hv2[1] + hv3[0] * hv3[1]),
            cxz: 2. * (hv1[0] * hv1[2] + hv2[0] * hv2[2] + hv3[0] * hv3[2]),
            cyz: 2. * (hv1[1] * hv1[2] + hv2[1] * hv2[2] + hv3[1] * hv3[2]),
            c1: (va * hv1) * (va * hv1) + (va * hv2) * (va * hv2) + (va * hv3) * (va * hv3) - 1.,
            cx: v[0],
            cy: v[1],
            cz: v[2],
        };
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let ggrad = 1.0 / (self.rmin * self.rmin);
        let val = self.q.value(b.center());
        let grad = self.q.gradient(b.center()).length();
        let r = b.diam() / 2.;
        let maxval = grad * r + ggrad * r * r;
        if val > maxval {
            return InSolid::Outside;
        }
        if val < -maxval {
            return InSolid::Inside;
        }
        InSolid::Intersect
    }
    fn transform_impl(&mut self, _trans: &Transformation<3>) {
        panic!("Primitive::Transform not implemented for Ellipsoid");
    }
}

impl Surface for Ellipsoid {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        for j in 0..=n {
            for i in 0..=n {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(n);
                let bg = std::f64::consts::PI * (f64::from(j) / f64::from(n) - 0.5);
                tas.add_point(
                    self.a
                        + netgen_gprim::math::sin(bg) * self.v1
                        + (netgen_gprim::math::cos(bg) * netgen_gprim::math::sin(lg)) * self.v2
                        + (netgen_gprim::math::cos(bg) * netgen_gprim::math::cos(lg)) * self.v3,
                );
            }
        }
        crate::triapprox::grid_triangles(tas, n);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some((
            "ellipsoid",
            vec![
                self.a[0], self.a[1], self.a[2], self.v1[0], self.v1[1], self.v1[2], self.v2[0], self.v2[1],
                self.v2[2], self.v3[0], self.v3[1], self.v3[2],
            ],
        ))
    }
    quadric_fns!();
    fn hesse_norm(&self) -> f64 {
        1.0 / (self.rmin * self.rmin)
    }
    fn max_curvature(&self) -> f64 {
        let a2 = self.v1.length2();
        let b2 = self.v2.length2();
        let c2 = self.v3.length2();
        let m = [a2.sqrt() / min2(b2, c2), b2.sqrt() / min2(a2, c2), c2.sqrt() / min2(a2, b2)];
        max2(m[0], max2(m[1], m[2]))
    }
    fn surface_point(&self) -> Point3 {
        self.a + self.v1
    }
}
one_surface_primitive!(Ellipsoid);

/// A truncated cone with radius `ra` at `a` and `rb` at `b` (`Cone`).
#[derive(Clone, Debug)]
pub struct Cone {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    a: Point3,
    b: Point3,
    ra: f64,
    rb: f64,
    minr: f64,
    vab: Vec3,
    t1vec: Vec3,
    t1: f64,
    cosphi: f64,
}

impl Cone {
    /// `Cone (aa, ab, ara, arb)`
    pub fn new(a: Point3, b: Point3, ra: f64, rb: f64) -> Self {
        let mut s = Self {
            sd: SurfaceData::default(),
            pd: PrimitiveData::default(),
            q: Quadric::default(),
            a,
            b,
            ra,
            rb,
            minr: 0.0,
            vab: Vec3::default(),
            t1vec: Vec3::default(),
            t1: 0.0,
            cosphi: 0.0,
        };
        s.calc_data();
        s
    }
    fn calc_data(&mut self) {
        let (a, ra, rb) = (self.a, self.ra, self.rb);
        self.minr = if ra < rb { ra } else { rb };
        let vab = self.b - self.a;
        self.vab = vab;
        let vabl = vab.length();
        let va = a.to_vector();
        self.cosphi = vabl / (vabl * vabl + (ra - rb) * (ra - rb)).sqrt();
        let mut t0vec = vab;
        t0vec /= vabl * vabl;
        let t0 = -(va * vab) / (vabl * vabl);
        let mut t1vec = t0vec;
        t1vec *= rb - ra;
        let t1 = ra + (rb - ra) * t0;
        self.t1vec = t1vec;
        self.t1 = t1;
        let vv = vab * vab;
        let mut q = Quadric {
            cxx: 1. - vv * t0vec[0] * t0vec[0] - t1vec[0] * t1vec[0],
            cyy: 1. - vv * t0vec[1] * t0vec[1] - t1vec[1] * t1vec[1],
            czz: 1. - vv * t0vec[2] * t0vec[2] - t1vec[2] * t1vec[2],
            cxy: -2. * vv * t0vec[0] * t0vec[1] - 2. * t1vec[0] * t1vec[1],
            cxz: -2. * vv * t0vec[0] * t0vec[2] - 2. * t1vec[0] * t1vec[2],
            cyz: -2. * vv * t0vec[1] * t0vec[2] - 2. * t1vec[1] * t1vec[2],
            cx: -2. * a[0] - 2. * vv * t0 * t0vec[0] - 2. * t1 * t1vec[0],
            cy: -2. * a[1] - 2. * vv * t0 * t0vec[1] - 2. * t1 * t1vec[1],
            cz: -2. * a[2] - 2. * vv * t0 * t0vec[2] - 2. * t1 * t1vec[2],
            c1: va.length2() - vv * t0 * t0 - t1 * t1,
        };
        q.scale(max2(ra, rb));
        self.q = q;
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let cv = b.center().to_vector();
        let rzp = cv * self.t1vec + self.t1;
        let mut d = (self.q.value(b.center()) * max2(self.ra, self.rb) + rzp * rzp).sqrt() - rzp;
        d *= self.cosphi;
        let mut res = InSolid::Intersect;
        if d - b.diam() > 0.0 {
            res = InSolid::Outside;
        }
        if d + b.diam() < 0.0 {
            res = InSolid::Inside;
        }
        res
    }
    fn transform_impl(&mut self, _trans: &Transformation<3>) {
        panic!("Primitive::Transform not implemented for Cone");
    }
}

impl Surface for Cone {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        let lvab = self.b - self.a;
        let mut n1 = lvab.normal();
        let mut n2 = lvab.cross(&n1);
        n1.normalize();
        n2.normalize();
        for j in 0..=n {
            for i in 0..=n {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(n);
                let bg = f64::from(j) / f64::from(n);
                let rr = self.ra + (self.rb - self.ra) * bg;
                tas.add_point(
                    self.a
                        + (bg * lvab)
                        + ((rr * netgen_gprim::math::cos(lg)) * n1)
                        + ((rr * netgen_gprim::math::sin(lg)) * n2),
                );
            }
        }
        crate::triapprox::grid_triangles(tas, n);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some(("cone", vec![self.a[0], self.a[1], self.a[2], self.b[0], self.b[1], self.b[2], self.ra, self.rb]))
    }
    quadric_fns!();
    fn hesse_norm(&self) -> f64 {
        2. / self.minr
    }
    fn loc_h(&self, p: &Point3, _x: f64, _c: f64, mparam: &MeshingParameters, hmax: f64) -> f64 {
        let g = self.q.gradient(p);
        let q = &self.q;
        let lam = g.length();
        let mut meancurv = -(2. * g[0] * g[1] * q.cxy - 2. * q.czz * (g[0] * g[0] + g[1] * g[1])
            + 2. * g[1] * g[2] * q.cyz
            - 2. * q.cxx * (g[1] * g[1] + g[2] * g[2])
            + 2. * g[0] * g[2] * q.cxz
            - 2. * q.cyy * (g[0] * g[0] + g[2] * g[2]))
            / (3. * lam * lam * lam);
        meancurv = meancurv.abs();
        if meancurv < 1e-20 {
            meancurv = 1e-20;
        }
        let hcurv = 1.0 / (4. * meancurv * mparam.curvaturesafety);
        min2(hmax, hcurv)
    }
    fn surface_point(&self) -> Point3 {
        let mut vr = self.vab.normal();
        vr *= self.ra / vr.length();
        self.a + vr
    }
}
one_surface_primitive!(Cone);

/// A cone with elliptic cross section (`EllipticCone`).
#[derive(Clone, Debug)]
pub struct EllipticCone {
    sd: SurfaceData,
    pd: PrimitiveData,
    q: Quadric,
    a: Point3,
    vl: Vec3,
    vs: Vec3,
    h: f64,
    vlr: f64,
}

impl EllipticCone {
    /// `EllipticCone (aa, avl, avs, ah, avlr)`
    pub fn new(a: Point3, avl: Vec3, avs: Vec3, h: f64, vlr: f64) -> Self {
        let (vl, vs) = if avl.length2() >= avs.length2() { (avl, avs) } else { (avs, avl) };
        let mut s =
            Self { sd: SurfaceData::default(), pd: PrimitiveData::default(), q: Quadric::default(), a, vl, vs, h, vlr };
        s.calc_data();
        s
    }
    fn t1(&self) -> (Vec3, f64, f64) {
        let mut nh = self.vl.cross(&self.vs);
        nh.normalize();
        let lvl = self.vl.length();
        let t1vec = lvl * (self.vlr - 1.) * (1. / self.h) * nh;
        let va = self.a.to_vector();
        let t1 = lvl * (1. - (self.vlr - 1.) * (1. / self.h) * (va * nh));
        (t1vec, t1, lvl)
    }
    fn calc_data(&mut self) {
        let (t1vec, t1, lvl) = self.t1();
        let lvs = self.vs.length();
        let va = self.a.to_vector();
        let nvl = (1.0 / lvl) * self.vl;
        let nvs = (1.0 / lvs) * self.vs;
        let ellipt2 = (lvl / lvs) * (lvl / lvs);
        let v = -2.0 * ((va * nvl) * nvl + ellipt2 * (va * nvs) * nvs + t1 * t1vec);
        let mut q = Quadric {
            cxx: nvl[0] * nvl[0] + ellipt2 * nvs[0] * nvs[0] - t1vec[0] * t1vec[0],
            cyy: nvl[1] * nvl[1] + ellipt2 * nvs[1] * nvs[1] - t1vec[1] * t1vec[1],
            czz: nvl[2] * nvl[2] + ellipt2 * nvs[2] * nvs[2] - t1vec[2] * t1vec[2],
            cxy: 2. * (nvl[0] * nvl[1] + ellipt2 * nvs[0] * nvs[1] - t1vec[0] * t1vec[1]),
            cxz: 2. * (nvl[0] * nvl[2] + ellipt2 * nvs[0] * nvs[2] - t1vec[0] * t1vec[2]),
            cyz: 2. * (nvl[1] * nvl[2] + ellipt2 * nvs[1] * nvs[2] - t1vec[1] * t1vec[2]),
            cx: v[0],
            cy: v[1],
            cz: v[2],
            c1: (va * nvl) * (va * nvl) + ellipt2 * (va * nvs) * (va * nvs) - t1 * t1,
        };
        let lvltop = self.vlr * lvl;
        q.scale(max2(lvl, lvltop));
        self.q = q;
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let cv = b.center().to_vector();
        let (t1vec, t1, lvl) = self.t1();
        let rp = cv * t1vec + t1;
        let lvltop = self.vlr * lvl;
        let maxlvl = max2(lvl, lvltop);
        let d = (self.q.value(b.center()) * maxlvl + rp * rp).sqrt() - rp;
        if d - b.diam() > 0.0 {
            return InSolid::Outside;
        }
        if d + b.diam() < 0.0 {
            return InSolid::Inside;
        }
        InSolid::Intersect
    }
    fn transform_impl(&mut self, _trans: &Transformation<3>) {
        panic!("Primitive::Transform not implemented for EllipticCone");
    }
}

impl Surface for EllipticCone {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let n = facets as i32 + 1;
        let mut nh = self.vl.cross(&self.vs);
        nh.normalize();
        let vh = self.h * nh;
        let lvl = self.vl.length();
        let lvs = self.vs.length();
        let nvl = (1.0 / lvl) * self.vl;
        let nvs = (1.0 / lvs) * self.vs;
        for j in 0..=n {
            for i in 0..=n {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(n);
                let bg = f64::from(j) / f64::from(n);
                tas.add_point(
                    self.a
                        + (bg * vh)
                        + ((lvl * (1.0 + (self.vlr - 1.0) * bg) * netgen_gprim::math::cos(lg)) * nvl)
                        + ((lvs * (1.0 + (self.vlr - 1.0) * bg) * netgen_gprim::math::sin(lg)) * nvs),
                );
            }
        }
        crate::triapprox::grid_triangles(tas, n);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some((
            "ellipticcone",
            vec![
                self.a[0], self.a[1], self.a[2], self.vl[0], self.vl[1], self.vl[2], self.vs[0], self.vs[1],
                self.vs[2], self.h, self.vlr,
            ],
        ))
    }
    quadric_fns!();
    fn hesse_norm(&self) -> f64 {
        1.0 / min2(self.vs.length2(), self.vl.length2())
    }
    fn max_curvature(&self) -> f64 {
        let a = self.vs.length();
        let b = self.vl.length();
        max2(b / (a * a), a / (b * b))
    }
    fn max_curvature_loc(&self, _p: &Point3, _rad: f64) -> f64 {
        self.max_curvature()
    }
    fn surface_point(&self) -> Point3 {
        self.a + self.vl
    }
}
one_surface_primitive!(EllipticCone);

/// A torus with centre `c`, axis `n`, radii `big_r` and `r` (`Torus`).
#[derive(Clone, Debug)]
pub struct Torus {
    sd: SurfaceData,
    pd: PrimitiveData,
    c: Point3,
    n: Vec3,
    big_r: f64,
    r: f64,
}

impl Torus {
    /// `Torus (ac, an, aR, ar)`
    pub fn new(c: Point3, n: Vec3, big_r: f64, r: f64) -> Self {
        Self { sd: SurfaceData::default(), pd: PrimitiveData::default(), c, n, big_r, r }
    }
    fn box_in_solid_impl(&self, b: &BoxSphere<3>) -> InSolid {
        let v1 = *b.center() - self.c;
        let a1 = v1.length2();
        let a2 = self.n * v1;
        let a4 = self.n.length2();
        let d = (a1 + self.big_r * self.big_r - 2. * self.big_r * (a1 - a2 * a2 / a4).sqrt()).sqrt();
        if d - b.diam() / 2. > self.r {
            return InSolid::Outside;
        }
        if d + b.diam() / 2. < self.r {
            return InSolid::Inside;
        }
        InSolid::Intersect
    }
    fn transform_impl(&mut self, trans: &Transformation<3>) {
        self.c = trans.apply(&self.c);
        self.n = trans.apply_vec(&self.n);
    }
}

impl Surface for Torus {
    fn triangle_approximation(
        &self,
        tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        facets: f64,
    ) {
        let nn = facets as i32 + 1;
        let mut lvab = self.n;
        lvab.normalize();
        let mut n1 = lvab.normal();
        n1.normalize();
        let mut n2 = lvab.cross(&n1);
        n2.normalize();
        for j in 0..=nn {
            for i in 0..=nn {
                let lg = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(nn);
                let bg = 2.0 * std::f64::consts::PI * f64::from(j) / f64::from(nn);
                tas.add_point(
                    self.c
                        + (self.big_r + self.r * netgen_gprim::math::cos(lg))
                            * (netgen_gprim::math::cos(bg) * n1 + netgen_gprim::math::sin(bg) * n2)
                        + (self.r * netgen_gprim::math::sin(lg)) * self.n,
                );
            }
        }
        crate::triapprox::grid_triangles(tas, nn);
    }
    surface_common!();
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        Some(("torus", vec![self.c[0], self.c[1], self.c[2], self.n[0], self.n[1], self.n[2], self.big_r, self.r]))
    }
    fn calc_function_value(&self, p: &Point3) -> f64 {
        let v1 = *p - self.c;
        let abs2 = v1.length2();
        let tau = v1 * self.n;
        let rho = (abs2 - tau * tau).sqrt();
        (self.big_r - rho) * (self.big_r - rho) + tau * tau - self.r * self.r
    }
    fn calc_gradient(&self, p: &Point3) -> Vec3 {
        let v1 = *p - self.c;
        let abs2 = v1.length2();
        let tau = v1 * self.n;
        let rho = (abs2 - tau * tau).sqrt();
        let gradabs2 = 2.0 * v1;
        let gradtau = self.n;
        let gradrho = 0.5 / rho * (gradabs2 - 2. * tau * gradtau);
        -2. * (self.big_r - rho) * gradrho + 2. * tau * gradtau
    }
    fn hesse_norm(&self) -> f64 {
        4. / (self.r * self.r)
    }
    fn surface_point(&self) -> Point3 {
        let mut vn = self.n.normal();
        vn.normalize();
        self.c + (self.big_r + self.r) * vn
    }
    fn is_identic(&self, s2: &dyn Surface, inv: &mut bool, eps: f64) -> bool {
        let Some(t2) = s2.as_any().downcast_ref::<Torus>() else { return false };
        if (t2.big_r - self.big_r).abs() > eps || (t2.r - self.r).abs() > eps {
            return false;
        }
        let v2 = t2.n - self.n;
        if v2 * v2 > eps {
            return false;
        }
        let v2 = t2.c - self.c;
        if v2 * v2 > eps {
            return false;
        }
        *inv = false;
        true
    }
}
one_surface_primitive!(Torus);
