//! Surfaces and primitives (`surface.hpp` / `surface.cpp`): implicit
//! surfaces `f(x) = 0` (inside where `f < 0`) and the primitives that test
//! points, vectors and boxes against them.

use std::any::Any;

use netgen_gprim::{BoxSphere, Mat, Point2, Point3, Vec3};
use netgen_meshing::params::MeshingParameters;

/// Position relative to a solid (`INSOLID_TYPE`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InSolid {
    /// Outside (`IS_OUTSIDE`).
    Outside = 0,
    /// Inside (`IS_INSIDE`).
    Inside = 1,
    /// On the boundary or undecided (`DOES_INTERSECT`).
    Intersect = 2,
}

/// The data every surface carries (`Surface`'s members).
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceData {
    /// Inverted orientation (`inverse`).
    pub inverse: bool,
    /// Maximal mesh size (`maxh`).
    pub maxh: f64,
    /// Name (`name`).
    pub name: String,
    /// Boundary condition number, -1 for none (`bcprop`).
    pub bcprop: i32,
    /// Boundary condition name (`bcname`).
    pub bcname: String,
}

impl Default for SurfaceData {
    fn default() -> Self {
        Self { inverse: false, maxh: 1e10, name: "noname".into(), bcprop: -1, bcname: "default".into() }
    }
}

/// The local plane of surface meshing (`Surface`'s `p1, p2, ex, ey, ez`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TangentPlane {
    /// First point of the base line.
    pub p1: Point3,
    /// Second point of the base line.
    pub p2: Point3,
    /// First axis.
    pub ex: Vec3,
    /// Second axis.
    pub ey: Vec3,
    /// Normal.
    pub ez: Vec3,
}

/// An implicit surface (`Surface`).
pub trait Surface: Any {
    /// The common data.
    fn data(&self) -> &SurfaceData;
    /// The common data, mutable.
    fn data_mut(&mut self) -> &mut SurfaceData;
    /// For downcasts in [`Surface::is_identic`].
    fn as_any(&self) -> &dyn Any;
    /// Class name and coefficients of a one-surface primitive
    /// (`OneSurfacePrimitive::GetPrimitiveData`).
    fn primitive_data(&self) -> Option<(&'static str, Vec<f64>)> {
        None
    }
    /// Is the surface a `QuadraticSurface`?
    fn is_quadratic(&self) -> bool {
        false
    }

    /// `CalcFunctionValue`
    fn calc_function_value(&self, p: &Point3) -> f64;
    /// `CalcGradient`
    fn calc_gradient(&self, p: &Point3) -> Vec3;
    /// `CalcHesse`: central differences of the gradient by default.
    fn calc_hesse(&self, p: &Point3) -> Mat<3, 3> {
        let dx = 1e-5;
        let mut hesse: Mat<3, 3> = Mat::splat(0.0);
        for i in 0..3 {
            let mut hp1 = *p;
            let mut hp2 = *p;
            hp1[i] += dx;
            hp2[i] -= dx;
            let g1 = self.calc_gradient(&hp1);
            let g2 = self.calc_gradient(&hp2);
            for j in 0..3 {
                hesse[(i, j)] = (g1[j] - g2[j]) / (2. * dx);
            }
        }
        hesse
    }
    /// `HesseNorm`
    fn hesse_norm(&self) -> f64;
    /// `HesseNormLoc`
    fn hesse_norm_loc(&self, _p: &Point3, _rad: f64) -> f64 {
        self.hesse_norm()
    }
    /// `MaxCurvature`
    fn max_curvature(&self) -> f64 {
        0.5 * self.hesse_norm()
    }
    /// `MaxCurvatureLoc`
    fn max_curvature_loc(&self, _p: &Point3, _rad: f64) -> f64 {
        self.max_curvature()
    }
    /// A point on the surface (`GetSurfacePoint`).
    fn surface_point(&self) -> Point3;

    /// The unit normal (`GetNormalVector`).
    fn normal_vector(&self, p: &Point3) -> Vec3 {
        let mut n = self.calc_gradient(p);
        n.normalize();
        n
    }

    /// Is `p` on the surface within `eps`? (`PointOnSurface`)
    fn point_on_surface(&self, p: &Point3, eps: f64) -> bool {
        self.calc_function_value(p).abs() < eps
    }

    /// A triangulation of the surface (within `bbox`) for visualization,
    /// `facets` controlling its fineness (`GetTriangleApproximation`);
    /// none by default.
    fn triangle_approximation(
        &self,
        _tas: &mut crate::triapprox::TriangleApproximation,
        _bbox: &netgen_gprim::bbox::BBox<3>,
        _facets: f64,
    ) {
    }

    /// Projects by up to 10 Newton steps (`Project`).
    fn project(&self, p: &mut Point3) {
        for _ in 0..10 {
            let val = self.calc_function_value(p);
            if val.abs() < 1e-12 {
                return;
            }
            let n = self.calc_gradient(p);
            *p -= (val / n.length2()) * n;
        }
    }

    /// Projects along `direction` (`SkewProject`).
    fn skew_project(&self, p: &mut Point3, direction: &Vec3) {
        let startp = *p;
        let mut t_old: f64 = 0.0;
        let mut t_new = 1.0;
        let mut i = 0;
        while (t_old - t_new).abs() > 1e-20 && i < 15 {
            t_old = t_new;
            let grad = self.calc_gradient(p);
            t_new = t_old - self.calc_function_value(p) / (grad * *direction);
            *p = startp + t_new * *direction;
            i += 1;
        }
    }

    /// Is `s2` the same surface (with `inv` telling whether it is
    /// inverted)? (`IsIdentic`)
    fn is_identic(&self, _s2: &dyn Surface, _inv: &mut bool, _eps: f64) -> bool {
        false
    }

    /// `DefineTangentialPlane`
    fn define_tangential_plane(&self, tp: &mut TangentPlane, ap1: &Point3, ap2: &Point3) {
        tp.p1 = *ap1;
        tp.p2 = *ap2;
        tp.ez = self.normal_vector(&tp.p1);
        tp.ex = tp.p2 - tp.p1;
        tp.ex -= (tp.ex * tp.ez) * tp.ez;
        tp.ex.normalize();
        tp.ey = tp.ez.cross(&tp.ex);
    }

    /// Chart coordinates and zone (`ToPlane`).
    fn to_plane(&self, tp: &TangentPlane, p3d: &Point3, h: f64) -> (Point2, i32) {
        let n = self.normal_vector(p3d);
        if n * tp.ez < 0.0 {
            return (Point2::new(1e8, 1e9), -1);
        }
        let p1p = *p3d - tp.p1;
        (Point2::new((p1p * tp.ex) / h, (p1p * tp.ey) / h), 0)
    }

    /// The surface point of chart coordinates (`FromPlane`).
    #[allow(clippy::wrong_self_convention)]
    fn from_plane(&self, tp: &TangentPlane, pplane: &Point2, h: f64) -> Point3 {
        let mut p3d = tp.p1 + (h * pplane[0]) * tp.ex + (h * pplane[1]) * tp.ey;
        self.project(&mut p3d);
        p3d
    }

    /// The mesh size by curvature (`LocH`).
    fn loc_h(&self, p: &Point3, x: f64, c: f64, mparam: &MeshingParameters, hmax: f64) -> f64 {
        let mut kappa = self.max_curvature_loc(p, x * hmax);
        kappa *= c * mparam.curvaturesafety;
        let mut hret = if hmax * kappa < 1.0 { hmax } else { 1.0 / kappa };
        let maxh = self.data().maxh;
        if maxh < hret {
            hret = maxh;
        }
        hret
    }

    /// Shrinks to what matters in `box` (`Reduce`).
    fn reduce(&mut self, _box: &BoxSphere<3>) {}
    /// Undoes [`Surface::reduce`] (`UnReduce`).
    fn unreduce(&mut self) {}
}

/// The data every primitive carries (`Primitive`'s members).
#[derive(Clone, Debug, PartialEq)]
pub struct PrimitiveData {
    /// Geometry surface numbers of the primitive's surfaces.
    pub surfaceids: Vec<i32>,
    /// Whether each surface is active.
    pub surfaceactive: Vec<i32>,
}

impl Default for PrimitiveData {
    fn default() -> Self {
        Self { surfaceids: vec![0], surfaceactive: vec![1] }
    }
}

/// A half-space primitive (`Primitive`).
pub trait Primitive: Any {
    /// The common data.
    fn pdata(&self) -> &PrimitiveData;
    /// The common data, mutable.
    fn pdata_mut(&mut self) -> &mut PrimitiveData;
    /// For downcasts.
    fn as_any_prim(&self) -> &dyn Any;

    /// `BoxInSolid`
    fn box_in_solid(&self, b: &BoxSphere<3>) -> InSolid;
    /// `PointInSolid`
    fn point_in_solid(&self, p: &Point3, eps: f64) -> InSolid;
    /// `VecInSolid`
    fn vec_in_solid(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid;
    /// `VecInSolid2`
    fn vec_in_solid2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        let hp = *p + 1e-3 * *v1 + 1e-5 * *v2;
        self.point_in_solid(&hp, eps)
    }
    /// `VecInSolid3`
    fn vec_in_solid3(&self, p: &Point3, v1: &Vec3, _v2: &Vec3, eps: f64) -> InSolid {
        self.vec_in_solid(p, v1, eps)
    }
    /// `VecInSolid4`
    fn vec_in_solid4(&self, p: &Point3, v: &Vec3, _v2: &Vec3, m: &Vec3, eps: f64) -> InSolid {
        self.vec_in_solid2(p, v, m, eps)
    }

    /// Number of surfaces (`GetNSurfaces`).
    fn n_surfaces(&self) -> usize;
    /// Surface `i` (`GetSurface`).
    fn surface(&self, i: usize) -> &dyn Surface;
    /// Surface `i`, mutable.
    fn surface_mut(&mut self, i: usize) -> &mut dyn Surface;
    /// Whether surface `i` is inverted (`SurfaceInverted`).
    fn surface_inverted(&self, _i: usize) -> bool {
        false
    }

    /// The surfaces through `p` (`GetTangentialSurfaceIndices`).
    fn tangential_surface_indices(&self, p: &Point3, surfind: &mut Vec<i32>, eps: f64) {
        for j in 0..self.n_surfaces() {
            if self.surface(j).calc_function_value(p).abs() < eps {
                let id = self.pdata().surfaceids[j];
                if !surfind.contains(&id) {
                    surfind.push(id);
                }
            }
        }
    }

    /// The surfaces through `p` tangential to `v1` and `v2`
    /// (`GetTangentialVecSurfaceIndices2`).
    fn tangential_vec_surface_indices2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, surfind: &mut Vec<i32>, eps: f64) {
        for j in 0..self.n_surfaces() {
            let s = self.surface(j);
            if s.calc_function_value(p).abs() < eps {
                let grad = s.calc_gradient(p);
                if (grad * *v1) * (grad * *v1) < 1e-6 * v1.length2() * grad.length2()
                    && (grad * *v2) * (grad * *v2) < 1e-6 * v2.length2() * grad.length2()
                {
                    let id = self.pdata().surfaceids[j];
                    if !surfind.contains(&id) {
                        surfind.push(id);
                    }
                }
            }
        }
    }

    /// Points the primitive itself knows to be special
    /// (`CalcSpecialPoints`).
    fn calc_special_points(&self, _pts: &mut Vec<Point3>) {}
    /// `AnalyzeSpecialPoint`
    fn analyze_special_point(&self, _p: &Point3, _pts: &mut Vec<Point3>) {}
    /// `SpecialPointTangentialVector`
    fn special_point_tangential_vector(&self, _p: &Point3, _s1: i32, _s2: i32) -> Vec3 {
        Vec3::default()
    }

    /// `Reduce`
    fn reduce_prim(&mut self, _box: &BoxSphere<3>) {}
    /// `UnReduce`
    fn unreduce_prim(&mut self) {}

    /// Applies `trans` (`Transform`).
    ///
    /// # Panics
    ///
    /// For primitives that cannot be transformed.
    fn transform(&mut self, _trans: &netgen_gprim::Transformation<3>) {
        panic!("Primitive::Transform not implemented");
    }

    /// A copy (`Copy`).
    ///
    /// # Panics
    ///
    /// For primitives that cannot be copied.
    fn copy_prim(&self) -> Box<dyn Primitive> {
        panic!("Primitive::Copy not implemented");
    }
}

/// `PointInSolid` of a one-surface primitive: the sign of the function.
pub fn one_surface_point_in_solid(s: &dyn Surface, p: &Point3, eps: f64) -> InSolid {
    let hv1 = s.calc_function_value(p);
    if hv1 <= -eps {
        return InSolid::Inside;
    }
    if hv1 >= eps {
        return InSolid::Outside;
    }
    InSolid::Intersect
}

fn sign_test(v: f64, eps: f64) -> Option<InSolid> {
    if v <= -eps {
        Some(InSolid::Inside)
    } else if v >= eps {
        Some(InSolid::Outside)
    } else {
        None
    }
}

/// `VecInSolid` of a one-surface primitive.
pub fn one_surface_vec_in_solid(s: &dyn Surface, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
    if let Some(r) = sign_test(s.calc_function_value(p), eps) {
        return r;
    }
    let hv = s.calc_gradient(p);
    sign_test(*v * hv, eps).unwrap_or(InSolid::Intersect)
}

/// `VecInSolid2` of a one-surface primitive.
pub fn one_surface_vec_in_solid2(s: &dyn Surface, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
    if let Some(r) = sign_test(s.calc_function_value(p), eps) {
        return r;
    }
    let hv = s.calc_gradient(p);
    if let Some(r) = sign_test(*v1 * hv, eps) {
        return r;
    }
    sign_test(*v2 * hv, eps).unwrap_or(InSolid::Intersect)
}

/// `VecInSolid3` of a one-surface primitive.
pub fn one_surface_vec_in_solid3(s: &dyn Surface, p: &Point3, v: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
    if let Some(r) = sign_test(s.calc_function_value(p), eps) {
        return r;
    }
    let grad = s.calc_gradient(p);
    if let Some(r) = sign_test(*v * grad, eps) {
        return r;
    }
    let hesse = s.calc_hesse(p);
    let hv2 = *v2 * grad + *v * (hesse * *v);
    sign_test(hv2, eps).unwrap_or(InSolid::Intersect)
}

/// `VecInSolid4` of a one-surface primitive.
pub fn one_surface_vec_in_solid4(s: &dyn Surface, p: &Point3, v: &Vec3, v2: &Vec3, m: &Vec3, eps: f64) -> InSolid {
    if let Some(r) = sign_test(s.calc_function_value(p), eps) {
        return r;
    }
    let grad = s.calc_gradient(p);
    if let Some(r) = sign_test(*v * grad, eps) {
        return r;
    }
    let hesse = s.calc_hesse(p);
    let hv2 = *v2 * grad + *v * (hesse * *v);
    if let Some(r) = sign_test(hv2, eps) {
        return r;
    }
    sign_test(*m * grad, eps).unwrap_or(InSolid::Intersect)
}

/// Implements [`Primitive`] for a one-surface primitive type whose
/// surface is itself (`OneSurfacePrimitive`), with `box_in_solid` from the
/// type's inherent method.
#[macro_export]
macro_rules! one_surface_primitive {
    ($t:ty) => {
        impl $crate::surface::Primitive for $t {
            fn pdata(&self) -> &$crate::surface::PrimitiveData {
                &self.pd
            }
            fn pdata_mut(&mut self) -> &mut $crate::surface::PrimitiveData {
                &mut self.pd
            }
            fn as_any_prim(&self) -> &dyn std::any::Any {
                self
            }
            fn box_in_solid(&self, b: &netgen_gprim::BoxSphere<3>) -> $crate::surface::InSolid {
                <$t>::box_in_solid_impl(self, b)
            }
            fn point_in_solid(&self, p: &netgen_gprim::Point3, eps: f64) -> $crate::surface::InSolid {
                $crate::surface::one_surface_point_in_solid(self, p, eps)
            }
            fn vec_in_solid(
                &self,
                p: &netgen_gprim::Point3,
                v: &netgen_gprim::Vec3,
                eps: f64,
            ) -> $crate::surface::InSolid {
                $crate::surface::one_surface_vec_in_solid(self, p, v, eps)
            }
            fn vec_in_solid2(
                &self,
                p: &netgen_gprim::Point3,
                v1: &netgen_gprim::Vec3,
                v2: &netgen_gprim::Vec3,
                eps: f64,
            ) -> $crate::surface::InSolid {
                $crate::surface::one_surface_vec_in_solid2(self, p, v1, v2, eps)
            }
            fn vec_in_solid3(
                &self,
                p: &netgen_gprim::Point3,
                v: &netgen_gprim::Vec3,
                v2: &netgen_gprim::Vec3,
                eps: f64,
            ) -> $crate::surface::InSolid {
                $crate::surface::one_surface_vec_in_solid3(self, p, v, v2, eps)
            }
            fn vec_in_solid4(
                &self,
                p: &netgen_gprim::Point3,
                v: &netgen_gprim::Vec3,
                v2: &netgen_gprim::Vec3,
                m: &netgen_gprim::Vec3,
                eps: f64,
            ) -> $crate::surface::InSolid {
                $crate::surface::one_surface_vec_in_solid4(self, p, v, v2, m, eps)
            }
            fn n_surfaces(&self) -> usize {
                1
            }
            fn surface(&self, _i: usize) -> &dyn $crate::surface::Surface {
                self
            }
            fn surface_mut(&mut self, _i: usize) -> &mut dyn $crate::surface::Surface {
                self
            }
            fn transform(&mut self, trans: &netgen_gprim::Transformation<3>) {
                <$t>::transform_impl(self, trans)
            }
            fn copy_prim(&self) -> Box<dyn $crate::surface::Primitive> {
                Box::new(self.clone())
            }
        }
    };
}

/// Projects `hp` onto the intersection of two surfaces by Newton steps on
/// both functions (`ProjectToEdge`).
pub fn project_to_edge(f1: &dyn Surface, f2: &dyn Surface, hp: &mut Point3) {
    let mut i = 10;
    while i > 0 {
        i -= 1;
        let rs = [f1.calc_function_value(hp), f2.calc_function_value(hp)];
        let a1 = f1.calc_gradient(hp);
        let a2 = f2.calc_gradient(hp);
        let alpha = (a1 * a2).abs() / (a1.length2() * a2.length2()).sqrt();
        if (1. - alpha).abs() < 1e-6 {
            if rs[0].abs() >= rs[1].abs() {
                f1.project(hp);
            } else {
                f2.project(hp);
            }
        } else {
            let mut a: Mat<2, 2> = Mat::splat(0.0);
            a[(0, 0)] = a1 * a1;
            a[(0, 1)] = a1 * a2;
            a[(1, 0)] = a1 * a2;
            a[(1, 1)] = a2 * a2;
            let lam = a.solve(&netgen_gprim::Vec2::from(rs));
            *hp -= lam[0] * a1 + lam[1] * a2;
        }
        if rs[0] * rs[0] + rs[1] * rs[1] < 1e-24 && i > 1 {
            i = 1;
        }
    }
}
