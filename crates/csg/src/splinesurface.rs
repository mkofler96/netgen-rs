//! Spline surfaces (`splinesurface.cpp`): a patch of a one-surface base
//! primitive bounded by lines and quadratic splines on it, for co-dimension
//! 2 integrals; added to a geometry by [`CsGeometry::add_spline_surface`]
//! (upstream's Python `CSGeometry.AddSplineSurface`).

use std::any::Any;

use netgen_gprim::spline3d::SplineSeg3dEnum;
use netgen_gprim::{BoxSphere, Mat, Point3, Vec3};

use crate::algprim::{EllipticCylinder, Plane};
use crate::csgeom::CsGeometry;
use crate::solid::{Solid, SolidOp};
use crate::surface::{InSolid, Primitive, PrimitiveData, Surface, SurfaceData};

/// A point of a spline surface's boundary (`GeomPoint<3>`).
#[derive(Clone, Copy, Debug)]
pub struct SplineSurfacePoint {
    /// The point, projected onto the base surface.
    pub p: Point3,
    /// Refinement factor (`refatpoint`).
    pub refatpoint: f64,
    /// hp refinement flag.
    pub hpref: bool,
}

/// A spline surface (`SplineSurface`): its surface functions are the base
/// primitive's.
pub struct SplineSurface {
    sd: SurfaceData,
    pd: PrimitiveData,
    base: Box<dyn Primitive>,
    cuts: Vec<Box<dyn Primitive>>,
    geompoints: Vec<SplineSurfacePoint>,
    splines: Vec<SplineSeg3dEnum>,
    bcnames: Vec<String>,
    maxh: Vec<f64>,
    /// the cutting surfaces' class names and coefficients, once created
    all_cuts: Vec<(&'static str, Vec<f64>)>,
}

impl std::fmt::Debug for SplineSurface {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SplineSurface").field("geompoints", &self.geompoints).field("bcnames", &self.bcnames).finish()
    }
}

impl SplineSurface {
    /// `SplineSurface (base, cuts)`: `base` and `cuts` are one-surface
    /// primitives (the cuts are copied into the geometry with the patch).
    pub fn new(base: Box<dyn Primitive>, cuts: Vec<Box<dyn Primitive>>) -> Self {
        Self {
            sd: SurfaceData::default(),
            pd: PrimitiveData::default(),
            base,
            cuts,
            geompoints: Vec::new(),
            splines: Vec::new(),
            bcnames: Vec::new(),
            maxh: Vec::new(),
            all_cuts: Vec::new(),
        }
    }

    fn base_surface(&self) -> &dyn Surface {
        self.base.surface(0)
    }

    /// `AppendPoint`: the point projected onto the base; returns its
    /// number (like the Python `AddPoint`).
    pub fn append_point(&mut self, p: Point3, reffac: f64, hpref: bool) -> usize {
        let mut pp = p;
        self.project(&mut pp);
        self.geompoints.push(SplineSurfacePoint { p: pp, refatpoint: reffac, hpref });
        self.geompoints.len() - 1
    }

    /// `AppendSegment`; `maxh <= 0` for none.
    pub fn append_segment(&mut self, spline: SplineSeg3dEnum, bcname: &str, maxh: f64) {
        self.splines.push(spline);
        self.bcnames.push(bcname.to_owned());
        self.maxh.push(maxh);
    }

    /// A line between points `i1` and `i2` (the Python `AddSegment`).
    pub fn add_line(&mut self, i1: usize, i2: usize, bcname: &str, maxh: f64) {
        let (p1, p2) = (self.geompoints[i1].p, self.geompoints[i2].p);
        self.append_segment(SplineSeg3dEnum::Line { p1, p2 }, bcname, maxh);
    }

    /// A quadratic spline through points `i1`, `i2` (control) and `i3`.
    pub fn add_spline3(&mut self, i1: usize, i2: usize, i3: usize, bcname: &str, maxh: f64) {
        let seg = netgen_gprim::spline3d::SplineSeg3d::new(
            self.geompoints[i1].p,
            self.geompoints[i2].p,
            self.geompoints[i3].p,
        );
        self.append_segment(SplineSeg3dEnum::Spline3(seg), bcname, maxh);
    }

    /// The points.
    pub fn points(&self) -> &[SplineSurfacePoint] {
        &self.geompoints
    }

    /// The boundary curves.
    pub fn splines(&self) -> &[SplineSeg3dEnum] {
        &self.splines
    }

    /// `GetBCNameOf`: the name of the boundary curve from `p1` to `p2`
    /// (either way), `"default"` if none.
    pub fn bcname_of(&self, p1: &Point3, p2: &Point3) -> String {
        for (i, sp) in self.splines.iter().enumerate() {
            let mut pp1 = sp.point(0.0);
            self.project(&mut pp1);
            let mut pp2 = sp.point(1.0);
            self.project(&mut pp2);
            let eps = (*p1 - *p2).length() * 1e-4;
            if ((pp1 - *p1).length() < eps && (pp2 - *p2).length() < eps)
                || ((pp1 - *p2).length() < eps && (pp2 - *p1).length() < eps)
            {
                return self.bcnames[i].clone();
            }
        }
        "default".into()
    }

    /// `CreateCuttingSurfaces`: copies of the given cuts, then a plane
    /// through each line (normal to the base) and an elliptic cylinder
    /// through each spline.
    ///
    /// # Panics
    ///
    /// For other curve types (upstream throws).
    pub fn create_cutting_surfaces(&mut self) -> Vec<Box<dyn Primitive>> {
        let mut cuttings: Vec<Box<dyn Primitive>> = self.cuts.iter().map(|c| c.copy_prim()).collect();
        for i in 0..self.splines.len() {
            match &self.splines[i] {
                SplineSeg3dEnum::Line { .. } => {
                    let mut p1 = self.splines[i].point(0.0);
                    self.project(&mut p1);
                    let mut p2 = self.splines[i].point(1.0);
                    self.project(&mut p2);
                    let vec = p2.to_vector() - p1.to_vector();
                    let n = -vec.cross(&self.base_surface().normal_vector(&p1));
                    let mut plane = Plane::new(p1, n);
                    if self.maxh[i] > 0.0 {
                        plane.data_mut().maxh = self.maxh[i];
                    }
                    cuttings.push(Box::new(plane));
                }
                SplineSeg3dEnum::Spline3(s) => {
                    let mut p1 = s.p1;
                    self.project(&mut p1);
                    let mut p2 = s.p2;
                    self.project(&mut p2);
                    let mut p3 = s.p3;
                    self.project(&mut p3);
                    let v1 = p2 - p1;
                    let v2 = p2 - p3;
                    let mid = p1 - v2;
                    let mut cyl = EllipticCylinder::new(mid, v1, v2);
                    if self.maxh[i] > 0.0 {
                        cyl.data_mut().maxh = self.maxh[i];
                    }
                    cuttings.push(Box::new(cyl));
                }
            }
        }
        self.all_cuts = cuttings.iter().map(|c| c.surface(0).primitive_data().expect("one-surface cut")).collect();
        cuttings
    }

    /// The base primitive's class name and coefficients and those of the
    /// cuts, as `SaveToMeshFile` writes them.
    pub(crate) fn mesh_file_data(&self) -> Vec<(&'static str, Vec<f64>)> {
        let mut v = vec![self.base_surface().primitive_data().expect("one-surface base")];
        v.extend(self.all_cuts.iter().cloned());
        v
    }
}

impl Surface for SplineSurface {
    fn data(&self) -> &SurfaceData {
        &self.sd
    }
    fn data_mut(&mut self) -> &mut SurfaceData {
        &mut self.sd
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn calc_function_value(&self, p: &Point3) -> f64 {
        self.base_surface().calc_function_value(p)
    }
    fn calc_gradient(&self, p: &Point3) -> Vec3 {
        self.base_surface().calc_gradient(p)
    }
    fn hesse_norm(&self) -> f64 {
        self.base_surface().hesse_norm()
    }
    fn surface_point(&self) -> Point3 {
        self.base_surface().surface_point()
    }
    fn project(&self, p: &mut Point3) {
        self.base_surface().project(p);
    }
    fn calc_hesse(&self, p: &Point3) -> Mat<3, 3> {
        // upstream's default: central differences of the (base) gradient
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
}

impl Primitive for SplineSurface {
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
        self.base.box_in_solid(b)
    }
    fn point_in_solid(&self, p: &Point3, eps: f64) -> InSolid {
        crate::surface::one_surface_point_in_solid(self, p, eps)
    }
    fn vec_in_solid(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        crate::surface::one_surface_vec_in_solid(self, p, v, eps)
    }
    fn vec_in_solid2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        crate::surface::one_surface_vec_in_solid2(self, p, v1, v2, eps)
    }
    fn vec_in_solid3(&self, p: &Point3, v: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        crate::surface::one_surface_vec_in_solid3(self, p, v, v2, eps)
    }
    fn vec_in_solid4(&self, p: &Point3, v: &Vec3, v2: &Vec3, m: &Vec3, eps: f64) -> InSolid {
        crate::surface::one_surface_vec_in_solid4(self, p, v, v2, m, eps)
    }
    fn n_surfaces(&self) -> usize {
        1
    }
    fn surface(&self, _i: usize) -> &dyn Surface {
        self
    }
    fn surface_mut(&mut self, _i: usize) -> &mut dyn Surface {
        self
    }
    fn calc_special_points(&self, pts: &mut Vec<Point3>) {
        self.base.calc_special_points(pts);
    }
}

impl CsGeometry {
    /// Adds a spline surface patch as a top level object (upstream's
    /// Python `AddSplineSurface`): the patch and its cutting surfaces become
    /// primitives, their intersection the object's solid, with the base's
    /// boundary condition and mesh size, and the curves' start points
    /// become user points. Returns the top level object's number.
    pub fn add_spline_surface(&mut self, mut surf: SplineSurface) -> usize {
        let cuttings = surf.create_cutting_surfaces();
        let base = surf.base_surface().data().clone();
        let start_points: Vec<Point3> = surf.splines.iter().map(|s| s.point(0.0)).collect();
        let pi = self.add_primitive(Box::new(surf));
        let surfnr = self.prims[pi].pdata().surfaceids[0] as usize;
        let mut sol = Solid::term(&self.prims, pi);
        for cut in cuttings {
            let ci = self.add_primitive(cut);
            sol = Solid::new(SolidOp::Section(sol, Solid::term(&self.prims, ci)));
        }
        let tlonr = self.set_top_level_object(sol, Some(surfnr));
        let tlo = &mut self.toplevelobjects[tlonr];
        tlo.bc = base.bcprop;
        tlo.bcname = base.bcname;
        tlo.maxh = base.maxh;
        for p in start_points {
            self.add_user_point(p, 0.0);
        }
        tlonr
    }
}
