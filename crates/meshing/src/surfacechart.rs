//! Surface meshing charts of parametrized faces (`OCCSurface` and
//! `Meshing2OCCSurfaces` of `libsrc/occ/occmeshsurf.cpp`), over any
//! [`ParametricSurface`] instead of OpenCascade's `Geom_Surface`.
//!
//! In parameter space ([`ProjectType::ParameterSpace`]) the chart is the
//! face's (u, v) plane, mapped affinely so that the base line lies on the
//! x-axis and the surface's first fundamental form is the identity at its
//! start point: the advancing front works in parameters, and new points
//! land on the surface exactly. In plane space ([`ProjectType::PlaneSpace`])
//! it is the tangent plane at the base line, with projection back onto the
//! surface, like the base class but with the surface's own normals.

use netgen_gprim::{Inverse, Mat, Point2, Point3, Vec2, Vec3};
use netgen_mesh::PointGeomInfo;

use crate::adfront2::MultiPointGeomInfo;
use crate::meshing2::{ChartError, Meshing2Chart};

/// A parametrized face, as the OCC charts use it.
pub trait ParametricSurface {
    /// The point at (u, v) (`Value`).
    fn value(&self, u: f64, v: f64) -> Point3;
    /// The point and first derivatives at (u, v) (`D1`).
    fn d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3);
    /// The unit normal at the parameters of `gi`, with the face's
    /// orientation, defined also at degenerate points
    /// (`OCCSurface::GetNormalVector`).
    fn normal(&self, gi: &PointGeomInfo) -> Vec3;
    /// Moves `p` onto the surface, starting from the parameters in `gi`
    /// and setting them (`OCCSurface::Project`; OpenCascade's
    /// `NextValueOfUV` upstream).
    fn project(&self, p: &mut Point3, gi: &mut PointGeomInfo);
    /// The face's parameter box `[umin, umax, vmin, vmax]`
    /// (`ShapeAnalysis::GetFaceUVBounds`).
    fn uv_bounds(&self) -> [f64; 4];
}

/// How a face is mapped to the plane (`PARAMETERSPACE` / `PLANESPACE`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProjectType {
    /// The face's parameters, affinely normalized.
    ParameterSpace,
    /// The tangent plane at the base line.
    PlaneSpace,
}

/// The chart of a parametrized face (`OCCSurface` used by
/// `Meshing2OCCSurfaces`).
pub struct SurfaceChart<'a> {
    surf: &'a dyn ParametricSurface,
    projecttype: ProjectType,
    p1: Point3,
    ex: Vec3,
    ey: Vec3,
    ez: Vec3,
    nmid: Vec3,
    psp1: Point2,
    amat: Mat<2, 2>,
    amatinv: Mat<2, 2>,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    /// Normals already evaluated, by the bits of their geometry
    /// information: the front transforms the same points again and again.
    normals: std::cell::RefCell<netgen_gprim::fxhash::FxHashMap<(i32, u64, u64), Vec3>>,
}

impl<'a> SurfaceChart<'a> {
    /// The chart of `surf` (`OCCSurface(face, projecttype)`): the face's
    /// parameter box enlarged by a percent on each side.
    pub fn new(surf: &'a dyn ParametricSurface, projecttype: ProjectType) -> Self {
        let [mut umin, mut umax, mut vmin, mut vmax] = surf.uv_bounds();
        umin -= (umax - umin).abs() / 100.0;
        vmin -= (vmax - vmin).abs() / 100.0;
        // upstream enlarges the upper bounds by the already enlarged width
        umax += (umax - umin).abs() / 100.0;
        vmax += (vmax - vmin).abs() / 100.0;
        Self {
            surf,
            projecttype,
            p1: Point3::default(),
            ex: Vec3::splat(0.0),
            ey: Vec3::splat(0.0),
            ez: Vec3::splat(0.0),
            nmid: Vec3::splat(0.0),
            psp1: Point2::default(),
            amat: Mat::splat(0.0),
            amatinv: Mat::splat(0.0),
            umin,
            umax,
            vmin,
            vmax,
            normals: std::cell::RefCell::new(netgen_gprim::fxhash::FxHashMap::default()),
        }
    }

    /// The surface normal at `gi`, evaluated once per parameter pair.
    fn normal_at(&self, gi: &PointGeomInfo) -> Vec3 {
        let key = (gi.trignum, gi.u.to_bits(), gi.v.to_bits());
        if let Some(n) = self.normals.borrow().get(&key) {
            return *n;
        }
        let n = self.surf.normal(gi);
        self.normals.borrow_mut().insert(key, n);
        n
    }

    /// The projection type (`GetProjectionType`).
    pub fn projection_type(&self) -> ProjectType {
        self.projecttype
    }
}

impl Meshing2Chart for SurfaceChart<'_> {
    /// `OCCSurface::DefineTangentialPlane`.
    fn define_transformation(
        &mut self,
        ap1: Point3,
        ap2: Point3,
        geominfo1: &PointGeomInfo,
        geominfo2: &PointGeomInfo,
    ) -> Result<(), ChartError> {
        match self.projecttype {
            ProjectType::PlaneSpace => {
                self.p1 = ap1;
                self.ez = self.surf.normal(geominfo1);
                self.ex = ap2 - ap1;
                self.ex -= (self.ex * self.ez) * self.ez;
                self.ex.normalize();
                self.ey = self.ez.cross(&self.ex);
                let n2 = self.surf.normal(geominfo2);
                self.nmid = 0.5 * (n2 + self.ez);
                self.ez = self.nmid;
                self.ez.normalize();
                self.ex = (ap2 - ap1).normalized();
                self.ez -= (self.ez * self.ex) * self.ex;
                self.ez.normalize();
                self.ey = self.ez.cross(&self.ex);
                self.nmid = self.ez;
            }
            ProjectType::ParameterSpace => {
                let out =
                    |gi: &PointGeomInfo| gi.u < self.umin || gi.u > self.umax || gi.v < self.vmin || gi.v > self.vmax;
                if out(geominfo1) || out(geominfo2) {
                    return Err(ChartError);
                }
                self.p1 = ap1;
                self.psp1 = Point2::new(geominfo1.u, geominfo1.v);
                let psp2 = Point2::new(geominfo2.u, geominfo2.v);
                let mut n = self.surf.normal(geominfo1);
                let (_, mut du, mut dv) = self.surf.d1(geominfo1.u, geominfo1.v);
                let degenerate = |a: &Vec3, b: &Vec3| {
                    let (am, bm) = (a.length(), b.length());
                    am.min(bm) < 1e-6 * am.max(bm)
                };
                let (_, du2, dv2) = self.surf.d1(geominfo2.u, geominfo2.v);
                if degenerate(&du, &dv) {
                    if degenerate(&du2, &dv2) {
                        return Err(ChartError);
                    }
                    // the first end at a pole or apex: the other end's
                    // derivatives (upstream's give a near-singular chart)
                    du = du2;
                    dv = dv2;
                    n = du.cross(&dv).normalized();
                }
                let mut d1: Mat<3, 2> = Mat::splat(0.0);
                for i in 0..3 {
                    d1[(i, 0)] = du[i];
                    d1[(i, 1)] = dv[i];
                }
                let d1t = d1.transpose();
                let d1td1 = d1t * d1;
                if d1td1.det() == 0.0 {
                    return Err(ChartError);
                }
                let ddtinv = d1td1.inverse();
                let y1 = (ap2 - ap1).normalized();
                let y2 = n.cross(&y1).normalized();
                let mut y: Mat<3, 2> = Mat::splat(0.0);
                for i in 0..3 {
                    y[(i, 0)] = y1[i];
                    y[(i, 1)] = y2[i];
                }
                let mut a = ddtinv * d1t * y;
                if a.det() == 0.0 {
                    return Err(ChartError);
                }
                let mut ainv = a.inverse();
                let temp: Vec2 = ainv * (psp2 - self.psp1);
                let r = temp.length();
                let mut rm: Mat<2, 2> = Mat::splat(0.0);
                rm[(0, 0)] = temp[0] / r;
                rm[(1, 0)] = temp[1] / r;
                rm[(0, 1)] = -rm[(1, 0)];
                rm[(1, 1)] = rm[(0, 0)];
                a = a * rm;
                ainv = rm.transpose() * ainv;
                self.amat = a;
                self.amatinv = ainv;
            }
        }
        Ok(())
    }

    /// `OCCSurface::ToPlane` with the first geometry information.
    fn transform_to_plain(&self, p3d: &Point3, geominfo: &MultiPointGeomInfo, h: f64) -> (Point2, i32) {
        let gi = geominfo.0.first().copied().unwrap_or_default();
        match self.projecttype {
            ProjectType::PlaneSpace => {
                let n = self.normal_at(&gi);
                let p1p: Vec3 = *p3d - self.p1;
                let pp = Point2::new((p1p * self.ex) / h, (p1p * self.ey) / h);
                (pp, if n * self.nmid < 0.0 { -1 } else { 0 })
            }
            ProjectType::ParameterSpace => {
                let pp = Point2::new(gi.u, gi.v);
                let v = (1.0 / h) * (self.amatinv * (pp - self.psp1));
                (Point2::new(v[0], v[1]), 0)
            }
        }
    }

    /// `OCCSurface::FromPlane`.
    fn transform_from_plain(&self, pplane: &Point2, gi: &mut PointGeomInfo, h: f64) -> Point3 {
        match self.projecttype {
            ProjectType::PlaneSpace => {
                let mut p3d = self.p1 + (h * pplane[0]) * self.ex + (h * pplane[1]) * self.ey;
                self.surf.project(&mut p3d, gi);
                p3d
            }
            ProjectType::ParameterSpace => {
                let pspnew = self.psp1 + h * (self.amat * Vec2::new(pplane[0], pplane[1]));
                gi.u = pspnew[0];
                gi.v = pspnew[1];
                gi.trignum = 1;
                self.surf.value(gi.u, gi.v)
            }
        }
    }
}
