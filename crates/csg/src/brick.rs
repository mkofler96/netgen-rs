//! Bricks (`brick.hpp` / `brick.cpp`): parallelepipeds bounded by six
//! planes, and axis-parallel `OrthoBrick`s.

use std::any::Any;

use netgen_gprim::{BoxSphere, Point3, Transformation, Vec3};

use crate::algprim::Plane;
use crate::surface::{InSolid, Primitive, PrimitiveData, Surface};

/// A parallelepiped spanned at `p1` by the edges to `p2`, `p3`, `p4`
/// (`Brick`); with `ortho`, an axis-parallel box (`OrthoBrick`).
#[derive(Clone, Debug)]
pub struct Brick {
    pd: PrimitiveData,
    p1: Point3,
    p2: Point3,
    p3: Point3,
    p4: Point3,
    faces: Vec<Plane>,
    ortho: Option<(Point3, Point3)>,
}

impl Brick {
    /// `Brick (ap1, ap2, ap3, ap4)`
    pub fn new(p1: Point3, p2: Point3, p3: Point3, p4: Point3) -> Self {
        let mut b = Self {
            pd: PrimitiveData { surfaceids: vec![0; 6], surfaceactive: vec![1; 6] },
            p1,
            p2,
            p3,
            p4,
            faces: (0..6).map(|_| Plane::new(Point3::default(), Vec3::new(0., 0., 1.))).collect(),
            ortho: None,
        };
        b.calc_data();
        b
    }

    /// `OrthoBrick (ap1, ap2)`
    pub fn ortho(ap1: Point3, ap2: Point3) -> Self {
        let mut b = Self::new(
            ap1,
            Point3::new(ap2[0], ap1[1], ap1[2]),
            Point3::new(ap1[0], ap2[1], ap1[2]),
            Point3::new(ap1[0], ap1[1], ap2[2]),
        );
        b.ortho = Some((ap1, ap2));
        b
    }

    fn calc_data(&mut self) {
        let v12 = self.p2 - self.p1;
        let v13 = self.p3 - self.p1;
        let v14 = self.p4 - self.p1;
        let mut pi = [Point3::default(); 8];
        let mut i = 0;
        for i3 in 0..=1 {
            for i2 in 0..=1 {
                for i1 in 0..=1 {
                    pi[i] = self.p1 + f64::from(i1) * v12 + f64::from(i2) * v13 + f64::from(i3) * v14;
                    i += 1;
                }
            }
        }
        const LFACE: [[usize; 4]; 6] =
            [[1, 3, 2, 4], [5, 6, 7, 8], [1, 2, 5, 6], [3, 7, 4, 8], [1, 5, 3, 7], [2, 4, 6, 8]];
        for (k, lf) in LFACE.iter().enumerate() {
            let lp1 = pi[lf[0] - 1];
            let lp2 = pi[lf[1] - 1];
            let lp3 = pi[lf[2] - 1];
            let mut n = (lp2 - lp1).cross(&(lp3 - lp1));
            n.normalize();
            self.faces[k].set_primitive_data(lp1, n);
        }
    }

    fn corners(b: &BoxSphere<3>) -> [Point3; 8] {
        std::array::from_fn(|j| b.bbox().corner(j))
    }

    fn combine(results: impl Iterator<Item = InSolid>) -> InSolid {
        let mut result = InSolid::Inside;
        for hres in results {
            result = if hres == InSolid::Outside || result == InSolid::Outside {
                InSolid::Outside
            } else if hres == InSolid::Intersect || result == InSolid::Intersect {
                InSolid::Intersect
            } else {
                InSolid::Inside
            };
        }
        result
    }
}

impl Primitive for Brick {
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
        if let Some((pmin, pmax)) = self.ortho {
            let (bmin, bmax) = (b.bbox().pmin(), b.bbox().pmax());
            if pmin[0] > bmax[0]
                || pmin[1] > bmax[1]
                || pmin[2] > bmax[2]
                || pmax[0] < bmin[0]
                || pmax[1] < bmin[1]
                || pmax[2] < bmin[2]
            {
                return InSolid::Outside;
            }
            if pmin[0] < bmin[0]
                && pmin[1] < bmin[1]
                && pmin[2] < bmin[2]
                && pmax[0] > bmax[0]
                && pmax[1] > bmax[1]
                && pmax[2] > bmax[2]
            {
                return InSolid::Inside;
            }
            return InSolid::Intersect;
        }
        let p = Self::corners(b);
        let mut inside = true;
        let mut outside = false;
        for f in &self.faces {
            let mut outsidei = true;
            for q in &p {
                let val = f.calc_function_value(q);
                if val > 0.0 {
                    inside = false;
                }
                if val < 0.0 {
                    outsidei = false;
                }
            }
            if outsidei {
                outside = true;
            }
        }
        if outside {
            InSolid::Outside
        } else if inside {
            InSolid::Inside
        } else {
            InSolid::Intersect
        }
    }

    fn point_in_solid(&self, p: &Point3, eps: f64) -> InSolid {
        let mut maxval = self.faces[0].calc_function_value(p);
        for f in &self.faces[1..] {
            let val = f.calc_function_value(p);
            if val > maxval {
                maxval = val;
            }
        }
        if maxval > eps {
            InSolid::Outside
        } else if maxval < -eps {
            InSolid::Inside
        } else {
            InSolid::Intersect
        }
    }

    fn vec_in_solid(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        Self::combine(self.faces.iter().map(|f| f.vec_in_solid(p, v, eps)))
    }
    fn vec_in_solid2(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        Self::combine(self.faces.iter().map(|f| f.vec_in_solid2(p, v1, v2, eps)))
    }
    fn vec_in_solid3(&self, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        Self::combine(self.faces.iter().map(|f| f.vec_in_solid3(p, v1, v2, eps)))
    }
    fn vec_in_solid4(&self, p: &Point3, v: &Vec3, v2: &Vec3, m: &Vec3, eps: f64) -> InSolid {
        Self::combine(self.faces.iter().map(|f| f.vec_in_solid4(p, v, v2, m, eps)))
    }

    fn n_surfaces(&self) -> usize {
        6
    }
    fn surface(&self, i: usize) -> &dyn Surface {
        &self.faces[i]
    }
    fn surface_mut(&mut self, i: usize) -> &mut dyn Surface {
        &mut self.faces[i]
    }

    fn reduce_prim(&mut self, b: &BoxSphere<3>) {
        if let Some((pmin, pmax)) = self.ortho {
            let (bmin, bmax) = (b.bbox().pmin(), b.bbox().pmax());
            let act = |k: usize, v: f64| i32::from(bmin[k] < v && v < bmax[k]);
            self.pd.surfaceactive = vec![
                act(2, pmin[2]),
                act(2, pmax[2]),
                act(1, pmin[1]),
                act(1, pmax[1]),
                act(0, pmin[0]),
                act(0, pmax[0]),
            ];
            return;
        }
        let p = Self::corners(b);
        for i in 0..6 {
            let (mut hasout, mut hasin) = (false, false);
            for q in &p {
                let val = self.faces[i].calc_function_value(q);
                if val > 0.0 {
                    hasout = true;
                } else if val < 0.0 {
                    hasin = true;
                }
                if hasout && hasin {
                    break;
                }
            }
            self.pd.surfaceactive[i] = i32::from(hasout && hasin);
        }
    }
    fn unreduce_prim(&mut self) {
        self.pd.surfaceactive.fill(1);
    }

    fn transform(&mut self, trans: &Transformation<3>) {
        self.p1 = trans.apply(&self.p1);
        self.p2 = trans.apply(&self.p2);
        self.p3 = trans.apply(&self.p3);
        self.p4 = trans.apply(&self.p4);
        self.calc_data();
    }
    fn copy_prim(&self) -> Box<dyn Primitive> {
        // upstream copies an OrthoBrick as a general Brick
        Box::new(Brick::new(self.p1, self.p2, self.p3, self.p4))
    }
}
