//! Solids (`solid.hpp` / `solid.cpp`): trees of primitives combined by
//! intersection (`SECTION`), union and complement (`SUB`); named solids
//! are `ROOT` nodes shared between trees.
//!
//! Primitives live in the geometry and are referenced by index; every
//! query takes the primitive list. Derived solids (tangential and reduced
//! solids) reference the same primitives (`TERM_REF`).

use std::cell::Cell;
use std::collections::HashSet;
use std::rc::Rc;

use netgen_gprim::{BoxSphere, Point3, Vec3};

use crate::algprim::{Cylinder, Plane};
use crate::surface::{InSolid, Primitive};

/// The primitives of a geometry.
pub type Prims = [Box<dyn Primitive>];

/// `Intersection (INSOLID_TYPE, INSOLID_TYPE)`
pub fn intersection(ina: InSolid, inb: InSolid) -> InSolid {
    if ina == InSolid::Inside && inb == InSolid::Inside {
        return InSolid::Inside;
    }
    if ina == InSolid::Outside || inb == InSolid::Outside {
        return InSolid::Outside;
    }
    InSolid::Intersect
}

/// `Union (INSOLID_TYPE, INSOLID_TYPE)`
pub fn union(ina: InSolid, inb: InSolid) -> InSolid {
    if ina == InSolid::Inside || inb == InSolid::Inside {
        return InSolid::Inside;
    }
    if ina == InSolid::Outside && inb == InSolid::Outside {
        return InSolid::Outside;
    }
    InSolid::Intersect
}

/// `Complement (INSOLID_TYPE)`
pub fn complement(i: InSolid) -> InSolid {
    match i {
        InSolid::Inside => InSolid::Outside,
        InSolid::Outside => InSolid::Inside,
        InSolid::Intersect => InSolid::Intersect,
    }
}

/// The operation of a solid node (`Solid::optyp`).
#[derive(Clone, Debug)]
pub enum SolidOp {
    /// A primitive owned by the node (`TERM`).
    Term(usize),
    /// A primitive owned elsewhere (`TERM_REF`).
    TermRef(usize),
    /// Intersection (`SECTION`).
    Section(Rc<Solid>, Rc<Solid>),
    /// Union (`UNION`).
    Union(Rc<Solid>, Rc<Solid>),
    /// Complement (`SUB`).
    Sub(Rc<Solid>),
    /// A named solid (`ROOT`).
    Root(Rc<Solid>),
}

/// A solid (`Solid`).
#[derive(Debug)]
pub struct Solid {
    /// Name (`name`).
    pub name: Option<String>,
    /// The operation.
    pub op: SolidOp,
    /// Maximal mesh size (`maxh`).
    pub maxh: Cell<f64>,
    num_surfs: usize,
}

impl Solid {
    /// A primitive solid (`Solid (aprim)`).
    pub fn term(prims: &Prims, prim: usize) -> Rc<Solid> {
        Rc::new(Solid {
            name: None,
            op: SolidOp::Term(prim),
            maxh: Cell::new(1e10),
            num_surfs: prims[prim].n_surfaces(),
        })
    }

    fn term_ref(prims: &Prims, prim: usize) -> Rc<Solid> {
        Rc::new(Solid {
            name: None,
            op: SolidOp::TermRef(prim),
            maxh: Cell::new(1e10),
            num_surfs: prims[prim].n_surfaces(),
        })
    }

    /// A composite solid (`Solid (aop, as1, as2)`).
    pub fn new(op: SolidOp) -> Rc<Solid> {
        let num_surfs = match &op {
            SolidOp::Section(a, b) | SolidOp::Union(a, b) => a.num_surfs + b.num_surfs,
            SolidOp::Sub(a) | SolidOp::Root(a) => a.num_surfs,
            SolidOp::Term(_) | SolidOp::TermRef(_) => 0,
        };
        Rc::new(Solid { name: None, op, maxh: Cell::new(1e10), num_surfs })
    }

    /// A named solid (`ROOT` node with a name).
    pub fn root(name: &str, s: Rc<Solid>) -> Rc<Solid> {
        let num_surfs = s.num_surfs;
        Rc::new(Solid { name: Some(name.to_owned()), op: SolidOp::Root(s), maxh: Cell::new(1e10), num_surfs })
    }

    /// The primitive of a primitive node (`GetPrimitive`).
    pub fn primitive(&self) -> Option<usize> {
        match self.op {
            SolidOp::Term(p) | SolidOp::TermRef(p) => Some(p),
            _ => None,
        }
    }

    /// Calls `f` for every node, each node once if `only_once`
    /// (`IterateSolid`).
    pub fn iterate(&self, f: &mut dyn FnMut(&Solid), only_once: bool, visited: &mut HashSet<*const Solid>) {
        if only_once && !visited.insert(self as *const Solid) {
            return;
        }
        f(self);
        match &self.op {
            SolidOp::Section(a, b) | SolidOp::Union(a, b) => {
                a.iterate(f, only_once, visited);
                b.iterate(f, only_once, visited);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => a.iterate(f, only_once, visited),
            SolidOp::Term(_) | SolidOp::TermRef(_) => {}
        }
    }

    /// `PointInSolid`
    pub fn point_in_solid(&self, prims: &Prims, p: &Point3, eps: f64) -> InSolid {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => prims[*i].point_in_solid(p, eps),
            SolidOp::Section(a, b) => intersection(a.point_in_solid(prims, p, eps), b.point_in_solid(prims, p, eps)),
            SolidOp::Union(a, b) => union(a.point_in_solid(prims, p, eps), b.point_in_solid(prims, p, eps)),
            SolidOp::Sub(a) => complement(a.point_in_solid(prims, p, eps)),
            SolidOp::Root(a) => a.point_in_solid(prims, p, eps),
        }
    }

    /// `VecInSolid`
    pub fn vec_in_solid(&self, prims: &Prims, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => prims[*i].vec_in_solid(p, v, eps),
            SolidOp::Section(a, b) => intersection(a.vec_in_solid(prims, p, v, eps), b.vec_in_solid(prims, p, v, eps)),
            SolidOp::Union(a, b) => union(a.vec_in_solid(prims, p, v, eps), b.vec_in_solid(prims, p, v, eps)),
            SolidOp::Sub(a) => complement(a.vec_in_solid(prims, p, v, eps)),
            SolidOp::Root(a) => a.vec_in_solid(prims, p, v, eps),
        }
    }

    /// `VecInSolid2`
    pub fn vec_in_solid2(&self, prims: &Prims, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> InSolid {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => prims[*i].vec_in_solid2(p, v1, v2, eps),
            SolidOp::Section(a, b) => {
                intersection(a.vec_in_solid2(prims, p, v1, v2, eps), b.vec_in_solid2(prims, p, v1, v2, eps))
            }
            SolidOp::Union(a, b) => {
                union(a.vec_in_solid2(prims, p, v1, v2, eps), b.vec_in_solid2(prims, p, v1, v2, eps))
            }
            SolidOp::Sub(a) => complement(a.vec_in_solid2(prims, p, v1, v2, eps)),
            SolidOp::Root(a) => a.vec_in_solid2(prims, p, v1, v2, eps),
        }
    }

    /// `IsIn`
    pub fn is_in(&self, prims: &Prims, p: &Point3, eps: f64) -> bool {
        self.point_in_solid(prims, p, eps) != InSolid::Outside
    }
    /// `IsStrictIn`
    pub fn is_strict_in(&self, prims: &Prims, p: &Point3, eps: f64) -> bool {
        self.point_in_solid(prims, p, eps) == InSolid::Inside
    }
    /// `VectorIn`
    pub fn vector_in(&self, prims: &Prims, p: &Point3, v: &Vec3, eps: f64) -> bool {
        self.vec_in_solid(prims, p, v, eps) != InSolid::Outside
    }
    /// `VectorStrictIn`
    pub fn vector_strict_in(&self, prims: &Prims, p: &Point3, v: &Vec3, eps: f64) -> bool {
        self.vec_in_solid(prims, p, v, eps) == InSolid::Inside
    }
    /// `VectorIn2`
    pub fn vector_in2(&self, prims: &Prims, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> bool {
        self.vec_in_solid2(prims, p, v1, v2, eps) != InSolid::Outside
    }
    /// `VectorStrictIn2`
    pub fn vector_strict_in2(&self, prims: &Prims, p: &Point3, v1: &Vec3, v2: &Vec3, eps: f64) -> bool {
        self.vec_in_solid2(prims, p, v1, v2, eps) == InSolid::Inside
    }

    /// The common recursion of the `RecTangentialSolid*` functions, with
    /// `term` classifying a primitive.
    fn rec_tangential(
        &self,
        prims: &Prims,
        term: &dyn Fn(&dyn Primitive) -> InSolid,
    ) -> (Option<Rc<Solid>>, bool, bool) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let ist = term(prims[*i].as_ref());
                let in_ = ist == InSolid::Inside || ist == InSolid::Intersect;
                let strin = ist == InSolid::Inside;
                let tansol = if ist == InSolid::Intersect { Some(Self::term_ref(prims, *i)) } else { None };
                (tansol, in_, strin)
            }
            SolidOp::Section(a, b) => {
                let (t1, in1, strin1) = a.rec_tangential(prims, term);
                let (t2, in2, strin2) = b.rec_tangential(prims, term);
                let tansol = if in1 && in2 { combine(t1, t2, SolidOp::Section) } else { None };
                (tansol, in1 && in2, strin1 && strin2)
            }
            SolidOp::Union(a, b) => {
                let (t1, in1, strin1) = a.rec_tangential(prims, term);
                let (t2, in2, strin2) = b.rec_tangential(prims, term);
                let tansol = if !strin1 && !strin2 { combine(t1, t2, SolidOp::Union) } else { None };
                (tansol, in1 || in2, strin1 || strin2)
            }
            SolidOp::Sub(a) => {
                let (t1, hin, hstrin) = a.rec_tangential(prims, term);
                (t1.map(|t| Solid::new(SolidOp::Sub(t))), !hstrin, !hin)
            }
            SolidOp::Root(a) => a.rec_tangential(prims, term),
        }
    }

    /// The solid of the primitives through `p`, and the surfaces through
    /// `p` of it (`TangentialSolid`).
    pub fn tangential_solid(&self, prims: &Prims, p: &Point3, surfids: &mut Vec<i32>, eps: f64) -> Option<Rc<Solid>> {
        let (tansol, _, _) = self.rec_tangential(prims, &|pr| pr.point_in_solid(p, eps));
        surfids.clear();
        if let Some(t) = &tansol {
            t.tangential_surface_indices(prims, p, surfids, eps);
        }
        tansol
    }

    /// The solid of the primitives through `p` tangential to `t`
    /// (`TangentialSolid2`).
    pub fn tangential_solid2(
        &self,
        prims: &Prims,
        p: &Point3,
        t: &Vec3,
        surfids: &mut Vec<i32>,
        eps: f64,
    ) -> Option<Rc<Solid>> {
        surfids.clear();
        let (tansol, _, _) = self.rec_tangential(prims, &|pr| {
            let ist = pr.point_in_solid(p, eps);
            if ist == InSolid::Intersect {
                pr.vec_in_solid(p, t, eps)
            } else {
                ist
            }
        });
        if let Some(ts) = &tansol {
            ts.tangential_surface_indices2(prims, p, t, surfids, eps);
        }
        tansol
    }

    /// The solid of the primitives through `p` tangential to second order
    /// (`TangentialSolid3`).
    pub fn tangential_solid3(
        &self,
        prims: &Prims,
        p: &Point3,
        t: &Vec3,
        t2: &Vec3,
        surfids: &mut Vec<i32>,
        eps: f64,
    ) -> Option<Rc<Solid>> {
        surfids.clear();
        let (tansol, _, _) = self.rec_tangential(prims, &|pr| {
            let ist = pr.point_in_solid(p, eps);
            if ist == InSolid::Intersect {
                pr.vec_in_solid3(p, t, t2, eps)
            } else {
                ist
            }
        });
        if let Some(ts) = &tansol {
            ts.tangential_surface_indices3(prims, p, t, t2, surfids, eps);
        }
        tansol
    }

    /// The solid of the primitives along an edge (`TangentialEdgeSolid`).
    #[allow(clippy::too_many_arguments)]
    pub fn tangential_edge_solid(
        &self,
        prims: &Prims,
        p: &Point3,
        t: &Vec3,
        t2: &Vec3,
        m: &Vec3,
        surfids: &mut Vec<i32>,
        eps: f64,
    ) -> Option<Rc<Solid>> {
        surfids.clear();
        let (tansol, _, _) = self.rec_tangential(prims, &|pr| {
            let ist = pr.point_in_solid(p, eps);
            if ist == InSolid::Intersect {
                pr.vec_in_solid4(p, t, t2, m, eps)
            } else {
                ist
            }
        });
        if let Some(ts) = &tansol {
            ts.rec_tangential_edge_surface_indices(prims, p, t, t2, m, surfids, eps);
        }
        tansol
    }

    fn rec_edge(&self, prims: &Prims, p: &Point3, v: &Vec3, eps: f64) -> (bool, bool, i32) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &prims[*i];
                let ist = pr.vec_in_solid(p, v, eps);
                let in_ = ist == InSolid::Inside || ist == InSolid::Intersect;
                let strin = ist == InSolid::Inside;
                let mut faces = 0;
                if in_ && !strin {
                    for k in 0..pr.n_surfaces() {
                        let s = pr.surface(k);
                        let val = s.calc_function_value(p);
                        let grad = s.calc_gradient(p);
                        if val.abs() < eps && (*v * grad).abs() < 1e-6 {
                            faces += 1;
                        }
                    }
                }
                (in_, strin, faces)
            }
            SolidOp::Section(a, b) => {
                let (in1, strin1, f1) = a.rec_edge(prims, p, v, eps);
                let (in2, strin2, f2) = b.rec_edge(prims, p, v, eps);
                (in1 && in2, strin1 && strin2, if in1 && in2 { f1 + f2 } else { 0 })
            }
            SolidOp::Union(a, b) => {
                let (in1, strin1, f1) = a.rec_edge(prims, p, v, eps);
                let (in2, strin2, f2) = b.rec_edge(prims, p, v, eps);
                (in1 || in2, strin1 || strin2, if !strin1 && !strin2 { f1 + f2 } else { 0 })
            }
            SolidOp::Sub(a) => {
                let (in1, strin1, f) = a.rec_edge(prims, p, v, eps);
                (!strin1, !in1, f)
            }
            SolidOp::Root(a) => a.rec_edge(prims, p, v, eps),
        }
    }

    /// Does an edge of the solid run along `v` at `p`? (`Edge`)
    pub fn edge(&self, prims: &Prims, p: &Point3, v: &Vec3, eps: f64) -> bool {
        self.rec_edge(prims, p, v, eps).2 >= 2
    }

    /// Does a face of the solid contain `v` at `p`? (`OnFace`)
    pub fn on_face(&self, prims: &Prims, p: &Point3, v: &Vec3, eps: f64) -> bool {
        self.rec_edge(prims, p, v, eps).2 >= 1
    }

    /// Sets the surfaces' orientation flags: inverted under an odd number
    /// of complements (`CalcSurfaceInverse`).
    pub fn calc_surface_inverse(&self, prims: &mut Prims) {
        self.calc_surface_inverse_rec(prims, false);
    }

    fn calc_surface_inverse_rec(&self, prims: &mut Prims, inv: bool) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &mut prims[*i];
                for k in 0..pr.n_surfaces() {
                    let mut priminv = pr.surface_inverted(k);
                    if inv {
                        priminv = !priminv;
                    }
                    pr.surface_mut(k).data_mut().inverse = priminv;
                }
            }
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.calc_surface_inverse_rec(prims, inv);
                b.calc_surface_inverse_rec(prims, inv);
            }
            SolidOp::Sub(a) => a.calc_surface_inverse_rec(prims, !inv),
            SolidOp::Root(a) => a.calc_surface_inverse_rec(prims, inv),
        }
    }

    /// Calls `f(prim, local surface, inverted)` for the active surfaces
    /// (`ForEachSurface`).
    pub fn for_each_surface(&self, prims: &Prims, f: &mut dyn FnMut(usize, usize, bool), inv: bool) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &prims[*i];
                for k in 0..pr.n_surfaces() {
                    if pr.pdata().surfaceactive[k] != 0 {
                        f(*i, k, inv);
                    }
                }
            }
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.for_each_surface(prims, f, inv);
                b.for_each_surface(prims, f, inv);
            }
            SolidOp::Sub(a) => a.for_each_surface(prims, f, !inv),
            SolidOp::Root(a) => a.for_each_surface(prims, f, inv),
        }
    }

    /// The solid restricted to what matters in `box`, `None` if it is all
    /// inside or outside (`GetReducedSolid`).
    pub fn reduced_solid(&self, prims: &Prims, b: &BoxSphere<3>) -> Option<Rc<Solid>> {
        self.rec_reduced_solid(prims, b).0
    }

    fn rec_reduced_solid(&self, prims: &Prims, b: &BoxSphere<3>) -> (Option<Rc<Solid>>, InSolid) {
        if self.num_surfs <= 2 {
            let mut cnt_plane = 0;
            let mut cnt_cyl = 0;
            let mut plane: Option<(usize, bool)> = None;
            let mut cyl: Option<(usize, bool)> = None;
            self.for_each_surface(
                prims,
                &mut |pi, k, inv| {
                    let s = prims[pi].surface(k);
                    if s.as_any().is::<Plane>() {
                        cnt_plane += 1;
                        plane = Some((pi, inv));
                    }
                    if s.as_any().is::<Cylinder>() {
                        cnt_cyl += 1;
                        cyl = Some((pi, inv));
                    }
                },
                false,
            );
            if cnt_plane == 1 && cnt_cyl == 1 {
                let (pp, inv_plane) = plane.unwrap_or_else(|| unreachable!());
                let (cc, inv_cyl) = cyl.unwrap_or_else(|| unreachable!());
                let pl = prims[pp].as_any_prim().downcast_ref::<Plane>().expect("plane");
                let cy = prims[cc].as_any_prim().downcast_ref::<Cylinder>().expect("cylinder");
                let n = pl.normal();
                let scala = (cy.a() - pl.point()) * n;
                let scalb = (cy.b() - pl.point()) * n;
                let scal = n * n;
                let r2 = cy.r() * cy.r();
                if (scala * scala - r2 * scal).abs() < 1e-10 * r2 && (scalb * scalb - r2 * scal).abs() < 1e-10 * r2 {
                    let p0 = cy.a() - (scala / scal) * n;
                    let vedge = cy.b() - cy.a();
                    let ve_center = *b.center() - p0;
                    let num = vedge * ve_center;
                    let den = vedge * vedge;
                    let dist_edge_center2 = ve_center * ve_center - num * num / den;
                    let edge_in_box = dist_edge_center2 < b.diam() * b.diam();
                    if !edge_in_box {
                        if matches!(self.op, SolidOp::Section(..)) && !inv_cyl && !inv_plane && scala < 0.0 {
                            return (Some(Self::term_ref(prims, cc)), InSolid::Intersect);
                        }
                        if matches!(self.op, SolidOp::Union(..)) && !inv_plane && !inv_cyl && scala < 0.0 {
                            return (Some(Self::term_ref(prims, pp)), InSolid::Intersect);
                        }
                    }
                }
            }
        }
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let in_ = prims[*i].box_in_solid(b);
                let red = if in_ == InSolid::Intersect { Some(Self::term_ref(prims, *i)) } else { None };
                (red, in_)
            }
            SolidOp::Section(a, c) => {
                let (r1, in1) = a.rec_reduced_solid(prims, b);
                let (r2, in2) = c.rec_reduced_solid(prims, b);
                if in1 == InSolid::Outside || in2 == InSolid::Outside {
                    return (None, InSolid::Outside);
                }
                let in_ = if in1 == InSolid::Intersect || in2 == InSolid::Intersect {
                    InSolid::Intersect
                } else {
                    InSolid::Inside
                };
                let red = match (in1 == InSolid::Intersect, in2 == InSolid::Intersect) {
                    (true, true) => Some(Solid::new(SolidOp::Section(r1.expect("reduced"), r2.expect("reduced")))),
                    (true, false) => r1,
                    (false, true) => r2,
                    _ => None,
                };
                (red, in_)
            }
            SolidOp::Union(a, c) => {
                let (r1, in1) = a.rec_reduced_solid(prims, b);
                let (r2, in2) = c.rec_reduced_solid(prims, b);
                if in1 == InSolid::Inside || in2 == InSolid::Inside {
                    return (None, InSolid::Inside);
                }
                let in_ = if in1 == InSolid::Intersect || in2 == InSolid::Intersect {
                    InSolid::Intersect
                } else {
                    InSolid::Outside
                };
                let red = match (in1 == InSolid::Intersect, in2 == InSolid::Intersect) {
                    (true, true) => Some(Solid::new(SolidOp::Union(r1.expect("reduced"), r2.expect("reduced")))),
                    (true, false) => r1,
                    (false, true) => r2,
                    _ => None,
                };
                (red, in_)
            }
            SolidOp::Sub(a) => {
                let (r1, in1) = a.rec_reduced_solid(prims, b);
                (r1.map(|r| Solid::new(SolidOp::Sub(r))), complement(in1))
            }
            SolidOp::Root(a) => a.rec_reduced_solid(prims, b),
        }
    }

    /// Number of primitive nodes (`NumPrimitives`).
    pub fn num_primitives(&self) -> usize {
        match &self.op {
            SolidOp::Term(_) | SolidOp::TermRef(_) => 1,
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => a.num_primitives() + b.num_primitives(),
            SolidOp::Sub(a) | SolidOp::Root(a) => a.num_primitives(),
        }
    }

    /// The surfaces of active primitive surfaces, in order of appearance
    /// (`GetSurfaceIndices`).
    pub fn surface_indices(&self, prims: &Prims) -> Vec<i32> {
        let mut surfind = Vec::new();
        self.rec_surface_indices(prims, &mut surfind);
        surfind
    }

    fn rec_surface_indices(&self, prims: &Prims, surfind: &mut Vec<i32>) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &prims[*i];
                for j in 0..pr.n_surfaces() {
                    if pr.pdata().surfaceactive[j] != 0 {
                        let siprim = pr.pdata().surfaceids[j];
                        if !surfind.contains(&siprim) {
                            surfind.push(siprim);
                        }
                    }
                }
            }
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.rec_surface_indices(prims, surfind);
                b.rec_surface_indices(prims, surfind);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => a.rec_surface_indices(prims, surfind),
        }
    }

    /// The surfaces through `p` (`GetTangentialSurfaceIndices`).
    pub fn tangential_surface_indices(&self, prims: &Prims, p: &Point3, surfind: &mut Vec<i32>, eps: f64) {
        surfind.clear();
        self.rec_tangential_surface_indices(prims, p, surfind, eps);
    }

    fn rec_tangential_surface_indices(&self, prims: &Prims, p: &Point3, surfind: &mut Vec<i32>, eps: f64) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => prims[*i].tangential_surface_indices(p, surfind, eps),
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.rec_tangential_surface_indices(prims, p, surfind, eps);
                b.rec_tangential_surface_indices(prims, p, surfind, eps);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => a.rec_tangential_surface_indices(prims, p, surfind, eps),
        }
    }

    /// The surfaces through `p` tangential to `v`
    /// (`GetTangentialSurfaceIndices2`).
    pub fn tangential_surface_indices2(&self, prims: &Prims, p: &Point3, v: &Vec3, surfind: &mut Vec<i32>, eps: f64) {
        surfind.clear();
        self.rec_tsi2(prims, p, v, surfind, eps);
    }

    fn rec_tsi2(&self, prims: &Prims, p: &Point3, v: &Vec3, surfind: &mut Vec<i32>, eps: f64) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &prims[*i];
                for j in 0..pr.n_surfaces() {
                    let s = pr.surface(j);
                    if s.calc_function_value(p).abs() < eps {
                        let grad = s.calc_gradient(p);
                        if (grad * *v) * (grad * *v) < 1e-6 * v.length2() * grad.length2() {
                            let id = pr.pdata().surfaceids[j];
                            if !surfind.contains(&id) {
                                surfind.push(id);
                            }
                        }
                    }
                }
            }
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.rec_tsi2(prims, p, v, surfind, eps);
                b.rec_tsi2(prims, p, v, surfind, eps);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => a.rec_tsi2(prims, p, v, surfind, eps),
        }
    }

    /// The surfaces through `p` tangential to second order
    /// (`GetTangentialSurfaceIndices3`).
    pub fn tangential_surface_indices3(
        &self,
        prims: &Prims,
        p: &Point3,
        v: &Vec3,
        v2: &Vec3,
        surfind: &mut Vec<i32>,
        eps: f64,
    ) {
        surfind.clear();
        self.rec_tsi3(prims, p, v, v2, surfind, eps);
    }

    fn rec_tsi3(&self, prims: &Prims, p: &Point3, v: &Vec3, v2: &Vec3, surfind: &mut Vec<i32>, eps: f64) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &prims[*i];
                for j in 0..pr.n_surfaces() {
                    let s = pr.surface(j);
                    if s.calc_function_value(p).abs() < eps {
                        let grad = s.calc_gradient(p);
                        if (grad * *v) * (grad * *v) < 1e-6 * v.length2() * grad.length2() {
                            let hesse = s.calc_hesse(p);
                            let hv2 = *v2 * grad + *v * (hesse * *v);
                            if hv2.abs() < 1e-6 {
                                let id = pr.pdata().surfaceids[j];
                                if !surfind.contains(&id) {
                                    surfind.push(id);
                                }
                            }
                        }
                    }
                }
            }
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.rec_tsi3(prims, p, v, v2, surfind, eps);
                b.rec_tsi3(prims, p, v, v2, surfind, eps);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => a.rec_tsi3(prims, p, v, v2, surfind, eps),
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn rec_tangential_edge_surface_indices(
        &self,
        prims: &Prims,
        p: &Point3,
        v: &Vec3,
        v2: &Vec3,
        m: &Vec3,
        surfind: &mut Vec<i32>,
        eps: f64,
    ) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => {
                let pr = &prims[*i];
                if pr.vec_in_solid4(p, v, v2, m, eps) == InSolid::Intersect {
                    pr.tangential_vec_surface_indices2(p, v, m, surfind, eps);
                }
            }
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.rec_tangential_edge_surface_indices(prims, p, v, v2, m, surfind, eps);
                b.rec_tangential_edge_surface_indices(prims, p, v, v2, m, surfind, eps);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => {
                a.rec_tangential_edge_surface_indices(prims, p, v, v2, m, surfind, eps);
            }
        }
    }

    /// The special points of single primitives on the solid's boundary
    /// (`CalcOnePrimitiveSpecialPoints`).
    pub fn calc_one_primitive_special_points(&self, prims: &Prims, box_diam: f64) -> Vec<Point3> {
        let eps = 1e-8 * box_diam;
        let mut pts = Vec::new();
        self.rec_one_primitive_special_points(prims, &mut pts);
        let mut i = pts.len();
        while i > 0 {
            i -= 1;
            if !self.is_in(prims, &pts[i], eps) || self.is_strict_in(prims, &pts[i], eps) {
                pts.swap_remove(i);
            }
        }
        pts
    }

    fn rec_one_primitive_special_points(&self, prims: &Prims, pts: &mut Vec<Point3>) {
        match &self.op {
            SolidOp::Term(i) | SolidOp::TermRef(i) => prims[*i].calc_special_points(pts),
            SolidOp::Union(a, b) | SolidOp::Section(a, b) => {
                a.rec_one_primitive_special_points(prims, pts);
                b.rec_one_primitive_special_points(prims, pts);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => a.rec_one_primitive_special_points(prims, pts),
        }
    }

    /// The primitives of the solid, each once, in iteration order.
    pub fn primitive_ids(&self) -> Vec<usize> {
        let mut ids = Vec::new();
        let mut visited = HashSet::new();
        self.iterate(
            &mut |s| {
                if let Some(p) = s.primitive() {
                    ids.push(p);
                }
            },
            false,
            &mut visited,
        );
        ids
    }
}

fn combine(t1: Option<Rc<Solid>>, t2: Option<Rc<Solid>>, op: fn(Rc<Solid>, Rc<Solid>) -> SolidOp) -> Option<Rc<Solid>> {
    match (t1, t2) {
        (Some(a), Some(b)) => Some(Solid::new(op(a, b))),
        (Some(a), None) => Some(a),
        (None, Some(b)) => Some(b),
        (None, None) => None,
    }
}
