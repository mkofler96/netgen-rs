//! Special points (`specpoin.hpp` / `specpoin.cpp`): corners of the
//! geometry (crossings of three surfaces) and extremal points of edges,
//! found by recursive box subdivision, then analysed for the edge
//! directions leaving them.

use netgen_gprim::{dist, dist2, Inverse, Mat, Point3, PointTree3, Vec3, Vector};

use crate::algprim::{Plane, Sphere};
use crate::csgeom::CsGeometry;
use crate::polyhedra::Polyhedra;
use crate::revolution::RevolutionFace;
use crate::solid::Solid;
use crate::surface::{InSolid, Surface};

const CHECK_CROSSPOINT: usize = 5;

/// A point with its layer (the `MeshPoint`s of the calculation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayerPoint {
    /// The point.
    pub p: Point3,
    /// The layer.
    pub layer: i32,
}

/// A special point with an edge direction (`SpecialPoint`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SpecialPoint {
    /// The point.
    pub p: Point3,
    /// The edge direction.
    pub v: Vec3,
    /// The layer.
    pub layer: i32,
    /// Must the point be a mesh point (`unconditional`)?
    pub unconditional: bool,
    /// The surface classes of the edge.
    pub s1: i32,
    /// See `s1`.
    pub s2: i32,
    /// The surfaces of the edge.
    pub s1_orig: i32,
    /// See `s1_orig`.
    pub s2_orig: i32,
}

impl SpecialPoint {
    /// `HasSurfaces`
    pub fn has_surfaces(&self, as1: i32, as2: i32) -> bool {
        (self.s1 == as1 && self.s2 == as2) || (self.s1 == as2 && self.s2 == as1)
    }
}

/// An error of the special point calculation.
#[derive(Debug, Clone)]
pub struct SpecPointError(pub String);

impl std::fmt::Display for SpecPointError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for SpecPointError {}

fn sqr(x: f64) -> f64 {
    x * x
}

fn grad_rows(g1: &Vec3, g2: &Vec3) -> Mat<2, 3> {
    let mut m: Mat<2, 3> = Mat::splat(0.0);
    for j in 0..3 {
        m[(0, j)] = g1[j];
        m[(1, j)] = g2[j];
    }
    m
}

/// `SpecialPointCalculation`
pub struct SpecialPointCalculation<'a> {
    geometry: &'a mut CsGeometry,
    points: Vec<LayerPoint>,
    size: f64,
    relydegtest: f64,
    cpeps1: f64,
    epspointdist2: f64,
    ideps: f64,
}

impl<'a> SpecialPointCalculation<'a> {
    /// `SpecialPointCalculation ()`
    pub fn new(geometry: &'a mut CsGeometry) -> Self {
        Self { geometry, points: Vec::new(), size: 0.0, relydegtest: 0.0, cpeps1: 0.0, epspointdist2: 0.0, ideps: 1e-9 }
    }

    /// `SetIdEps`
    pub fn set_id_eps(&mut self, eps: f64) {
        self.ideps = eps;
    }

    /// `CalcSpecialPoints`
    pub fn calc_special_points(&mut self) -> Result<Vec<LayerPoint>, SpecPointError> {
        self.points.clear();
        self.size = self.geometry.max_size();
        let size = self.size;
        self.cpeps1 = 1e-6;
        self.epspointdist2 = sqr(size * 1e-8);
        self.relydegtest = size * 1e-4;
        let b = netgen_gprim::BoxSphere::from_corners(Point3::new(-size, -size, -size), Point3::new(size, size, size));
        for i in 0..self.geometry.toplevelobjects.len() {
            let tlo = &self.geometry.toplevelobjects[i];
            let sol = tlo.solid.clone();
            let layer = tlo.layer;
            let hpts = sol.calc_one_primitive_special_points(&self.geometry.prims, b.diam());
            for p in hpts {
                self.add_point(&p, layer);
            }
            self.calc_special_points_rec(&sol, layer, &b, 1, true, true)?;
        }
        self.geometry.identpoints.clear();
        // skew close-surface identifications are not supported yet
        for i in 0..self.geometry.userpoints.len() {
            let p = self.geometry.userpoints[i].p;
            self.add_point(&p, 1);
        }
        Ok(std::mem::take(&mut self.points))
    }

    fn surf(&self, i: i32) -> &dyn Surface {
        self.geometry.surface(i as usize)
    }

    fn rep(&self, i: i32) -> i32 {
        self.geometry.surface_class_representant(i)
    }

    fn tangential_ok(&self, sol: &Solid, pnt: &Point3, reps: &[i32]) -> bool {
        let mut surfids = Vec::new();
        if sol.tangential_solid(&self.geometry.prims, pnt, &mut surfids, 1e-9 * self.size).is_none() {
            return false;
        }
        reps.iter().all(|r| surfids.iter().any(|s| self.rep(*s) == *r))
    }

    #[allow(clippy::too_many_arguments)]
    fn calc_special_points_rec(
        &mut self,
        sol: &Solid,
        layer: i32,
        b: &netgen_gprim::BoxSphere<3>,
        level: i32,
        calccp: bool,
        calcep: bool,
    ) -> Result<(), SpecPointError> {
        if level >= 100 {
            let c = b.center();
            return Err(SpecPointError(format!(
                "Problems in CalcSpecialPoints\nPoint: ({}, {}, {})",
                c[0], c[1], c[2]
            )));
        }
        let size = self.size;
        let locsurf = self.geometry.independent_surface_indices_in_box(sol, b);
        let numprim = locsurf.len();
        let mut p = *b.center();
        let in_ball = |q: &Point3| dist(q, b.center()) < b.diam() / 2.0;

        if numprim <= CHECK_CROSSPOINT {
            let mut nplane = 0;
            let mut nquad = 0;
            let mut quadi: i32 = -1;
            let mut nsphere = 0;
            let mut qsurf: Option<i32> = None;
            for (i, &ls) in locsurf.iter().enumerate() {
                let s = self.surf(ls);
                let isquad = s.is_quadratic();
                if isquad {
                    nquad += 1;
                }
                if isquad && s.as_any().is::<Plane>() {
                    nplane += 1;
                } else {
                    quadi = i as i32;
                    qsurf = if isquad { Some(ls) } else { None };
                }
                if isquad && s.as_any().is::<Sphere>() {
                    nsphere += 1;
                }
            }
            let n = numprim as i32;
            if nquad == numprim && nplane + 1 >= numprim {
                for k1 in 0..n - 2 {
                    for k2 in k1 + 1..n - 1 {
                        for k3 in k2 + 1..n {
                            if k1 == quadi || k2 == quadi || k3 == quadi {
                                continue;
                            }
                            let ls = [locsurf[k1 as usize], locsurf[k2 as usize], locsurf[k3 as usize]];
                            let pts = compute_cross_points_planes(self.surf(ls[0]), self.surf(ls[1]), self.surf(ls[2]));
                            for pnt in pts {
                                if in_ball(&pnt) {
                                    let reps = [self.rep(ls[0]), self.rep(ls[1]), self.rep(ls[2])];
                                    if self.tangential_ok(sol, &pnt, &reps) {
                                        self.add_point(&pnt, layer);
                                    }
                                }
                            }
                        }
                    }
                }
                if let Some(qs) = qsurf {
                    for k1 in 0..n - 1 {
                        for k2 in k1 + 1..n {
                            if k1 == quadi || k2 == quadi {
                                continue;
                            }
                            let ls = [locsurf[k1 as usize], locsurf[k2 as usize]];
                            let pts =
                                compute_cross_points_planes_quadric(self.surf(ls[0]), self.surf(ls[1]), self.surf(qs));
                            for pnt in pts {
                                if in_ball(&pnt) {
                                    let reps = [self.rep(ls[0]), self.rep(ls[1])];
                                    if self.tangential_ok(sol, &pnt, &reps) {
                                        self.add_point(&pnt, layer);
                                    }
                                }
                            }
                        }
                    }
                    for k1 in 0..n {
                        if k1 == quadi {
                            continue;
                        }
                        let pts = compute_extremal_points_plane_quadric(self.surf(locsurf[k1 as usize]), self.surf(qs));
                        for pnt in pts {
                            if in_ball(&pnt) && self.tangential_ok(sol, &pnt, &[]) {
                                self.add_point(&pnt, layer);
                            }
                        }
                    }
                }
                return Ok(());
            }
            if nsphere == numprim {
                let sphere = |s: &dyn Surface| s.as_any().downcast_ref::<Sphere>().cloned().expect("sphere");
                for k1 in 0..numprim {
                    for k2 in 0..k1 {
                        for k3 in 0..k2 {
                            let ls = [locsurf[k1], locsurf[k2], locsurf[k3]];
                            let pts = compute_cross_points_spheres(
                                &sphere(self.surf(ls[0])),
                                &sphere(self.surf(ls[1])),
                                &sphere(self.surf(ls[2])),
                            );
                            for pnt in pts {
                                if in_ball(&pnt) {
                                    let reps = [self.rep(ls[0]), self.rep(ls[1]), self.rep(ls[2])];
                                    if self.tangential_ok(sol, &pnt, &reps) {
                                        self.add_point(&pnt, layer);
                                    }
                                }
                            }
                        }
                    }
                }
                for k1 in 0..numprim {
                    for k2 in 0..k1 {
                        let pts = compute_extremal_points_spheres(
                            &sphere(self.surf(locsurf[k1])),
                            &sphere(self.surf(locsurf[k2])),
                        );
                        for pnt in pts {
                            if in_ball(&pnt) && self.tangential_ok(sol, &pnt, &[]) {
                                self.add_point(&pnt, layer);
                            }
                        }
                    }
                }
                return Ok(());
            }
            if numprim == 2 {
                let rev = |i: usize| self.surf(locsurf[i]).as_any().downcast_ref::<RevolutionFace>().cloned();
                if let (Some(rev0), Some(rev1)) = (rev(0), rev(1)) {
                    if let Some(pts) = compute_extremal_points_revolutions(&rev0, &rev1, size) {
                        for p in pts {
                            if b.bbox().contains(&p) {
                                self.add_point(&p, layer);
                            }
                        }
                        return Ok(());
                    }
                }
            }
        }

        let mut possiblecrossp = numprim >= 3 && calccp;
        if possiblecrossp && (locsurf.len() <= CHECK_CROSSPOINT || level > 50) {
            let mut decision = true;
            let mut surecrossp = false;
            let nl = locsurf.len();
            for k1 in 1..=nl.saturating_sub(2) {
                for k2 in k1 + 1..=nl - 1 {
                    for k3 in k2 + 1..=nl {
                        let (f1, f2, f3) =
                            (self.surf(locsurf[k1 - 1]), self.surf(locsurf[k2 - 1]), self.surf(locsurf[k3 - 1]));
                        let nc = cross_point_newton_convergence(f1, f2, f3, b);
                        let deg = self.cross_point_degenerated(f1, f2, f3, b);
                        if !nc && !deg {
                            decision = false;
                        }
                        if nc {
                            surecrossp = true;
                        }
                    }
                }
            }
            if decision && surecrossp {
                for k1 in 1..=nl.saturating_sub(2) {
                    for k2 in k1 + 1..=nl - 1 {
                        for k3 in k2 + 1..=nl {
                            let ls = [locsurf[k1 - 1], locsurf[k2 - 1], locsurf[k3 - 1]];
                            let (f1, f2, f3) = (self.surf(ls[0]), self.surf(ls[1]), self.surf(ls[2]));
                            if !cross_point_newton_convergence(f1, f2, f3, b) {
                                continue;
                            }
                            let mut pp = p;
                            cross_point_newton(f1, f2, f3, &mut pp);
                            let hbox = netgen_gprim::BoxSphere::from_corners(pp, pp);
                            let (bmin, bmax) = (b.bbox().pmin(), b.bbox().pmax());
                            let prims = &self.geometry.prims;
                            if pp[0] > bmin[0] - 1e-5 * size
                                && pp[0] < bmax[0] + 1e-5 * size
                                && pp[1] > bmin[1] - 1e-5 * size
                                && pp[1] < bmax[1] + 1e-5 * size
                                && pp[2] > bmin[2] - 1e-5 * size
                                && pp[2] < bmax[2] + 1e-5 * size
                                && sol.is_in(prims, &pp, 1e-6 * size)
                                && !sol.is_strict_in(prims, &pp, 1e-6 * size)
                                && !self.cross_point_degenerated(f1, f2, f3, &hbox)
                            {
                                let mut bb = netgen_gprim::BBox::new(pp, pp);
                                bb.increase(1e-3 * size);
                                let boxp = netgen_gprim::BoxSphere::new(bb);
                                let locsurf2 = self.geometry.independent_surface_indices_in_box(sol, &boxp);
                                let found = ls.iter().all(|s| locsurf2.contains(s));
                                if found {
                                    self.add_point(&pp, layer);
                                }
                            }
                        }
                    }
                }
            }
            if decision {
                possiblecrossp = false;
            }
        }

        let mut possibleexp = numprim >= 2 && calcep;
        if possibleexp && (numprim <= CHECK_CROSSPOINT || level >= 50) {
            let mut decision = true;
            let mut sureexp = false;
            let nl = locsurf.len();
            for k1 in 0..nl - 1 {
                for k2 in k1 + 1..nl {
                    let (s1, s2) = (self.surf(locsurf[k1]), self.surf(locsurf[k2]));
                    if edge_newton_convergence(s1, s2, &p) {
                        sureexp = true;
                    } else if !self.edge_degenerated(s1, s2, b) {
                        decision = false;
                    }
                }
            }
            if decision && sureexp {
                for k1 in 0..nl - 1 {
                    for k2 in k1 + 1..nl {
                        let (s1, s2) = (self.surf(locsurf[k1]), self.surf(locsurf[k2]));
                        if edge_newton_convergence(s1, s2, &p) {
                            edge_newton(s1, s2, &mut p);
                            if let Some(pp) = is_edge_extremal_point(s1, s2, &p, b.diam() / 2.0) {
                                let prims = &self.geometry.prims;
                                if dist(&pp, b.center()) < b.diam() / 2.0
                                    && sol.is_in(prims, &pp, 1e-6 * size)
                                    && !sol.is_strict_in(prims, &pp, 1e-6 * size)
                                {
                                    self.add_point(&pp, layer);
                                }
                            }
                        }
                    }
                }
            }
            if decision {
                possibleexp = false;
            }
        }

        if possiblecrossp || possibleexp {
            for i in 0..8 {
                let mut sbox = b.sub_box(i);
                sbox.increase(1e-4 * sbox.diam());
                sbox.calc_diam_center();
                if let Some(redsol) = sol.reduced_solid(&self.geometry.prims, &sbox) {
                    self.calc_special_points_rec(&redsol, layer, &sbox, level + 1, calccp, calcep)?;
                }
            }
        }
        Ok(())
    }

    fn cross_point_degenerated(
        &self,
        f1: &dyn Surface,
        f2: &dyn Surface,
        f3: &dyn Surface,
        b: &netgen_gprim::BoxSphere<3>,
    ) -> bool {
        if b.diam() > self.relydegtest {
            return false;
        }
        let g1 = f1.calc_gradient(b.center());
        let mut normprod = g1.length2();
        let g2 = f2.calc_gradient(b.center());
        normprod *= g2.length2();
        let g3 = f3.calc_gradient(b.center());
        normprod *= g3.length2();
        let mut mat: Mat<3, 3> = Mat::splat(0.0);
        for i in 0..3 {
            mat[(i, 0)] = g1[i];
            mat[(i, 1)] = g2[i];
            mat[(i, 2)] = g3[i];
        }
        sqr(mat.det()) < sqr(self.cpeps1) * normprod
    }

    fn edge_degenerated(&self, f1: &dyn Surface, f2: &dyn Surface, b: &netgen_gprim::BoxSphere<3>) -> bool {
        let mut p = *b.center();
        let mut i = 20;
        while i > 0 {
            if dist2(&p, b.center()) > sqr(b.diam()) {
                return false;
            }
            i -= 1;
            let vrs = Vector([f1.calc_function_value(&p), f2.calc_function_value(&p)]);
            let g1 = f1.calc_gradient(&p);
            let g2 = f2.calc_gradient(&p);
            if g1.cross(&g2).length2() < 1e-10 * g1.length2() * g2.length2() {
                return vrs.length2() < 1e-12 * sqr(self.size);
            }
            let sol = grad_rows(&g1, &g2).inverse() * vrs;
            if sol.length2() < 1e-24 && i > 1 {
                i = 1;
            }
            p -= sol;
        }
        false
    }

    /// `AddPoint`
    fn add_point(&mut self, p: &Point3, layer: i32) -> bool {
        if self.points.iter().any(|q| dist2(&q.p, p) < self.epspointdist2 && q.layer == layer) {
            return false;
        }
        self.points.push(LayerPoint { p: *p, layer });
        true
    }

    /// `AnalyzeSpecialPoints`
    pub fn analyze_special_points(&mut self, apoints: &mut [LayerPoint]) -> Vec<SpecialPoint> {
        let mut specpoints: Vec<SpecialPoint> = Vec::new();
        let mut specpoint2point: Vec<usize> = Vec::new();
        let geomsize = self.geometry.max_size();
        let ideps = self.ideps;
        if apoints.is_empty() {
            return specpoints;
        }
        {
            let dir = Vec3::new(1.2, 1.7, 0.9);
            let mut coord: Vec<f64> = apoints.iter().map(|q| dir * q.p.to_vector()).collect();
            quick_sort_pair(&mut coord, apoints);
        }
        let mut bbox = netgen_gprim::BBox::new(apoints[0].p, apoints[0].p);
        for q in &apoints[1..] {
            bbox.add(&q.p);
        }
        bbox.increase(0.1 * bbox.diam());
        let mut searchtree: PointTree3<i32> = PointTree3::new(bbox.pmin(), bbox.pmax());
        let geom = &*self.geometry;
        let prims = &geom.prims;

        let mut surfind = Vec::new();
        let mut surfind2 = Vec::new();
        let mut surfind3 = Vec::new();
        for tlo in &geom.toplevelobjects {
            let sol = &tlo.solid;
            let surf = tlo.surface;
            for i in 0..apoints.len() {
                let p = apoints[i].p;
                if tlo.layer != apoints[i].layer {
                    continue;
                }
                let locsol = sol.tangential_solid(prims, &p, &mut surfind, ideps * geomsize);
                let mut rep_surfind = vec![0; surfind.len()];
                let mut num_indep_surfs = 0;
                for j in 0..surfind.len() {
                    rep_surfind[j] = geom.surface_class_representant(surfind[j]);
                    if !rep_surfind[..j].contains(&rep_surfind[j]) {
                        num_indep_surfs += 1;
                    }
                }
                let Some(locsol) = locsol else {
                    continue;
                };
                let mut nsurf = Vec3::new(0., 0., 0.);
                if let Some(s) = surf {
                    if !surfind.iter().any(|m| geom.surf_ref(*m as usize) == geom.surf_ref(s)) {
                        continue;
                    }
                    nsurf = geom.surface(s).normal_vector(&p);
                }
                let normalvecs: Vec<Vec3> =
                    surfind.iter().map(|s| geom.surface(*s as usize).normal_vector(&apoints[i].p)).collect();
                for j in 0..normalvecs.len() {
                    for k in 0..normalvecs.len() {
                        if rep_surfind[j] == rep_surfind[k] {
                            continue;
                        }
                        let pj = geom.surf2prim[surfind[j] as usize];
                        let pk = geom.surf2prim[surfind[k] as usize];
                        let mut t = if pj == pk && prims[pj].as_any_prim().is::<Polyhedra>() {
                            prims[pj].special_point_tangential_vector(&p, surfind[j], surfind[k])
                        } else {
                            normalvecs[j].cross(&normalvecs[k])
                        };
                        if t.length2() < 1e-16 {
                            continue;
                        }
                        t.normalize();
                        if surf.is_some() && (nsurf * t).abs() > 1e-6 {
                            continue;
                        }
                        if surf.is_none() {
                            let sj = geom.surface(surfind[j] as usize);
                            let sk = geom.surface(surfind[k] as usize);
                            let gradj = sj.calc_gradient(&p);
                            let gradk = sk.calc_gradient(&p);
                            let hessej = sj.calc_hesse(&p);
                            let hessek = sk.calc_hesse(&p);
                            let rhs = Vector([-t * (hessej * t), -t * (hessek * t)]);
                            let t2 = grad_rows(&gradj, &gradk).inverse() * rhs;
                            if locsol.tangential_solid3(prims, &p, &t, &t2, &mut surfind2, ideps * geomsize).is_none() {
                                continue;
                            }
                            let mut surfind2_aux = surfind2.clone();
                            geom.independent_surface_indices(&mut surfind2_aux);
                            let mut ok = true;
                            if !surfind2_aux.contains(&rep_surfind[j]) || !surfind2_aux.contains(&rep_surfind[k]) {
                                ok = false;
                            }
                            let mut cnt_tang_faces = 0;
                            for &s2 in &surfind2 {
                                let nv = geom.surface(s2 as usize).normal_vector(&p);
                                let m1 = t.cross(&nv);
                                let m2 = -m1;
                                locsol.tangential_edge_solid(prims, &p, &t, &t2, &m1, &mut surfind3, ideps * geomsize);
                                let isface1 = surfind3.contains(&s2);
                                locsol.tangential_edge_solid(prims, &p, &t, &t2, &m2, &mut surfind3, ideps * geomsize);
                                let isface2 = surfind3.contains(&s2);
                                if isface1 != isface2 {
                                    cnt_tang_faces += 1;
                                }
                            }
                            if cnt_tang_faces < 1 {
                                ok = false;
                            }
                            if !ok {
                                continue;
                            }
                        }
                        let mut isedge =
                            locsol.vector_in(prims, &p, &t, 1e-6) && !locsol.vector_strict_in(prims, &p, &t, 1e-6);
                        if isedge {
                            let mut cnts = 0;
                            for nm in &normalvecs {
                                if (*nm * t).abs() > 1e-6 {
                                    continue;
                                }
                                let s = nm.cross(&t);
                                let isface = locsol.vec_in_solid2(prims, &p, &t, &s, 1e-6 * geomsize)
                                    == InSolid::Intersect
                                    || locsol.vec_in_solid2(prims, &p, &t, &(-s), 1e-6 * geomsize)
                                        == InSolid::Intersect;
                                if isface {
                                    cnts += 1;
                                }
                            }
                            if cnts < 2 {
                                isedge = false;
                            }
                        }
                        if !isedge {
                            continue;
                        }
                        let searchradius = 1e-4 * geomsize;
                        let sr = Vec3::new(searchradius, searchradius, searchradius);
                        let locsearch = searchtree.get_intersecting(&(apoints[i].p - sr), &(apoints[i].p + sr));
                        let mut spi = None;
                        for &m in &locsearch {
                            let sp = &specpoints[m as usize];
                            if dist2(&sp.p, &apoints[i].p) < sqr(1e-8 * geomsize) && (sp.v - t).length2() < 1e-8 {
                                spi = Some(m as usize);
                                break;
                            }
                        }
                        let spi = match spi {
                            Some(s) => s,
                            None => {
                                specpoints.push(SpecialPoint::default());
                                let s = specpoints.len() - 1;
                                specpoint2point.push(i);
                                searchtree.insert(&apoints[i].p, s as i32);
                                s
                            }
                        };
                        let sp = &mut specpoints[spi];
                        if !sp.unconditional {
                            sp.p = apoints[i].p;
                            sp.v = t;
                            if num_indep_surfs >= 3 {
                                sp.unconditional = true;
                            }
                            sp.s1 = rep_surfind[j];
                            sp.s2 = rep_surfind[k];
                            sp.s1_orig = surfind[j];
                            sp.s2_orig = surfind[k];
                            sp.layer = apoints[i].layer;
                            if geom.userpoints.iter().any(|up| dist(&up.p, &apoints[i].p) < 1e-8 * geomsize) {
                                sp.unconditional = true;
                            }
                            if geom.identpoints.iter().any(|ip| dist(ip, &apoints[i].p) < 1e-8 * geomsize) {
                                sp.unconditional = true;
                            }
                        }
                    }
                }
            }
        }
        let mut uncond = vec![false; apoints.len()];
        for (sp, &pi) in specpoints.iter().zip(&specpoint2point) {
            if sp.unconditional {
                uncond[pi] = true;
            }
        }
        for (sp, &pi) in specpoints.iter_mut().zip(&specpoint2point) {
            sp.unconditional = uncond[pi];
        }
        specpoints
    }
}

/// `QuickSortPair`: sorts `data` and permutes `index` alike.
fn quick_sort_pair<S>(data: &mut [f64], index: &mut [S]) {
    fn rec<S>(data: &mut [f64], index: &mut [S], left: usize, right: usize) {
        let mut i = left as isize;
        let mut j = right as isize;
        let midval = data[(left + right) / 2];
        loop {
            while data[i as usize] < midval {
                i += 1;
            }
            while midval < data[j as usize] {
                j -= 1;
            }
            if i <= j {
                data.swap(i as usize, j as usize);
                index.swap(i as usize, j as usize);
                i += 1;
                j -= 1;
            }
            if i > j {
                break;
            }
        }
        if (left as isize) < j {
            rec(data, index, left, j as usize);
        }
        if i < right as isize {
            rec(data, index, i as usize, right);
        }
    }
    if data.len() > 1 {
        let n = data.len() - 1;
        rec(data, index, 0, n);
    }
}

fn cross_point_newton_convergence(
    f1: &dyn Surface,
    f2: &dyn Surface,
    f3: &dyn Surface,
    b: &netgen_gprim::BoxSphere<3>,
) -> bool {
    let p = *b.center();
    let mut jacobi: Mat<3, 3> = Mat::splat(0.0);
    for (r, f) in [f1, f2, f3].iter().enumerate() {
        let g = f.calc_gradient(&p);
        for c in 0..3 {
            jacobi[(r, c)] = g[c];
        }
    }
    if jacobi.det().abs() > 1e-8 {
        let gamma = f1.hesse_norm() + f2.hesse_norm() + f3.hesse_norm();
        if gamma == 0.0 {
            return true;
        }
        let inv = jacobi.inverse();
        let rs = Vec3::new(f1.calc_function_value(&p), f2.calc_function_value(&p), f3.calc_function_value(&p));
        let x = inv * rs;
        let mut beta = 0.0;
        for i in 0..3 {
            let mut sum = 0.0;
            for j in 0..3 {
                sum += inv[(i, j)].abs();
            }
            if sum > beta {
                beta = sum;
            }
        }
        let eta = x.length();
        return beta * gamma * eta < 0.1 && 2.0 > b.diam() * beta * gamma;
    }
    false
}

fn cross_point_newton(f1: &dyn Surface, f2: &dyn Surface, f3: &dyn Surface, p: &mut Point3) {
    let mut i = 10;
    while i > 0 {
        i -= 1;
        let rs = Vec3::new(f1.calc_function_value(p), f2.calc_function_value(p), f3.calc_function_value(p));
        let g1 = f1.calc_gradient(p);
        let g2 = f2.calc_gradient(p);
        let g3 = f3.calc_gradient(p);
        let mut mat: Mat<3, 3> = Mat::splat(0.0);
        for j in 0..3 {
            mat[(0, j)] = g1[j];
            mat[(1, j)] = g2[j];
            mat[(2, j)] = g3[j];
        }
        let sol = mat.solve(&rs);
        if sol.length2() < 1e-24 && i > 1 {
            i = 1;
        }
        *p -= sol;
    }
}

fn edge_newton_convergence(f1: &dyn Surface, f2: &dyn Surface, p: &Point3) -> bool {
    let g1 = f1.calc_gradient(p);
    let g2 = f2.calc_gradient(p);
    if sqr(g1 * g2) < (1.0 - 1e-8) * g1.length2() * g2.length2() {
        let mut gamma = f1.hesse_norm() + f2.hesse_norm();
        if gamma < 1e-32 {
            return true;
        }
        gamma = sqr(gamma);
        let inv = grad_rows(&g1, &g2).inverse();
        let vrs = Vector([f1.calc_function_value(p), f2.calc_function_value(p)]);
        let sol = inv * vrs;
        let mut beta = 0.0;
        for i in 0..3 {
            for j in 0..2 {
                beta += inv[(i, j)] * inv[(i, j)];
            }
        }
        let eta = sol.length2();
        return beta * gamma * eta < 0.01;
    }
    false
}

fn edge_newton(f1: &dyn Surface, f2: &dyn Surface, p: &mut Point3) {
    let mut i = 10;
    while i > 0 {
        i -= 1;
        let vrs = Vector([f1.calc_function_value(p), f2.calc_function_value(p)]);
        let g1 = f1.calc_gradient(p);
        let g2 = f2.calc_gradient(p);
        let sol = grad_rows(&g1, &g2).inverse() * vrs;
        if sol.length2() < 1e-24 && i > 1 {
            i = 1;
        }
        *p -= sol;
    }
}

fn is_edge_extremal_point(f1: &dyn Surface, f2: &dyn Surface, p: &Point3, rad: f64) -> Option<Point3> {
    let g1 = f1.calc_gradient(p);
    let g2 = f2.calc_gradient(p);
    let mut t = g1.cross(&g2);
    t.normalize();
    let mut p1 = *p + rad * t;
    let mut p2 = *p - rad * t;
    edge_newton(f1, f2, &mut p1);
    edge_newton(f1, f2, &mut p2);
    let mut t1 = f1.calc_gradient(&p1).cross(&f2.calc_gradient(&p1));
    t1.normalize();
    let mut t2 = f1.calc_gradient(&p2).cross(&f2.calc_gradient(&p2));
    t2.normalize();
    let val = 1e-8 * rad * rad;
    for j in 0..3 {
        if t1[j] * t2[j] < -val {
            let mut pp = *p;
            extremal_point_newton(f1, f2, j + 1, &mut pp);
            return Some(pp);
        }
    }
    None
}

fn extremal_point_newton(f1: &dyn Surface, f2: &dyn Surface, dir: usize, p: &mut Point3) {
    let mut x = Vec3::new(0., 0., 0.);
    let mut i = 50;
    while i > 0 {
        i -= 1;
        let rs0 = f1.calc_function_value(p);
        let rs1 = f2.calc_function_value(p);
        let g1 = f1.calc_gradient(p);
        let g2 = f2.calc_gradient(p);
        let h1 = f1.calc_hesse(p);
        let h2 = f2.calc_hesse(p);
        let v = g1.cross(&g2);
        let rs = Vec3::new(rs0, rs1, v[dir - 1]);
        let mut jacobi: Mat<3, 3> = Mat::splat(0.0);
        for c in 0..3 {
            jacobi[(0, c)] = g1[c];
            jacobi[(1, c)] = g2[c];
        }
        let (y1, y2) = match dir {
            1 => (Vec3::new(0., g2[2], -g2[1]), Vec3::new(0., -g1[2], g1[1])),
            2 => (Vec3::new(-g2[2], 0., g2[0]), Vec3::new(g1[2], 0., -g1[0])),
            _ => (Vec3::new(g2[1], -g2[0], 0.), Vec3::new(-g1[1], g1[0], 0.)),
        };
        let y = h1 * y1 + h2 * y2;
        for c in 0..3 {
            jacobi[(2, c)] = y[c];
        }
        x = jacobi.solve(&rs);
        if x.length2() < 1e-24 && i > 1 {
            i = 1;
        }
        let mut minval = rs.length2();
        let mut minfac = 1.0;
        let startval = minval;
        let mut fac = 1.0;
        while fac > 1e-7 {
            let testpoint = *p - fac * x;
            let rs0 = f1.calc_function_value(&testpoint);
            let rs1 = f2.calc_function_value(&testpoint);
            let g1 = f1.calc_gradient(&testpoint);
            let g2 = f2.calc_gradient(&testpoint);
            let v = g1.cross(&g2);
            let rs = Vec3::new(rs0, rs1, v[dir - 1]);
            let val = rs.length2();
            if val < minval {
                minfac = fac;
                if val < 0.5 * startval {
                    break;
                }
                minval = val;
            }
            fac *= 0.6;
        }
        *p -= minfac * x;
    }
    let _ = x;
}

/// Cross point of three planes (`ComputeCrossPoints (Plane*, Plane*, Plane*)`).
fn compute_cross_points_planes(p1: &dyn Surface, p2: &dyn Surface, p3: &dyn Surface) -> Vec<Point3> {
    let p0 = Point3::new(0., 0., 0.);
    let mut mat: Mat<3, 3> = Mat::splat(0.0);
    let mut rhs = Vec3::new(0., 0., 0.);
    for (i, pl) in [p1, p2, p3].iter().enumerate() {
        let val = pl.calc_function_value(&p0);
        let hvec = pl.calc_gradient(&p0);
        for j in 0..3 {
            mat[(i, j)] = hvec[j];
        }
        rhs[i] = -val;
    }
    if mat.det().abs() > 1e-8 {
        let sol = mat.solve(&rhs);
        return vec![sol.to_point()];
    }
    Vec::new()
}

fn quadric_line_points(quadric: &dyn Surface, p: Point3, t: Vec3) -> Vec<Point3> {
    let quad_a = quadric.calc_function_value(&p);
    let quad_b = quadric.calc_gradient(&p);
    let quad_c = quadric.calc_hesse(&p);
    let a = quad_a;
    let b = quad_b * t;
    let c = (0.5 * t) * (quad_c * t);
    let mut disc = b * b - 4. * a * c;
    if disc > 1e-10 * b.abs() {
        disc = disc.sqrt();
        let s1 = (-b - disc) / (2. * c);
        let s2 = (-b + disc) / (2. * c);
        return vec![p + s1 * t, p + s2 * t];
    }
    Vec::new()
}

/// `ComputeCrossPoints (Plane*, Plane*, QuadraticSurface*)`
fn compute_cross_points_planes_quadric(p1: &dyn Surface, p2: &dyn Surface, quadric: &dyn Surface) -> Vec<Point3> {
    let p0 = Point3::new(0., 0., 0.);
    let mut mat: Mat<2, 3> = Mat::splat(0.0);
    let mut rhs = Vector([0.0; 2]);
    for (i, pl) in [p1, p2].iter().enumerate() {
        let val = pl.calc_function_value(&p0);
        let hvec = pl.calc_gradient(&p0);
        for j in 0..3 {
            mat[(i, j)] = hvec[j];
        }
        rhs[i] = -val;
    }
    let sol = mat.inverse() * rhs;
    let t = mat.row(0).cross(&mat.row(1));
    if t.length() > 1e-8 {
        return quadric_line_points(quadric, sol.to_point(), t);
    }
    Vec::new()
}

/// `ComputeCrossPoints (Sphere*, Sphere*, Sphere*)`
fn compute_cross_points_spheres(s1: &Sphere, s2: &Sphere, s3: &Sphere) -> Vec<Point3> {
    let (c1, c2, c3) = (s1.center(), s2.center(), s3.center());
    let (r1, r2, r3) = (s1.radius(), s2.radius(), s3.radius());
    let a1 = c2 - c1;
    let b1 = 0.5 * (sqr(r1) - sqr(r2) - c1.to_vector().length2() + c2.to_vector().length2());
    let a2 = c3 - c1;
    let b2 = 0.5 * (sqr(r1) - sqr(r3) - c1.to_vector().length2() + c3.to_vector().length2());
    let mat = grad_rows(&a1, &a2);
    let rhs = Vector([b1, b2]);
    let sol = mat.inverse() * rhs;
    let t = mat.row(0).cross(&mat.row(1));
    if t.length() > 1e-8 {
        return quadric_line_points(s1, sol.to_point(), t);
    }
    Vec::new()
}

fn extremal_line_points(quad_a: f64, quad_b: Vec3, quad_c: &Mat<3, 3>, sol: Vec3, t: Vec3) -> Vec<Point3> {
    let a = quad_a + quad_b * sol + sol * (*quad_c * sol);
    let b = quad_b * t + 2. * (sol * (*quad_c * t));
    let c = t * (*quad_c * t);
    if c.abs() > 1e-32 {
        let mut disc = sqr(0.5 * b / c) - a / c;
        if disc > 0.0 {
            disc = disc.sqrt();
            let alpha1 = -0.5 * b / c + disc;
            let alpha2 = -0.5 * b / c - disc;
            return vec![(sol + alpha1 * t).to_point(), (sol + alpha2 * t).to_point()];
        }
    }
    Vec::new()
}

fn half_hesse(s: &dyn Surface, p: &Point3) -> Mat<3, 3> {
    let mut quad_c = s.calc_hesse(p);
    for i in 0..3 {
        for j in 0..3 {
            quad_c[(i, j)] *= 0.5;
        }
    }
    quad_c
}

/// `ComputeExtremalPoints (Plane*, QuadraticSurface*)`
fn compute_extremal_points_plane_quadric(plane: &dyn Surface, quadric: &dyn Surface) -> Vec<Point3> {
    let mut pts = Vec::new();
    let p0 = Point3::new(0., 0., 0.);
    let plane_a = plane.calc_function_value(&p0);
    let plane_b = plane.calc_gradient(&p0);
    let quad_a = quadric.calc_function_value(&p0);
    let quad_b = quadric.calc_gradient(&p0);
    let quad_c = half_hesse(quadric, &p0);
    for dir in 0..3 {
        let mut ei = Vec3::new(0., 0., 0.);
        ei[dir] = 1.0;
        let v1 = plane_b.cross(&ei);
        let g2v1_c = v1 * quad_b;
        let g2v1_l = 2.0 * (quad_c * v1);
        let mat = grad_rows(&plane_b, &g2v1_l);
        let rhs = Vector([-plane_a, -g2v1_c]);
        let t = plane_b.cross(&g2v1_l);
        if t.length2() > 0.0 {
            let sol = mat.inverse() * rhs;
            pts.extend(extremal_line_points(quad_a, quad_b, &quad_c, sol, t));
        }
    }
    pts
}

/// `ComputeExtremalPoints (Sphere*, Sphere*)`
fn compute_extremal_points_spheres(s1: &Sphere, s2: &Sphere) -> Vec<Point3> {
    let (c1, c2) = (s1.center(), s2.center());
    let (r1, r2) = (s1.radius(), s2.radius());
    let v12 = c2 - c1;
    let a1 = v12;
    let b1 = 0.5 * (sqr(r1) - sqr(r2) - c1.to_vector().length2() + c2.to_vector().length2());
    let mut dir = 0;
    for j in 1..3 {
        if v12[j].abs() < v12[dir].abs() {
            dir = j;
        }
    }
    let mut ei = Vec3::new(0., 0., 0.);
    ei[dir] = 1.0;
    let a2 = v12.cross(&ei);
    let b2 = c1.to_vector() * a2;
    let p0 = Point3::new(0., 0., 0.);
    let quad_a = s1.calc_function_value(&p0);
    let quad_b = s1.calc_gradient(&p0);
    let quad_c = half_hesse(s1, &p0);
    let mat = grad_rows(&a1, &a2);
    let rhs = Vector([b1, b2]);
    let t = a1.cross(&a2);
    if t.length2() > 0.0 {
        let sol = mat.inverse() * rhs;
        return extremal_line_points(quad_a, quad_b, &quad_c, sol, t);
    }
    Vec::new()
}

/// `ComputeExtremalPoints (RevolutionFace*, RevolutionFace*)`: the
/// extremal points of the circle where two faces of one revolution meet;
/// `None` if they are not adjacent faces of one revolution.
fn compute_extremal_points_revolutions(rev1: &RevolutionFace, rev2: &RevolutionFace, size: f64) -> Option<Vec<Point3>> {
    if dist2(&rev1.p0(), &rev2.p0()) > 1e-20 * sqr(size) {
        return None;
    }
    if (rev1.axis() - rev2.axis()).length2() > 1e-16 {
        return None;
    }
    let p1s = rev1.spline().start_pi().p;
    let p1e = rev1.spline().end_pi().p;
    let p2s = rev2.spline().start_pi().p;
    let p2e = rev2.spline().end_pi().p;
    let p2d = if dist2(&p1s, &p2e) < 1e-20 * sqr(size) {
        p1s
    } else if dist2(&p1e, &p2s) < 1e-20 * sqr(size) {
        p1e
    } else {
        return None;
    };
    let center = rev1.p0() + p2d[0] * rev1.axis();
    let n = rev1.axis();
    let mut pts = Vec::new();
    for i in 0..3 {
        let lam1 = -n[i] / n.length2();
        let mut ei = Vec3::new(0., 0., 0.);
        ei[i] = 1.0;
        let fac = 1. - sqr(n[i]) / n.length2();
        if fac > 1e-10 {
            let lam2 = 1. / (2. * p2d[1]) * fac.sqrt();
            pts.push(center - 1.0 / (2. * lam2) * (ei + lam1 * n));
            pts.push(center + 1.0 / (2. * lam2) * (ei + lam1 * n));
        }
    }
    Some(pts)
}
