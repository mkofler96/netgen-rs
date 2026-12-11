//! Triangle approximation of CSG geometries for visualization
//! (`triapprox.cpp`, `CSGeometry::CalcTriangleApproximation` and
//! `RefineTriangleApprox`, the surfaces' `GetTriangleApproximation`).

use std::rc::Rc;

use netgen_gprim::bbox::{BBox, BoxSphere};
use netgen_gprim::{Point3, Vec3};

use crate::csgeom::CsGeometry;
use crate::solid::Solid;

/// A triangle of a [`TriangleApproximation`] (`TATriangle`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaTriangle {
    /// The surface.
    pub surfind: i32,
    /// The points (0-based).
    pub pi: [i32; 3],
}

impl TaTriangle {
    /// A triangle on surface `si`.
    pub fn new(si: i32, p1: i32, p2: i32, p3: i32) -> Self {
        Self { surfind: si, pi: [p1, p2, p3] }
    }
}

/// A triangulated approximation of surfaces (`TriangleApproximation`).
#[derive(Clone, Debug, Default)]
pub struct TriangleApproximation {
    /// Points.
    pub points: Vec<Point3>,
    /// Normals at the points (filled by the geometry's approximation).
    pub normals: Vec<Vec3>,
    /// Triangles.
    pub trigs: Vec<TaTriangle>,
}

impl TriangleApproximation {
    /// Appends a point, returning its number (`AddPoint`).
    pub fn add_point(&mut self, p: Point3) -> i32 {
        self.points.push(p);
        self.points.len() as i32 - 1
    }

    /// Appends a normal (`AddNormal`).
    pub fn add_normal(&mut self, n: Vec3) -> i32 {
        self.normals.push(n);
        self.normals.len() as i32 - 1
    }

    /// Appends a triangle, inverted if `invert` (`AddTriangle`).
    pub fn add_triangle(&mut self, tri: TaTriangle, invert: bool) -> i32 {
        let mut t = tri;
        if invert {
            t.pi.swap(1, 2);
        }
        self.trigs.push(t);
        self.trigs.len() as i32 - 1
    }

    /// Removes the points of no triangle (`RemoveUnusedPoints`).
    pub fn remove_unused_points(&mut self) {
        let np = self.points.len();
        let mut used = vec![false; np];
        for t in &self.trigs {
            for &p in &t.pi {
                used[p as usize] = true;
            }
        }
        let mut map = vec![0i32; np];
        let mut cnt = 0;
        for i in 0..np {
            if used[i] {
                map[i] = cnt;
                cnt += 1;
            }
        }
        for t in &mut self.trigs {
            for p in &mut t.pi {
                *p = map[*p as usize];
            }
        }
        for i in 0..np {
            if used[i] {
                self.points[map[i] as usize] = self.points[i];
                self.normals[map[i] as usize] = self.normals[i];
            }
        }
        self.points.truncate(cnt as usize);
        self.normals.truncate(cnt as usize);
    }
}

/// The `(n+1) x (n+1)` grid triangles of the parametric approximations.
pub(crate) fn grid_triangles(tas: &mut TriangleApproximation, n: i32) {
    for j in 0..n {
        for i in 0..n {
            let pi = i + (n + 1) * j;
            tas.add_triangle(TaTriangle::new(0, pi, pi + 1, pi + n + 2), false);
            tas.add_triangle(TaTriangle::new(0, pi, pi + n + 2, pi + n + 1), false);
        }
    }
}

fn box_of(points: &[Point3]) -> BoxSphere<3> {
    let mut bb = BBox::from_point(points[0]);
    for p in &points[1..] {
        bb.add(p);
    }
    let mut b = BoxSphere::new(bb);
    b.increase(1e-6);
    b.calc_diam_center();
    b
}

impl CsGeometry {
    /// The triangle approximation of each top level object
    /// (`CalcTriangleApproximation`): the surfaces' approximations cut to
    /// the objects, triangles crossing a second smooth surface cut at it.
    pub fn calc_triangle_approximation(&mut self, detail: f64, facets: f64) -> Vec<TriangleApproximation> {
        let ntlo = self.toplevelobjects.len();
        let mut result = Vec::with_capacity(ntlo);
        let bbox = *self.bounding_box();
        for i in 0..ntlo {
            let sol = self.toplevelobjects[i].solid.clone();
            let surf = self.toplevelobjects[i].surface;
            sol.calc_surface_inverse(&mut self.prims);
            let mut tams = TriangleApproximation::default();
            for j in 0..self.n_surf() {
                if surf.is_some_and(|s| s != j) {
                    continue;
                }
                let mut tas = TriangleApproximation::default();
                self.surface(j).triangle_approximation(&mut tas, &bbox, facets);
                let oldnp = tams.points.len() as i32;
                if tas.points.is_empty() {
                    continue;
                }
                for k in 0..tas.points.len() {
                    tams.add_point(tas.points[k]);
                    let s = self.surface(j);
                    let mut n = s.normal_vector(&tas.points[k]);
                    n.normalize();
                    if s.data().inverse {
                        n *= -1.0;
                    }
                    tams.add_normal(n);
                }
                let surfbox = box_of(&tas.points);
                let Some(surflocsol) = sol.reduced_solid(&self.prims, &surfbox) else { continue };
                for tri in &tas.trigs {
                    let b = box_of(&[
                        tas.points[tri.pi[0] as usize],
                        tas.points[tri.pi[1] as usize],
                        tas.points[tri.pi[2] as usize],
                    ]);
                    if let Some(locsol) = surflocsol.reduced_solid(&self.prims, &b) {
                        let tria = TaTriangle::new(j as i32, tri.pi[0] + oldnp, tri.pi[1] + oldnp, tri.pi[2] + oldnp);
                        self.refine_triangle_approx(&locsol, j as i32, &b, detail, &tria, &mut tams);
                    }
                }
            }
            tams.remove_unused_points();
            result.push(tams);
        }
        result
    }

    /// `RefineTriangleApprox`: keeps triangles on one surface, cuts those
    /// crossing a second, nearly flat surface; others are dropped.
    fn refine_triangle_approx(
        &mut self,
        locsol: &Rc<Solid>,
        surfind: i32,
        b: &BoxSphere<3>,
        detail: f64,
        tria: &TaTriangle,
        tams: &mut TriangleApproximation,
    ) {
        self.reduce_solid(locsol, b);
        let lsurfi = locsol.surface_indices(&self.prims);
        self.unreduce_solid(locsol);
        let Some(surfii) = lsurfi.iter().position(|&s| s == surfind) else { return };
        let mut surfused = vec![false; self.n_surf()];
        let mut cntindep = 0;
        for &s in &lsurfi {
            let linkto = self.surface_class_representant(s) as usize;
            if !surfused[linkto] {
                surfused[linkto] = true;
                cntindep += 1;
            }
        }
        let inverse = self.surface(surfind as usize).data().inverse;
        if cntindep == 1 {
            tams.add_triangle(*tria, false);
            return;
        }
        if cntindep == 2 && self.cut_at_second_surface(locsol, surfind, surfii, &lsurfi, b, inverse, tria, tams) {
            return;
        }
        // bisection
        if b.diam() < detail {
            return;
        }
        let mut pinds = [0i32; 6];
        pinds[..3].copy_from_slice(&tria.pi);
        const BETWEEN: [[usize; 3]; 3] = [[0, 1, 5], [0, 2, 4], [1, 2, 3]];
        for bt in &BETWEEN {
            let mut newp = netgen_gprim::point::center2(
                &tams.points[tria.pi[bt[0]] as usize],
                &tams.points[tria.pi[bt[1]] as usize],
            );
            let s = self.surface(surfind as usize);
            s.project(&mut newp);
            let mut n = s.normal_vector(&newp);
            pinds[bt[2]] = tams.add_point(newp);
            if inverse {
                n *= -1.0;
            }
            tams.add_normal(n);
        }
        const SUB: [[usize; 3]; 4] = [[0, 5, 4], [5, 1, 3], [4, 3, 2], [3, 4, 5]];
        for t in &SUB {
            let ntri = TaTriangle::new(surfind, pinds[t[0]], pinds[t[1]], pinds[t[2]]);
            let mut bb = BBox::from_point(tams.points[ntri.pi[0] as usize]);
            bb.add(&tams.points[ntri.pi[1] as usize]);
            bb.add(&tams.points[ntri.pi[2] as usize]);
            let mut nbox = BoxSphere::new(bb);
            nbox.increase(1e-8);
            nbox.calc_diam_center();
            if let Some(nsol) = locsol.reduced_solid(&self.prims, &nbox) {
                self.refine_triangle_approx(&nsol, surfind, &nbox, detail, &ntri, tams);
            }
        }
    }

    /// The two-surface case of `RefineTriangleApprox`: if the other
    /// surface is flat enough, the triangle is cut at it; `false` to
    /// bisect instead.
    #[allow(clippy::too_many_arguments)]
    fn cut_at_second_surface(
        &self,
        locsol: &Rc<Solid>,
        surfind: i32,
        surfii: usize,
        lsurfi: &[i32],
        b: &BoxSphere<3>,
        inverse: bool,
        tria: &TaTriangle,
        tams: &mut TriangleApproximation,
    ) -> bool {
        let mut otherind = -1;
        for (i, &s) in lsurfi.iter().enumerate() {
            if i != surfii && !self.identic_used(s, surfind) {
                otherind = s;
            }
        }
        // upstream reads surface -1 when all others are identic
        if otherind < 0 {
            return false;
        }
        let kappa = self.surface(otherind as usize).max_curvature();
        if kappa * b.diam() >= 0.1 {
            return false;
        }
        const BETWEEN: [[usize; 3]; 3] = [[1, 2, 3], [0, 2, 4], [0, 1, 5]];
        let mut pnums = [-1i32; 6];
        let mut onsurface = [false; 3];
        for j in 0..3 {
            let pi = tria.pi[j];
            pnums[j] = pi;
            let p = tams.points[pi as usize];
            onsurface[j] = !locsol.is_strict_in(&self.prims, &p, 1e-6) && locsol.is_in(&self.prims, &p, 1e-6);
        }
        for j in 0..3 {
            let [lpi1, lpi2, lpin] = BETWEEN[j];
            if onsurface[lpi1] == onsurface[lpi2] {
                pnums[lpin] = -1;
                continue;
            }
            let p1 = tams.points[pnums[lpi1] as usize];
            let p2 = tams.points[pnums[lpi2] as usize];
            let other = self.surface(otherind as usize);
            let f1 = other.calc_function_value(&p1);
            let f2 = other.calc_function_value(&p2);
            let mut pn = if (f1 - f2).abs() > 1e-20 {
                let l2 = -f1 / (f2 - f1);
                let l1 = f2 / (f2 - f1);
                Point3::new(l1 * p1[0] + l2 * p2[0], l1 * p1[1] + l2 * p2[1], l1 * p1[2] + l2 * p2[2])
            } else {
                p1
            };
            pnums[lpin] = tams.add_point(pn);
            let s = self.surface(surfind as usize);
            s.project(&mut pn);
            let mut n = s.normal_vector(&pn);
            if inverse {
                n *= -1.0;
            }
            tams.add_normal(n);
        }
        let mut vcase = 0;
        if onsurface[0] {
            vcase += 1;
        }
        if onsurface[1] {
            vcase += 2;
        }
        if onsurface[2] {
            vcase += 4;
        }
        const TRIAS: [[usize; 6]; 8] = [
            [0, 0, 0, 0, 0, 0],
            [1, 6, 5, 0, 0, 0],
            [2, 4, 6, 0, 0, 0],
            [1, 2, 4, 1, 4, 5],
            [3, 5, 4, 0, 0, 0],
            [1, 6, 4, 1, 4, 3],
            [2, 3, 6, 3, 5, 6],
            [1, 2, 3, 0, 0, 0],
        ];
        const NTRIAS: [usize; 4] = [0, 1, 2, 1];
        let nvis = onsurface.iter().filter(|&&o| o).count();
        for j in 0..NTRIAS[nvis] {
            let t = &TRIAS[vcase];
            let ntria =
                TaTriangle::new(tria.surfind, pnums[t[3 * j] - 1], pnums[t[3 * j + 1] - 1], pnums[t[3 * j + 2] - 1]);
            tams.add_triangle(ntria, false);
        }
        true
    }
}
