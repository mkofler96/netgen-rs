//! The element containing a point and its local coordinates
//! (`meshclass.cpp`: `BuildElementSearchTree`, `GetElementOfPoint`,
//! `GetSurfaceElementOfPoint`, `PointContainedIn2DElement`,
//! `PointContainedIn3DElement` and the uncurved fallback), for straight
//! and curved meshes.
//!
//! Upstream keeps the search trees in the mesh and rebuilds them when its
//! time stamp changes; here a [`PointSearch`] borrows the mesh and holds
//! them, so the mesh cannot change while it lives.

use netgen_gprim::geom3d::solve_linear_system;
use netgen_gprim::{BBox, BoxTree, Inverse, Mat, Point2, Point3, Vec2, Vec3};
use netgen_mesh::index::SurfaceElementIndex;
use netgen_mesh::{ElementType, Mesh};

use crate::curvedelems::{element_ndof, CurvedEvaluator, Topo};

/// Point location in a mesh with an up-to-date topology numbering.
pub struct PointSearch<'m> {
    mesh: &'m Mesh,
    topo: Topo,
    face2sel: Vec<Option<usize>>,
    vol_tree: Option<BoxTree<3, usize>>,
    surf_tree: Option<BoxTree<3, usize>>,
    maps: Option<ElementMaps<'m>>,
}

/// A volume element map: point and Jacobian of element `ei` at `xi`.
pub type VolumeMap<'m> = Box<dyn Fn(usize, [f64; 3]) -> (Point3, [[f64; 3]; 3]) + 'm>;

/// A surface element map: point and Jacobian of element `sei` at `xi`.
pub type SurfaceMap<'m> = Box<dyn Fn(usize, [f64; 2]) -> (Point3, [[f64; 2]; 3]) + 'm>;

/// Element maps replacing the mesh's own curved elements, as after hp
/// refinement, where upstream evaluates through the coarse mesh.
pub struct ElementMaps<'m> {
    /// Point and Jacobian of volume element `ei` at `xi`.
    pub element: VolumeMap<'m>,
    /// Point and Jacobian of surface element `sei` at `xi`.
    pub surface: SurfaceMap<'m>,
    /// Is volume element `ei` curved?
    pub element_curved: Box<dyn Fn(usize) -> bool + 'm>,
    /// Is surface element `sei` curved?
    pub surface_curved: Box<dyn Fn(usize) -> bool + 'm>,
}

fn valid_bar_coord(lami: &[f64; 3], eps: f64) -> bool {
    lami[0] <= 1.0 + eps
        && lami[0] >= 0.0 - eps
        && lami[1] <= 1.0 + eps
        && lami[1] >= 0.0 - eps
        && lami[2] <= 1.0 + eps
        && lami[2] >= 0.0 - eps
}

/// `SolveLinearSystemLS`: the least-squares coefficients of `rhs` in the
/// columns, zero if they are (nearly) dependent.
fn solve_linear_system_ls(col1: &Vec3, col2: &Vec3, rhs: &Vec3) -> Vec2 {
    let a11 = *col1 * *col1;
    let a12 = *col1 * *col2;
    let a22 = *col2 * *col2;
    let det = a11 * a22 - a12 * a12;
    if det * det <= 1e-24 * a11 * a22 {
        return Vec2::new(0.0, 0.0);
    }
    let (r0, r1) = (*col1 * *rhs, *col2 * *rhs);
    Vec2::new((a22 * r0 - a12 * r1) / det, (-a12 * r0 + a11 * r1) / det)
}

impl<'m> PointSearch<'m> {
    /// Point location in `mesh` (call [`Mesh::update_topology`] first).
    pub fn new(mesh: &'m Mesh) -> Self {
        let topo = Topo::new(mesh);
        let mut face2sel = vec![None; topo.faces.len()];
        for sei in 0..mesh.surface_elements().len() {
            face2sel[topo.surface_face(mesh, sei)] = Some(sei);
        }
        Self { mesh, topo, face2sel, vol_tree: None, surf_tree: None, maps: None }
    }

    /// Point location with element maps other than the mesh's curving.
    pub fn with_maps(mesh: &'m Mesh, maps: ElementMaps<'m>) -> Self {
        let mut s = Self::new(mesh);
        s.maps = Some(maps);
        s
    }

    fn element_map(&self, ei: usize, xi: [f64; 3]) -> (Point3, [[f64; 3]; 3]) {
        match &self.maps {
            Some(m) => (m.element)(ei, xi),
            None => self.evaluator().element_transformation(ei, xi),
        }
    }

    fn surface_map(&self, sei: usize, xi: [f64; 2]) -> (Point3, [[f64; 2]; 3]) {
        match &self.maps {
            Some(m) => (m.surface)(sei, xi),
            None => self.evaluator().surface_transformation(sei, xi),
        }
    }

    fn evaluator(&self) -> CurvedEvaluator<'_> {
        CurvedEvaluator::with_parts(self.mesh, &self.mesh.curved, &self.topo)
    }

    fn p(&self, pi: netgen_mesh::PointIndex) -> Point3 {
        *self.mesh.points()[pi.idx().expect("point")].point()
    }

    fn is_element_curved(&self, ei: usize) -> bool {
        if let Some(m) = &self.maps {
            return (m.element_curved)(ei);
        }
        let el = &self.mesh.volume_elements()[ei];
        if el.typ() != ElementType::Tet {
            return true;
        }
        let e = self.topo.element_edges(el.typ(), el.pnums());
        let f = self.topo.element_faces(el.typ(), el.pnums());
        element_ndof(&self.mesh.curved, 4, &e, &f) > 4
    }

    fn is_surface_element_curved(&self, sei: usize) -> bool {
        if let Some(m) = &self.maps {
            return (m.surface_curved)(sei);
        }
        let el = &self.mesh.surface_elements()[sei];
        let c = &self.mesh.curved;
        if el.typ() != ElementType::Trig {
            return true;
        }
        if !c.ishighorder {
            return false;
        }
        let mut ndof = 3;
        if c.order > 1 {
            for e in self.topo.element_edges(el.typ(), el.pnums()) {
                ndof += (c.edgecoeffsindex[e + 1] - c.edgecoeffsindex[e]) as usize;
            }
            let f = self.topo.surface_face(self.mesh, sei);
            ndof += (c.facecoeffsindex[f + 1] - c.facecoeffsindex[f]) as usize;
        }
        ndof > 3
    }

    /// Builds the search tree of the volume (`dim` 3) or surface (`dim` 2)
    /// elements, with the boxes enlarged by the curved elements' edge and
    /// face midpoints (`BuildElementSearchTree`).
    pub fn build_element_search_tree(&mut self, dim: i32) {
        if dim < 2 || (dim == 3 && self.vol_tree.is_some()) || (dim == 2 && self.surf_tree.is_some()) {
            return;
        }
        let (pmin, pmax) = self.mesh.get_box(-1);
        let mut bx = BBox::new(pmin, pmax);
        bx.scale(1.2);
        let mut tree = BoxTree::<3, usize>::new(bx.pmin(), bx.pmax());
        if dim == 3 {
            for (ei, el) in self.mesh.volume_elements().iter().enumerate() {
                let mut b = BBox::empty();
                for &pi in el.pnums() {
                    b.add(&self.p(pi));
                }
                if el.is_curved() && self.is_element_curved(ei) {
                    let typ = el.typ();
                    let verts = crate::hprefinement::ref_vertices(typ);
                    for e in typ.edges() {
                        let (a, c) = (verts[e[0] as usize], verts[e[1] as usize]);
                        let lam = 0.5 * (Vec3::new(a[0], a[1], a[2]) + Vec3::new(c[0], c[1], c[2]));
                        b.add(&self.element_map(ei, [lam[0], lam[1], lam[2]]).0);
                    }
                    for f in typ.faces() {
                        let v = |k: i32| {
                            let a = verts[k as usize];
                            Vec3::new(a[0], a[1], a[2])
                        };
                        let mut lam = v(f[0]) + v(f[1]) + v(f[2]);
                        if f[3] != -1 {
                            lam += v(f[3]);
                            lam = 0.25 * lam;
                        } else {
                            lam = (1.0 / 3.0) * lam;
                        }
                        b.add(&self.element_map(ei, [lam[0], lam[1], lam[2]]).0);
                    }
                }
                b.scale(1.2);
                tree.insert(b.pmin(), b.pmax(), ei);
            }
            self.vol_tree = Some(tree);
        } else {
            for (sei, el) in self.mesh.surface_elements().iter().enumerate() {
                let mut b = BBox::empty();
                for &pi in el.pnums() {
                    b.add(&self.p(pi));
                }
                if el.is_curved() && self.is_surface_element_curved(sei) {
                    for lam in [[0.5, 0.0], [0.0, 0.5], [0.5, 0.5], [1.0 / 3.0, 1.0 / 3.0]] {
                        b.add(&self.surface_map(sei, lam).0);
                    }
                    b.scale(1.2);
                }
                tree.insert(b.pmin(), b.pmax(), sei);
            }
            self.surf_tree = Some(tree);
        }
    }

    /// Is `p` in surface element `sei`? Its local coordinates go to
    /// `lami`; with `consider3d` the distance from the element's plane
    /// must be small too (`PointContainedIn2DElement`).
    pub fn point_contained_in_2d_element(&self, p: &Point3, lami: &mut [f64; 3], sei: usize, consider3d: bool) -> bool {
        let eps = 1e-6;
        let el = &self.mesh.surface_elements()[sei];
        if el.typ() == ElementType::Quad {
            let (p1, p2, p3, p4) = (self.p(el[0]), self.p(el[1]), self.p(el[2]), self.p(el[3]));
            let h = self.mesh.hp_info_surface(SurfaceElementIndex::from_usize(sei));
            if h.orderx > 1 || h.hp_elnr != -1 {
                return self.newton_2d(p, lami, sei, Point2::new(0.5, 0.5), true).is_some();
            }
            // X = a + b x + c y + d x y
            let a = p1.to_vector();
            let b = p2.to_vector() - a;
            let c = p4.to_vector() - a;
            let d = p3.to_vector() - a - b - c;
            let pa = p.to_vector() - a;
            let dxb = d[0] * b[1] - d[1] * b[0];
            let dxc = d[0] * c[1] - d[1] * c[0];
            let bxc = b[0] * c[1] - b[1] * c[0];
            let bxpa = b[0] * pa[1] - b[1] * pa[0];
            let cxpa = c[0] * pa[1] - c[1] * pa[0];
            let dxpa = d[0] * pa[1] - d[1] * pa[0];
            lami[2] = 0.0;
            let (d1, d2, d3, d4) = (*p - p1, *p - p2, *p - p3, *p - p4);
            let (l1, l2, l3, l4) = (d1.length2(), d2.length2(), d3.length2(), d4.length2());
            let e2 = eps * eps;
            if l1 < e2 * l2 && l1 < e2 * l3 && l1 < e2 * l4 {
                lami[0] = 0.0;
                lami[1] = 0.0;
                return true;
            } else if l2 < e2 * l1 && l2 < e2 * l3 && l2 < e2 * l4 {
                lami[0] = 1.0;
                lami[1] = 0.0;
                return true;
            } else if l3 < e2 * l1 && l3 < e2 * l2 && l3 < e2 * l4 {
                lami[0] = 1.0;
                lami[1] = 1.0;
                return true;
            } else if l4 < e2 * l1 && l4 < e2 * l2 && l4 < e2 * l3 {
                lami[0] = 0.0;
                lami[1] = 1.0;
                return true;
            } else if d.length2() < e2 * b.length2() && d.length2() < e2 * c.length2() {
                let sol = solve_linear_system_ls(&b, &c, &(p.to_vector() - a));
                lami[0] = sol[0];
                lami[1] = sol[1];
                return valid_bar_coord(lami, eps);
            } else if dxc.abs() < e2 {
                lami[1] = -bxpa / (dxpa - bxc);
                lami[0] = (dxpa - dxc * lami[1]) / dxb;
                return valid_bar_coord(lami, eps);
            } else if dxb.abs() < e2 {
                lami[0] = -cxpa / (dxpa + bxc);
                lami[1] = (dxpa - dxb * lami[0]) / dxc;
                return valid_bar_coord(lami, eps);
            } else if dxb.abs() >= dxc.abs() {
                let c1 = (bxc - dxpa) / dxc;
                let c2 = -bxpa / dxc;
                let r = c1 * c1 / 4.0 - c2;
                if r.abs() < eps {
                    lami[1] = -c1 / 2.0;
                    lami[0] = (dxpa - dxc * lami[1]) / dxb;
                    return valid_bar_coord(lami, eps);
                }
                if r < 0.0 {
                    return false;
                }
                lami[1] = -c1 / 2.0 + r.sqrt();
                lami[0] = (dxpa - dxc * lami[1]) / dxb;
                if valid_bar_coord(lami, eps) {
                    return true;
                }
                lami[1] = -c1 / 2.0 - r.sqrt();
                lami[0] = (dxpa - dxc * lami[1]) / dxb;
                return valid_bar_coord(lami, eps);
            } else {
                let c1 = (-bxc - dxpa) / dxb;
                let c2 = -cxpa / dxb;
                let r = c1 * c1 / 4.0 - c2;
                if r.abs() < eps {
                    lami[0] = -c1 / 2.0;
                    lami[1] = (dxpa - dxb * lami[0]) / dxc;
                    return valid_bar_coord(lami, eps);
                }
                if r < 0.0 {
                    return false;
                }
                lami[0] = -c1 / 2.0 + r.sqrt();
                lami[1] = (dxpa - dxb * lami[0]) / dxc;
                if valid_bar_coord(lami, eps) {
                    return true;
                }
                lami[0] = -c1 / 2.0 - r.sqrt();
                lami[1] = (dxpa - dxb * lami[0]) / dxc;
                return valid_bar_coord(lami, eps);
            }
        }

        let (p1, p2, p3) = (self.p(el[0]), self.p(el[1]), self.p(el[2]));
        let col1 = p2 - p1;
        let col2 = p3 - p1;
        let col3 = col1.cross(&col2);
        let rhs = *p - p1;
        // upstream leaves the solution uninitialized for degenerate triangles
        let mut sol = solve_linear_system(&col1, &col2, &col3, &rhs).unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let trig6 = el.typ() == ElementType::Trig6;
        if trig6 || self.is_surface_element_curved(sei) {
            let lam = if trig6 { Point2::new(sol[0], sol[1]) } else { Point2::new(1.0 - sol[0] - sol[1], sol[0]) };
            let Some(lam) = self.newton_2d(p, &mut [0.0; 3], sei, lam, false) else { return false };
            sol[0] = lam[0];
            sol[1] = lam[1];
            if !trig6 {
                sol[2] = sol[0];
                sol[0] = sol[1];
                sol[1] = 1.0 - sol[2] - sol[0];
            }
        }
        if sol[0] >= -eps
            && sol[1] >= -eps
            && sol[0] + sol[1] <= 1.0 + eps
            && (!consider3d || (sol[2] >= -eps && sol[2] <= eps))
        {
            lami[0] = sol[0];
            lami[1] = sol[1];
            lami[2] = sol[2];
            return true;
        }
        false
    }

    /// Newton's method for the surface element's local coordinates of `p`
    /// from `lam`; `None` after 30 steps. For quads (`check_quad`) the
    /// coordinates go to `lami` if they are in the unit square.
    fn newton_2d(
        &self,
        p: &Point3,
        lami: &mut [f64; 3],
        sei: usize,
        mut lam: Point2,
        check_quad: bool,
    ) -> Option<Point2> {
        let eps = 1e-6;
        let mut delta = 1.0;
        let maxits = 30;
        let mut i = 0;
        while delta > 1e-16 && i < maxits {
            let (x, jac) = self.surface_map(sei, [lam[0], lam[1]]);
            let rhs = *p - x;
            let deltalam = Mat::<3, 2>(jac).inverse() * rhs;
            lam += deltalam;
            delta = deltalam.length2();
            i += 1;
        }
        if i == maxits {
            return None;
        }
        if check_quad {
            lami[0] = lam[0];
            lami[1] = lam[1];
            if lami[0] < -eps || lami[0] > 1.0 + eps || lami[1] < -eps || lami[1] > 1.0 + eps {
                return None;
            }
        }
        Some(lam)
    }

    /// Is `p` in volume element `ei`? Newton's method on the (curved)
    /// element map; the local coordinates go to `lami`
    /// (`PointContainedIn3DElement`).
    ///
    /// # Panics
    ///
    /// For element types other than tets, prisms, pyramids and hexes.
    pub fn point_contained_in_3d_element(&self, p: &Point3, lami: &mut [f64; 3], ei: usize, eps: f64) -> bool {
        let typ = self.mesh.volume_elements()[ei].typ();
        let mut lam = match typ {
            ElementType::Tet | ElementType::Tet10 => Point3::splat(0.25),
            ElementType::Prism => Point3::new(0.33, 0.33, 0.5),
            ElementType::Pyramid => Point3::new(0.4, 0.4, 0.2),
            ElementType::Hex => Point3::splat(0.5),
            _ => Point3::splat(0.0),
        };
        let mut delta = 1.0;
        let maxits = 30;
        let mut i = 0;
        while delta > 1e-16 && i < maxits {
            let (x, jac) = self.element_map(ei, [lam[0], lam[1], lam[2]]);
            let rhs = *p - x;
            let deltalam = Mat::<3, 3>(jac).solve(&rhs);
            lam += deltalam;
            delta = deltalam.length2();
            i += 1;
        }
        if i == maxits {
            return false;
        }
        for k in 0..3 {
            lami[k] = lam[k];
        }
        match typ {
            ElementType::Tet | ElementType::Tet10 => {
                lam[0] > -eps && lam[1] > -eps && lam[2] > -eps && lam[0] + lam[1] + lam[2] < 1.0 + eps
            }
            ElementType::Prism | ElementType::Prism15 => {
                lam[0] > -eps && lam[1] > -eps && lam[2] > -eps && lam[2] < 1.0 + eps && lam[0] + lam[1] < 1.0 + eps
            }
            ElementType::Pyramid | ElementType::Pyramid13 => {
                lam[0] > -eps
                    && lam[1] > -eps
                    && lam[2] > -eps
                    && lam[0] + lam[2] < 1.0 + eps
                    && lam[1] + lam[2] < 1.0 + eps
            }
            ElementType::Hex | ElementType::Hex20 => {
                lam[0] > -eps
                    && lam[0] < 1.0 + eps
                    && lam[1] > -eps
                    && lam[1] < 1.0 + eps
                    && lam[2] > -eps
                    && lam[2] < 1.0 + eps
            }
            t => panic!("PointContainedIn3DElement: element type {t:?}"),
        }
    }

    /// Is `p` in the straight tet `ei`? (`PointContainedIn3DElementOld`)
    ///
    /// Only tets are ported: upstream splits other elements into tets
    /// (`GetTets`), here they are never found.
    pub fn point_contained_in_3d_element_old(&self, p: &Point3, lami: &mut [f64; 3], ei: usize, eps: f64) -> bool {
        let el = &self.mesh.volume_elements()[ei];
        if el.typ() != ElementType::Tet {
            return false;
        }
        let (p1, p2, p3, p4) = (self.p(el[0]), self.p(el[1]), self.p(el[2]), self.p(el[3]));
        let mut b = netgen_gprim::Box3d::from_point(&p1);
        b.add_point(&p2);
        b.add_point(&p3);
        b.add_point(&p4);
        if !b.contains(p) {
            return false;
        }
        let Some(sol) = solve_linear_system(&(p2 - p1), &(p3 - p1), &(p4 - p1), &(*p - p1)) else { return false };
        if sol[0] >= -eps && sol[1] >= -eps && sol[2] >= -eps && sol[0] + sol[1] + sol[2] <= 1.0 + eps {
            // local nodes of a tet: (1,0,0), (0,1,0), (0,0,1), (0,0,0)
            let lp = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]
                .map(|v| Point3::new(v[0], v[1], v[2]));
            let pp = lp[0] + sol[0] * (lp[1] - lp[0]) + sol[1] * (lp[2] - lp[0]) + sol[2] * (lp[3] - lp[0]);
            for k in 0..3 {
                lami[k] = pp[k];
            }
            return true;
        }
        false
    }

    fn find_3d(
        &self,
        p: &Point3,
        lami: &mut [f64; 3],
        indices: Option<&[i32]>,
        allowindex: bool,
        tol: f64,
    ) -> Option<usize> {
        let locels: Vec<usize> = match &self.vol_tree {
            Some(t) => t.get_intersecting(p, p),
            None => (0..self.mesh.volume_elements().len()).collect(),
        };
        let skip = |ei: usize| {
            if let Some(ind) = indices.filter(|i| !i.is_empty()) {
                let contained = ind.contains(&self.mesh.volume_elements()[ei].index().nr1());
                (allowindex && !contained) || (!allowindex && contained)
            } else {
                false
            }
        };
        for &ei in &locels {
            if !skip(ei) && self.point_contained_in_3d_element(p, lami, ei, tol) {
                return Some(ei);
            }
        }
        // not found, try the uncurved variant
        locels.into_iter().find(|&ei| !skip(ei) && self.point_contained_in_3d_element_old(p, lami, ei, tol))
    }

    /// The volume element containing `p` and its local coordinates,
    /// optionally only among (or, without `allowindex`, outside) the
    /// domains `indices` (`GetElementOfPoint`); the default `tol` is 1e-4.
    pub fn element_of_point(
        &mut self,
        p: &Point3,
        lami: &mut [f64; 3],
        indices: Option<&[i32]>,
        build_searchtree: bool,
        allowindex: bool,
        tol: f64,
    ) -> Option<usize> {
        if build_searchtree {
            self.build_element_search_tree(3);
        }
        self.find_3d(p, lami, indices, allowindex, tol)
    }

    /// The surface element containing `p` and its local coordinates
    /// (`GetSurfaceElementOfPoint`): through a volume element containing
    /// it first, then among the surface elements.
    pub fn surface_element_of_point(
        &mut self,
        p: &Point3,
        lami: &mut [f64; 3],
        indices: Option<&[i32]>,
        build_searchtree: bool,
        allowindex: bool,
    ) -> Option<usize> {
        if build_searchtree {
            self.build_element_search_tree(2);
        }
        let use_tree = self.surf_tree.is_some();
        let mut vlam = [0.0; 3];
        let mut velement = None;
        if !self.mesh.volume_elements().is_empty() {
            if use_tree {
                self.build_element_search_tree(3);
            }
            let saved = if use_tree { None } else { self.vol_tree.take() };
            velement = self.find_3d(p, &mut vlam, None, allowindex, 1e-4);
            if let Some(t) = saved {
                self.vol_tree = Some(t);
            }
        }
        if let Some(ve) = velement {
            let el = &self.mesh.volume_elements()[ve];
            let fnrs = self.topo.element_faces(el.typ(), el.pnums());
            let faces: Vec<Option<usize>> = fnrs.iter().map(|&f| self.face2sel[f]).collect();
            for (i, face) in faces.iter().enumerate() {
                let Some(sei) = *face else { continue };
                let sel = &self.mesh.surface_elements()[sei];
                if let Some(ind) = indices.filter(|i| !i.is_empty()) {
                    if !ind.contains(&sel.index().nr1()) {
                        continue;
                    }
                }
                if el.typ() == ElementType::Tet {
                    let lam4 = [vlam[0], vlam[1], vlam[2], 1.0 - vlam[0] - vlam[1] - vlam[2]];
                    let face_lam = lam4[i];
                    if face_lam < 1e-5 {
                        // volume point very close to a face: its barycentric coordinates
                        lami[2] = 0.0;
                        for j in 1..3 {
                            for k in 0..4 {
                                if sel[j] == el[k] {
                                    lami[j - 1] = lam4[k] / (1.0 - face_lam);
                                }
                            }
                        }
                        return Some(sei);
                    }
                }
                if self.point_contained_in_2d_element(p, lami, sei, true) {
                    return Some(sei);
                }
            }
        }
        // no face of a volume element, search the surface elements
        let locels: Vec<usize> = match &self.surf_tree {
            Some(t) => t.get_intersecting(p, p),
            None => Vec::new(),
        };
        let ne = if self.surf_tree.is_some() { locels.len() } else { self.mesh.surface_elements().len() };
        for i in 0..ne {
            let sei = if locels.is_empty() { i } else { locels[i] };
            if let Some(ind) = indices.filter(|i| !i.is_empty()) {
                let contained = ind.contains(&self.mesh.surface_elements()[sei].index().nr1());
                if (allowindex && !contained) || (!allowindex && contained) {
                    continue;
                }
            }
            if self.point_contained_in_2d_element(p, lami, sei, false) {
                return Some(sei);
            }
        }
        None
    }

    /// The bounding box corners of the mesh (`GetBox`).
    pub fn bounding_box(&self) -> (Point3, Point3) {
        self.mesh.get_box(-1)
    }

    /// The mesh.
    pub fn mesh(&self) -> &'m Mesh {
        self.mesh
    }
}
