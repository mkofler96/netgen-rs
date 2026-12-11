//! A surface given by a map of the unit square (`SurfaceGeometry` of
//! `surfacegeom.cpp`): derivatives by finite differences, projection by
//! Newton's method in the parameters, and structured triangle or quad
//! meshes with boundary layers along the four sides.
//!
//! Upstream's name clashes with the [`SurfaceGeometry`] trait, so the type
//! is called [`MappedSurfaceGeometry`] here.

use netgen_gprim::{Inverse, Mat2, Point3, Vec2, Vec3};
use netgen_mesh::index::{FaceRegionIndex, VertexRegionIndex};
use netgen_mesh::region::{EdgeRegion, FaceRegion};
use netgen_mesh::{EdgePointGeomInfo, Element0d, Element2d, ElementType, Mesh, PointGeomInfo, PointIndex, Segment};

use crate::geometry::{RefinementGeometry, SurfaceGeometry};

/// The map of the unit square onto the surface.
pub type SurfaceMap = Box<dyn Fn([f64; 2]) -> Vec3 + Send + Sync>;

/// A surface given by a map `f(u, v)` of the unit square
/// (`SurfaceGeometry`).
pub struct MappedSurfaceGeometry {
    func: SurfaceMap,
    eps: f64,
}

impl Default for MappedSurfaceGeometry {
    /// The identity onto the plane `z = 0`.
    fn default() -> Self {
        Self::new(Box::new(|p| Vec3::new(p[0], p[1], 0.0)))
    }
}

/// The boundary layers and singularities of
/// [`MappedSurfaceGeometry::generate_structured_mesh`].
#[derive(Clone, Debug, Default)]
pub struct StructuredMeshOptions {
    /// Quads instead of triangles.
    pub quads: bool,
    /// Cells in u direction.
    pub nx: usize,
    /// Cells in v direction.
    pub ny: usize,
    /// Split the cells along the other diagonal.
    pub flip_triangles: bool,
    /// Points that become point elements, and their names.
    pub bbbpts: Vec<Point3>,
    /// The names of the point elements.
    pub bbbnames: Vec<String>,
    /// Singular points and their factors.
    pub hppoints: Vec<Point3>,
    /// The factors of the singular points.
    pub hpptsfac: Vec<f32>,
    /// Singular sides ("bottom", "right", "top", "left") and their factors.
    pub hpbnd: Vec<String>,
    /// The factors of the singular sides.
    pub hpbndfac: Vec<f32>,
    /// Layer thicknesses at the left, bottom, right and top sides.
    pub layer_thickness: [Vec<f64>; 4],
    /// Quads in the layers.
    pub layer_quad: bool,
}

impl MappedSurfaceGeometry {
    /// The surface of `func` (`SurfaceGeometry(func)`).
    pub fn new(func: SurfaceMap) -> Self {
        Self { func, eps: 1e-4 }
    }

    fn f(&self, u: f64, v: f64) -> Vec3 {
        (self.func)([u, v])
    }

    /// The derivatives by `u` and `v` by fourth-order differences
    /// (`GetTangentVectors`).
    pub fn tangent_vectors(&self, u: f64, v: f64) -> [Vec3; 2] {
        let eps = self.eps;
        let s = 1.0 / (12.0 * eps);
        let d = |a: Vec3, b: Vec3, c: Vec3, e: Vec3| s * (8.0 * a - 8.0 * b - c + e);
        [
            d(self.f(u + eps, v), self.f(u - eps, v), self.f(u + 2.0 * eps, v), self.f(u - 2.0 * eps, v)),
            d(self.f(u, v + eps), self.f(u, v - eps), self.f(u, v + 2.0 * eps), self.f(u, v - 2.0 * eps)),
        ]
    }

    /// The second derivatives `f_uu`, `f_vv`, `f_uv` (`CalcHesse`).
    fn hesse(&self, u: f64, v: f64) -> (Vec3, Vec3, Vec3) {
        let eps = self.eps;
        let s = 1.0 / (12.0 * eps);
        let (dr, dl) = (self.tangent_vectors(u + eps, v), self.tangent_vectors(u - eps, v));
        let (drr, dll) = (self.tangent_vectors(u + 2.0 * eps, v), self.tangent_vectors(u - 2.0 * eps, v));
        let f_uu = s * (8.0 * dr[0] - 8.0 * dl[0] - drr[0] + dll[0]);
        let f_uv = s * (8.0 * dr[1] - 8.0 * dl[1] - drr[1] + dll[1]);
        let (dr, dl) = (self.tangent_vectors(u, v + eps), self.tangent_vectors(u, v - eps));
        let (drr, dll) = (self.tangent_vectors(u, v + 2.0 * eps), self.tangent_vectors(u, v - 2.0 * eps));
        let f_vv = s * (8.0 * dr[1] - 8.0 * dl[1] - drr[1] + dll[1]);
        (f_uu, f_vv, f_uv)
    }

    /// A structured mesh of the unit square mapped onto the surface, with
    /// the sides "bottom", "right", "top" and "left" as segments
    /// (`GenerateStructuredMesh`).
    ///
    /// # Errors
    ///
    /// If a point of `bbbpts` is not a mesh point.
    pub fn generate_structured_mesh(&self, mesh: &mut Mesh, o: &StructuredMeshOptions) -> Result<(), String> {
        mesh.set_dimension(3);
        let (nx, ny) = (o.nx, o.ny);
        let lt = &o.layer_thickness;
        let tl = [lt[0].len(), lt[1].len(), lt[2].len(), lt[3].len()];
        let mut found = vec![false; o.bbbpts.len()];
        let mut indbbbpts = vec![PointIndex::INVALID; o.bbbpts.len()];

        let mut interior_x = 1.0;
        let mut interior_y = 1.0;
        for s in &lt[0] {
            interior_x -= s;
        }
        for s in &lt[2] {
            interior_x -= s;
        }
        for s in &lt[1] {
            interior_y -= s;
        }
        for s in &lt[3] {
            interior_y -= s;
        }

        let mut pids: Vec<PointIndex> = Vec::new();
        let mut pgis: Vec<PointGeomInfo> = Vec::new();
        let mut add_point = |mesh: &mut Mesh, u: f64, v: f64| {
            let pgi = PointGeomInfo { trignum: -1, u, v };
            let pnt = self.f(u, v).to_point();
            let pi = mesh.add_point(pnt);
            pids.push(pi);
            pgis.push(pgi);
            for (k, b) in o.bbbpts.iter().enumerate() {
                if (pnt - *b).length2() < 1e-14 {
                    found[k] = true;
                    indbbbpts[k] = pi;
                }
            }
            for (k, h) in o.hppoints.iter().enumerate() {
                if (pnt - *h).length2() < 1e-14 {
                    mesh.points_mut()[pi.idx().expect("point")].set_singularity(f64::from(o.hpptsfac[k]));
                }
            }
        };
        let mut internal_loop = |mesh: &mut Mesh, offsety: f64| {
            let mut j = 0usize;
            let mut offsetx = 0.0;
            for (l, &t) in lt[0].iter().enumerate() {
                add_point(mesh, offsetx + t * (j - l) as f64, offsety);
                offsetx += t;
                j += 1;
            }
            while j <= nx - tl[2] {
                add_point(mesh, offsetx + interior_x * (j - tl[0]) as f64 / (nx - tl[0] - tl[2]) as f64, offsety);
                j += 1;
            }
            offsetx += interior_x;
            let startj = j;
            for l in 0..lt[2].len() {
                let t = lt[2][lt[2].len() - 1 - l];
                add_point(mesh, offsetx + t * (j - startj - l + 1) as f64, offsety);
                offsetx += t;
                j += 1;
            }
        };

        let mut i = 0usize;
        let mut offsety = 0.0;
        for &t in &lt[1] {
            internal_loop(mesh, offsety);
            offsety += t;
            i += 1;
        }
        let dy = interior_y / (ny - tl[1] - tl[3]) as f64;
        while i <= ny - tl[3] {
            internal_loop(mesh, offsety);
            offsety += dy;
            i += 1;
        }
        offsety -= dy;
        for k in 0..lt[3].len() {
            offsety += lt[3][lt[3].len() - 1 - k];
            internal_loop(mesh, offsety);
        }
        if found.iter().any(|f| !f) {
            return Err("In SurfaceGeometry :: GenerateMesh: bbbpts not resolved in mesh.".into());
        }

        let mut fd = FaceRegion::default();
        fd.set_surfnr(1);
        fd.set_domain_in(1);
        fd.set_domain_out(0);
        fd.set_bcproperty(1);
        mesh.add_face_descriptor(fd);

        let (numx, numy) = (nx, ny);
        for i in 0..numy {
            for j in 0..numx {
                let base = i * (numx + 1) + j;
                let layer = o.layer_quad
                    && (i < tl[1] || i > numy.wrapping_sub(1).wrapping_sub(tl[3]) || j < tl[0] || j > numx - 1 - tl[2]);
                if o.quads || layer {
                    let pnum = [base, base + 1, base + numx + 2, base + numx + 1];
                    let mut el = Element2d::new(ElementType::Quad).expect("quad");
                    for (k, &p) in pnum.iter().enumerate() {
                        el.pnums_mut()[k] = pids[p];
                        el.geominfo_mut()[k] = pgis[p];
                    }
                    el.set_index(FaceRegionIndex::from_nr1(1));
                    mesh.add_surface_element(el);
                } else {
                    let (p1, p2) = if o.flip_triangles {
                        ([base, base + 1, base + numx + 2], [base, base + numx + 2, base + numx + 1])
                    } else {
                        ([base, base + 1, base + numx + 1], [base + 1, base + numx + 2, base + numx + 1])
                    };
                    let mut el = Element2d::new(ElementType::Trig).expect("trig");
                    for (k, &p) in p1.iter().enumerate() {
                        el.pnums_mut()[k] = pids[p];
                        el.geominfo_mut()[k] = pgis[p];
                    }
                    el.set_index(FaceRegionIndex::from_nr1(1));
                    mesh.add_surface_element(el);
                    for (k, &p) in p2.iter().enumerate() {
                        el.pnums_mut()[k] = pids[p];
                        el.geominfo_mut()[k] = pgis[p];
                    }
                    mesh.add_surface_element(el);
                }
            }
        }

        let mut seg = Segment::default();
        let side = |mesh: &mut Mesh, seg: &mut Segment, nr: i32, name: &str| {
            // for hp refinement
            let mut val = 0.0;
            for (b, f) in o.hpbnd.iter().zip(&o.hpbndfac) {
                if b == name {
                    val = f64::from(*f);
                }
            }
            // needed for codim 2 in 3d
            let mut ed = EdgeRegion::default();
            ed.set_edgenr(nr);
            ed.set_surfnr(0, -1);
            ed.set_surfnr(1, -1);
            ed.set_sing_edge_left(val);
            ed.set_sing_edge_right(val);
            let edsi = mesh.add_edge_descriptor(ed);
            mesh.edge_descriptor_mut(edsi).expect("descriptor").set_index(FaceRegionIndex::from_nr1(nr));
            seg.set_index(edsi);
        };
        let add_seg = |mesh: &mut Mesh, seg: &mut Segment, a: usize, b: usize| {
            seg[0] = pids[a];
            seg[1] = pids[b];
            *seg.geominfo_mut(0) = pgis[a];
            *seg.geominfo_mut(1) = pgis[b];
            mesh.add_segment(*seg);
        };
        side(mesh, &mut seg, 1, "bottom");
        for i in 0..numx {
            add_seg(mesh, &mut seg, i, i + 1);
        }
        side(mesh, &mut seg, 2, "right");
        for i in 0..numy {
            add_seg(mesh, &mut seg, i * (numx + 1) + numx, (i + 1) * (numx + 1) + numx);
        }
        side(mesh, &mut seg, 3, "top");
        for i in 0..numx {
            add_seg(mesh, &mut seg, numy * (numx + 1) + i + 1, numy * (numx + 1) + i);
        }
        side(mesh, &mut seg, 4, "left");
        for i in 0..numy {
            add_seg(mesh, &mut seg, (i + 1) * (numx + 1), i * (numx + 1));
        }
        for (nr, name) in [(1, "bottom"), (2, "right"), (3, "top"), (4, "left")] {
            mesh.ensure_edge_descriptor(nr).name.set(Some(name.to_string()));
        }
        for (i, &p) in indbbbpts.iter().enumerate() {
            mesh.pointelements.push(Element0d::new(p, VertexRegionIndex::from_usize(i)));
            mesh.set_cd3_name(i as i32 + 1, &o.bbbnames[i]);
        }
        mesh.compress();
        mesh.update_topology();
        Ok(())
    }
}

impl SurfaceGeometry for MappedSurfaceGeometry {
    /// The unit normal at the parameters of `gi` (`GetNormal`).
    ///
    /// # Panics
    ///
    /// Without `gi`.
    fn normal(&self, _surfind: i32, _p: &Point3, gi: Option<&PointGeomInfo>) -> Vec3 {
        let gi = gi.expect("SurfaceGeometry::GetNormal needs the point's parameters");
        let t = self.tangent_vectors(gi.u, gi.v);
        let mut n = t[0].cross(&t[1]);
        n.normalize();
        n
    }

    /// Minimizes `|f(u, v) - p|^2` by damped Newton steps from the
    /// parameters in `gi` (at most 25), clamps the parameters to the unit
    /// square and sets `p` to their point (`ProjectPointGI`). Upstream
    /// throws where this returns `false`: when the line search fails
    /// (`p` and `gi` then unchanged since the last step) or Newton does not
    /// converge (`p` and `gi` updated).
    fn project_point_gi(&self, _surfind: i32, p: &mut Point3, gi: &mut PointGeomInfo) -> bool {
        let maxerr = 1e-16;
        let maxit = 25;
        let damping = 0.5;
        let mut num = 0;
        loop {
            num += 1;
            let tangs = self.tangent_vectors(gi.u, gi.v);
            let diff = self.f(gi.u, gi.v) - p.to_vector();
            let energy = diff.length2();
            let r = Vec2::new(diff * tangs[0], diff * tangs[1]);
            let norm_r = r.length2();
            let (f_uu, f_vv, f_uv) = self.hesse(gi.u, gi.v);
            let mut mat = Mat2::splat(0.0);
            mat[(0, 0)] = tangs[0] * tangs[0] + diff * f_uu;
            mat[(1, 0)] = tangs[0] * tangs[1] + diff * f_uv;
            mat[(0, 1)] = mat[(1, 0)];
            mat[(1, 1)] = tangs[1] * tangs[1] + diff * f_vv;
            let dx = mat.inverse() * r;

            // line search
            let mut alpha = 2.0;
            let (mut u, mut v);
            loop {
                alpha /= 2.0;
                let step = if 1.0 < alpha * damping * f64::from(num) { 1.0 } else { alpha * damping * f64::from(num) };
                u = gi.u - step * dx[0];
                v = gi.v - step * dx[1];
                let new_energy = (self.f(u, v) - p.to_vector()).length2();
                if !(alpha > 1e-10 && new_energy > energy + 1e-14) {
                    break;
                }
            }
            if alpha <= 1e-10 {
                return false;
            }
            gi.u = u;
            gi.v = v;
            if !(norm_r > maxerr && num < maxit) {
                break;
            }
        }
        // stay in the reference domain [0,1]^2
        let clamp = |x: f64| {
            let x = if x < 0.0 { 0.0 } else { x };
            if 1.0 < x {
                1.0
            } else {
                x
            }
        };
        if gi.u < 0.0 || gi.u > 1.0 || gi.v < 0.0 || gi.v > 1.0 {
            gi.u = clamp(gi.u);
            gi.v = clamp(gi.v);
        }
        *p = self.f(gi.u, gi.v).to_point();
        num != maxit
    }

    /// Not available (`ProjectPoint` throws upstream).
    ///
    /// # Panics
    ///
    /// Always.
    fn project_point(&self, _surfind: i32, _p: &mut Point3) -> PointGeomInfo {
        panic!("In SurfaceGeometry::ProjectPoint");
    }

    /// The point at the interpolated parameters (`PointBetween`).
    fn point_between(
        &self,
        _p1: &Point3,
        _p2: &Point3,
        secpoint: f64,
        _surfi: i32,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        let gi =
            PointGeomInfo { trignum: -1, u: gi1.u + secpoint * (gi2.u - gi1.u), v: gi1.v + secpoint * (gi2.v - gi1.v) };
        (self.f(gi.u, gi.v).to_point(), gi)
    }
}

impl RefinementGeometry for MappedSurfaceGeometry {
    /// The point at the interpolated surface parameters
    /// (`PointBetweenEdge`); the edge parameter is `-1`.
    fn point_between_edge(
        &self,
        _p1: &Point3,
        _p2: &Point3,
        secpoint: f64,
        _surfi1: i32,
        _surfi2: i32,
        _edgenr: i32,
        ap1: &EdgePointGeomInfo,
        ap2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo) {
        let mut newgi = EdgePointGeomInfo::default();
        newgi.gi.u = ap1.gi.u + secpoint * (ap2.gi.u - ap1.gi.u);
        newgi.gi.v = ap1.gi.v + secpoint * (ap2.gi.v - ap1.gi.v);
        newgi.dist = -1.0;
        (self.f(newgi.gi.u, newgi.gi.v).to_point(), newgi)
    }
}
