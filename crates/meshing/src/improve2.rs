//! Surface mesh optimization (`MeshOptimize2d` in `improve2.hpp` /
//! `improve2.cpp`, the triangle measures of `smoothing2.cpp`).
//!
//! Like the volume optimizer, candidate operations are evaluated on the
//! current mesh and applied from the best on; the port evaluates them
//! sequentially, which gives upstream's serial results.
//!
//! When quads touch surface points, edge swapping is `GenericImprove`
//! ([`crate::improve2gen`]), combining is skipped, and smoothing is the
//! mixed variant ([`crate::smoothing2`]). Illegal triangles are the
//! duplicates `Mesh::find_illegal_trigs` marked (upstream's OCC face
//! meshing calls it); without marks every triangle is legal.

use netgen_gprim::geom3d::angle;
use netgen_gprim::{dist2, Point3, Vec3};
use netgen_mesh::{FaceRegionIndex, Mesh, PointGeomInfo, PointIndex, PointType, SurfaceElementIndex};

use crate::geometry::SurfaceGeometry;
use crate::params::MeshingParameters;

/// `sqrt(3) / 12`, rounded as upstream writes it.
pub(crate) const C_TRIG: f64 = 0.14433756;
/// `sqrt(3) / 3`, rounded as upstream writes it.
const C_TRIG4: f64 = 0.57735026;

/// Badness of the triangle `(0,0), (x2,0), (x3,y3)` (`CalcTriangleBadness`
/// in local coordinates).
fn calc_triangle_badness_xy(x2: f64, x3: f64, y3: f64, metricweight: f64, h: f64) -> f64 {
    let cir_2 = x2 * x2 + x3 * x3 + y3 * y3 - x2 * x3;
    let area = x2 * y3;
    if area <= 1e-24 * cir_2 {
        return 1e10;
    }
    let mut badness = C_TRIG4 * cir_2 / area - 1.0;
    if metricweight > 0.0 {
        let areahh = area / (h * h);
        badness += metricweight * (areahh + 1.0 / areahh - 2.0);
    }
    badness
}

/// Shape badness of a triangle (1 for equilateral) plus, with
/// `metricweight > 0`, a size term for edge length `h`
/// (`CalcTriangleBadness(p1, p2, p3, metricweight, h)`).
pub fn calc_triangle_badness(p1: &Point3, p2: &Point3, p3: &Point3, metricweight: f64, h: f64) -> f64 {
    let e12: Vec3 = *p2 - *p1;
    let e13: Vec3 = *p3 - *p1;
    let e23: Vec3 = *p3 - *p2;
    let cir_2 = e12.length2() + e13.length2() + e23.length2();
    let mut area = 0.5 * e12.cross(&e13).length();
    if area <= 1e-24 * cir_2 {
        return 1e10;
    }
    let mut badness = C_TRIG * cir_2 / area - 1.0;
    if metricweight > 0.0 {
        area *= 2.0;
        let areahh = area / (h * h);
        badness += metricweight * (areahh + 1.0 / areahh - 2.0);
    }
    badness
}

/// [`calc_triangle_badness`] and its gradient with respect to `p1`
/// (`CalcTriangleBadnessGrad`).
pub fn calc_triangle_badness_grad(
    p1: &Point3,
    p2: &Point3,
    p3: &Point3,
    gradp1: &mut Vec3,
    metricweight: f64,
    h: f64,
) -> f64 {
    let e12: Vec3 = *p2 - *p1;
    let e13: Vec3 = *p3 - *p1;
    let e23: Vec3 = *p3 - *p2;
    let cir_2 = e12.length2() + e13.length2() + e23.length2();
    let varea = e12.cross(&e13);
    let mut area = 0.5 * varea.length();
    let dcir_2 = (-2.0) * (e12 + e13);
    let darea = (0.25 / area) * (*p2 - *p3).cross(&varea);
    if area <= 1e-24 * cir_2 {
        *gradp1 = Vec3::splat(0.0);
        return 1e10;
    }
    let mut badness = C_TRIG * cir_2 / area - 1.0;
    *gradp1 = C_TRIG * ((1.0 / area) * dcir_2 - (cir_2 / (area * area)) * darea);
    if metricweight > 0.0 {
        area *= 2.0;
        let areahh = area / (h * h);
        badness += metricweight * (areahh + 1.0 / areahh - 2.0);
        *gradp1 += (2.0 * metricweight * (1.0 / (h * h) - (h * h) / (area * area))) * darea;
    }
    badness
}

/// [`calc_triangle_badness`] in the plane normal to `n`
/// (`CalcTriangleBadness(p1, p2, p3, n, metricweight, h)`).
pub fn calc_triangle_badness_n(p1: &Point3, p2: &Point3, p3: &Point3, n: &Vec3, metricweight: f64, h: f64) -> f64 {
    let v1: Vec3 = *p2 - *p1;
    let v2: Vec3 = *p3 - *p1;
    let mut e1 = v1;
    e1 -= (e1 * *n) * *n;
    e1 /= e1.length() + 1e-24;
    let e2 = n.cross(&e1);
    calc_triangle_badness_xy(e1 * v1, e1 * v2, e2 * v2, metricweight, h)
}

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

#[inline]
fn sidx(si: SurfaceElementIndex) -> usize {
    si.idx().expect("invalid surface element")
}

/// The surface optimizer (`MeshOptimize2d`).
pub struct MeshOptimize2d<'a> {
    pub(crate) mesh: &'a mut Mesh,
    pub(crate) geo: &'a dyn SurfaceGeometry,
    pub(crate) faceindex: FaceRegionIndex,
    pub(crate) metricweight: f64,
    pub(crate) maxbend_cos: f64,
    /// Tables by point or element of the whole mesh, reused from face to
    /// face: a pass sets and clears only its face's entries (upstream
    /// allocates them per face, which costs quadratic time on many faces).
    pub(crate) scratch: Scratch,
}

/// Per-pass tables of a [`MeshOptimize2d`], all at their defaults between
/// passes.
#[derive(Default)]
pub(crate) struct Scratch {
    pub(crate) rows: Vec<Vec<SurfaceElementIndex>>,
    pdef: Vec<i32>,
    pangle: Vec<f64>,
    neighbors: Vec<[(SurfaceElementIndex, i32); 3]>,
    swapped: Vec<bool>,
    normals: Vec<Vec3>,
    fixed: Vec<bool>,
    pub(crate) mark: Vec<i32>,
    pub(crate) elocal: Vec<usize>,
    /// normals and mesh sizes at points, kept for the whole optimization
    pub(crate) cache: PointCaches,
}

/// Normals and mesh sizes at the mesh's points, remembered with what they
/// were computed from (bit for bit) and computed again when that changed:
/// the geometry's and the mesh size's own values, each computed once while
/// a point stays where it is. Stale entries never match, so nothing has to
/// be cleared.
/// What a normal is computed from: surface, `trignum`, and the bits of
/// `u`, `v` and the position.
type NormalKey = (i32, i32, [u64; 5]);
/// What a mesh size is computed from: the bits of the position, and the
/// layer.
type SizeKey = ([u64; 3], usize);

#[derive(Default)]
pub(crate) struct PointCaches {
    normals: Vec<Option<(NormalKey, Vec3)>>,
    h: Vec<Option<(SizeKey, f64)>>,
    /// by surface element: the mesh size at a point of it (its centre)
    elem_h: Vec<Option<(SizeKey, f64)>>,
}

impl PointCaches {
    /// Room for `np` points.
    pub(crate) fn reserve(&mut self, np: usize) {
        if self.normals.len() < np {
            self.normals.resize(np, None);
            self.h.resize(np, None);
        }
    }

    /// `geo.normal(surfnr, p, Some(gi))` at point `pi` (at position `p`).
    pub(crate) fn normal(
        &mut self,
        geo: &dyn SurfaceGeometry,
        surfnr: i32,
        pi: PointIndex,
        p: &Point3,
        gi: &PointGeomInfo,
    ) -> Vec3 {
        let key =
            (surfnr, gi.trignum, [gi.u.to_bits(), gi.v.to_bits(), p[0].to_bits(), p[1].to_bits(), p[2].to_bits()]);
        let slot = &mut self.normals[pidx(pi)];
        if let Some((k, n)) = *slot {
            if k == key {
                return n;
            }
        }
        let n = geo.normal(surfnr, p, Some(gi));
        *slot = Some((key, n));
        n
    }

    /// The mesh size at point `pi` (`MeshOptimize2d::h_at`).
    pub(crate) fn h(&mut self, mesh: &Mesh, pi: PointIndex) -> f64 {
        let mp = &mesh.points()[pidx(pi)];
        let (p, layer) = (*mp.point(), mp.layer().max(0) as usize);
        let key = ([p[0].to_bits(), p[1].to_bits(), p[2].to_bits()], layer);
        let slot = &mut self.h[pidx(pi)];
        if let Some((k, h)) = *slot {
            if k == key {
                return h;
            }
        }
        let h = mesh.get_h(p, layer);
        *slot = Some((key, h));
        h
    }

    /// `mesh.get_h(p, layer)` at a point `p` of surface element `sei`.
    pub(crate) fn h_in(&mut self, mesh: &Mesh, sei: SurfaceElementIndex, p: Point3, layer: usize) -> f64 {
        if self.elem_h.len() < mesh.surface_elements().len() {
            self.elem_h.resize(mesh.surface_elements().len(), None);
        }
        let key = ([p[0].to_bits(), p[1].to_bits(), p[2].to_bits()], layer);
        let slot = &mut self.elem_h[sidx(sei)];
        if let Some((k, h)) = *slot {
            if k == key {
                return h;
            }
        }
        let h = mesh.get_h(p, layer);
        *slot = Some((key, h));
        h
    }
}

/// Fills `rows` (cleared, at least as long as the points) with the sorted
/// live surface elements of face `fi` at each of its points, like
/// [`point_to_surface_elements`]; returns those points in ascending order.
/// Clear the rows of exactly these points when done.
pub(crate) fn fill_point_rows(
    mesh: &Mesh,
    fi: FaceRegionIndex,
    rows: &mut Vec<Vec<SurfaceElementIndex>>,
) -> Vec<PointIndex> {
    if rows.len() < mesh.points().len() {
        rows.resize(mesh.points().len(), Vec::new());
    }
    let mut points = Vec::new();
    for sei in mesh.surface_elements_of_face(fi) {
        for &pi in mesh.surface_elements()[sidx(sei)].pnums() {
            let row = &mut rows[pidx(pi)];
            if row.is_empty() {
                points.push(pi);
            }
            row.push(sei);
        }
    }
    points.sort();
    for &pi in &points {
        rows[pidx(pi)].sort();
    }
    points
}

/// Clears the rows [`fill_point_rows`] filled.
pub(crate) fn clear_point_rows(rows: &mut [Vec<SurfaceElementIndex>], points: &[PointIndex]) {
    for &pi in points {
        rows[pidx(pi)].clear();
    }
}

/// For each point the (live) surface elements of a face containing it,
/// sorted (`CreateCompressedPoint2SurfaceElementTable`).
pub(crate) fn point_to_surface_elements(mesh: &Mesh, fi: FaceRegionIndex) -> Vec<Vec<SurfaceElementIndex>> {
    let mut table = vec![Vec::new(); mesh.points().len()];
    for sei in mesh.surface_elements_of_face(fi) {
        for &pi in mesh.surface_elements()[sidx(sei)].pnums() {
            table[pidx(pi)].push(sei);
        }
    }
    for row in &mut table {
        row.sort();
    }
    table
}

/// Do quads touch surface points (`checkMixedElement`)?
fn check_mixed_element(mesh: &Mesh, seia: &[SurfaceElementIndex]) -> bool {
    seia.iter().any(|&sei| {
        let sel = &mesh.surface_elements()[sidx(sei)];
        sel.np() != 3 && sel.pnums().iter().any(|&pi| mesh.points()[pidx(pi)].typ() == PointType::Surface)
    })
}

impl<'a> MeshOptimize2d<'a> {
    /// An optimizer for all faces of `mesh` (`MeshOptimize2d(mesh)`).
    pub fn new(mesh: &'a mut Mesh, geo: &'a dyn SurfaceGeometry) -> Self {
        Self {
            mesh,
            geo,
            faceindex: FaceRegionIndex::INVALID,
            metricweight: 0.0,
            maxbend_cos: -2.0,
            scratch: Scratch::default(),
        }
    }

    /// The mesh.
    pub fn mesh(&mut self) -> &mut Mesh {
        self.mesh
    }
    /// Restricts the optimizer to face `fi`; invalid for all faces
    /// (`SetFaceIndex`).
    pub fn set_face_index(&mut self, fi: FaceRegionIndex) {
        self.faceindex = fi;
    }
    /// Weight of the size term (`SetMetricWeight`).
    pub fn set_metric_weight(&mut self, mw: f64) {
        self.metricweight = mw;
    }
    /// Maximal bend between neighbouring normals (`SetMaxBend`).
    pub fn set_max_bend(&mut self, angle: f64) {
        self.maxbend_cos = netgen_gprim::math::cos(angle);
    }

    fn surfnr_of(&self, sei: SurfaceElementIndex) -> i32 {
        let fi = self.mesh.surface_elements()[sidx(sei)].index();
        self.mesh.face_descriptor(fi).expect("surface element without face descriptor").surfnr()
    }

    /// Tries to swap edge `o1` of triangle `t1` with its neighbour
    /// (`EdgeSwapping(usemetric, neighbors, swapped, t1, edge, t, pdef,
    /// check_only)`).
    #[allow(clippy::too_many_arguments)]
    fn edge_swapping_one(
        &mut self,
        usemetric: bool,
        neighbors: &[[(SurfaceElementIndex, i32); 3]],
        swapped: &mut [bool],
        t1: SurfaceElementIndex,
        o1: usize,
        t: i32,
        pdef: &mut [i32],
        cache: &mut PointCaches,
        check_only: bool,
    ) -> bool {
        let (t2, o2) = neighbors[sidx(t1)][o1];
        let o2 = o2 as usize;
        if !t2.is_valid() {
            return false;
        }
        if swapped[sidx(t1)] || swapped[sidx(t2)] {
            return false;
        }
        let (el1, el2) = (self.mesh.surface_elements()[sidx(t1)], self.mesh.surface_elements()[sidx(t2)]);
        if el2.is_deleted() || el2.np() != 3 {
            return false;
        }
        let surfnr = self.surfnr_of(t1);
        let m3 = |k: usize| k % 3;
        let (pi1, pi2, pi3, pi4) = (el1[m3(o1 + 1)], el1[m3(o1 + 2)], el1[o1], el2[o2]);
        let gi = |el: &netgen_mesh::Element2d, k: usize| el.geominfo()[k];
        let (gi1, gi2, gi3, gi4) = (gi(&el1, m3(o1 + 1)), gi(&el1, m3(o1 + 2)), gi(&el1, o1), gi(&el2, o2));
        let p = |pi: PointIndex| *self.mesh.points()[pidx(pi)].point();

        let mut auxvec1: Vec3 = p(pi3) - p(pi4);
        let mut auxvec2: Vec3 = p(pi1) - p(pi4);
        if (1.0 - (auxvec1 * auxvec2) / (auxvec1.length() * auxvec2.length())).abs() <= 1e-4 {
            return false;
        }
        let mut nv1 = auxvec1.cross(&auxvec2);
        auxvec1 = p(pi4) - p(pi3);
        auxvec2 = p(pi2) - p(pi3);
        if (1.0 - (auxvec1 * auxvec2) / (auxvec1.length() * auxvec2.length())).abs() <= 1e-4 {
            return false;
        }
        let mut nv2 = auxvec1.cross(&auxvec2);
        let mut nv3 = (p(pi1) - p(pi4)).cross(&(p(pi2) - p(pi4)));
        let mut nv4 = (p(pi2) - p(pi3)).cross(&(p(pi1) - p(pi3)));
        nv3 *= -1.0;
        nv4 *= -1.0;
        nv3.normalize();
        nv4.normalize();
        nv1.normalize();
        nv2.normalize();
        // the points don't move while edges are swapped
        let mut nvp3 = cache.normal(self.geo, surfnr, pi3, &p(pi3), &gi3);
        nvp3.normalize();
        let mut nvp4 = cache.normal(self.geo, surfnr, pi4, &p(pi4), &gi4);
        nvp4.normalize();

        let critval = 0.866_025_403_784_438_6;
        let allowswap = (nv1 * nvp3 > critval)
            && (nv1 * nvp4 > critval)
            && (nv2 * nvp3 > critval)
            && (nv2 * nvp4 > critval)
            && (nvp3 * nv3 > critval)
            && (nvp4 * nv4 > critval);

        let horder = dist2(&p(pi1), &p(pi2)).sqrt();
        let mut do_swap = false;
        if nv1.length() > 1e-3 * horder * horder && nv2.length() > 1e-3 * horder * horder && allowswap {
            let should = if !usemetric {
                let e = pdef[pidx(pi1)] + pdef[pidx(pi2)] - pdef[pidx(pi3)] - pdef[pidx(pi4)];
                let d = dist2(&p(pi1), &p(pi2)) - dist2(&p(pi3), &p(pi4));
                e >= t && (e > 2 || d > 0.0)
            } else {
                let mesh = &*self.mesh;
                let mut h = |pi: PointIndex| cache.h(mesh, pi);
                let loch = 0.25 * (h(pi1) + h(pi2) + h(pi3) + h(pi4));
                let mw = self.metricweight;
                calc_triangle_badness(&p(pi4), &p(pi3), &p(pi1), mw, loch)
                    + calc_triangle_badness(&p(pi3), &p(pi4), &p(pi2), mw, loch)
                    < calc_triangle_badness(&p(pi1), &p(pi2), &p(pi3), mw, loch)
                        + calc_triangle_badness(&p(pi2), &p(pi1), &p(pi4), mw, loch)
            };
            let mut should = should;
            let mut sw1 = self.mesh.surface_elements()[sidx(t1)];
            sw1[0] = pi4;
            sw1[1] = pi3;
            sw1[2] = pi1;
            let mut sw2 = sw1;
            sw2[0] = pi3;
            sw2[1] = pi4;
            sw2[2] = pi2;
            let lt = |el: &netgen_mesh::Element2d| i32::from(self.mesh.legal_trig(el));
            let legal1 = lt(&el1) + lt(&el2);
            let legal2 = lt(&sw1) + lt(&sw2);
            if legal1 < legal2 {
                should = true;
            }
            if legal2 < legal1 {
                should = false;
            }
            do_swap = should;
            if should && !check_only {
                let e1 = self.mesh.surface_element_mut(t1).unwrap_or_else(|| unreachable!());
                for (k, (pi, g)) in [(pi1, gi1), (pi4, gi4), (pi3, gi3)].into_iter().enumerate() {
                    e1[k] = pi;
                    e1.geominfo_mut()[k] = g;
                }
                let e2 = self.mesh.surface_element_mut(t2).unwrap_or_else(|| unreachable!());
                for (k, (pi, g)) in [(pi2, gi2), (pi3, gi3), (pi4, gi4)].into_iter().enumerate() {
                    e2[k] = pi;
                    e2.geominfo_mut()[k] = g;
                }
                pdef[pidx(pi1)] -= 1;
                pdef[pidx(pi2)] -= 1;
                pdef[pidx(pi3)] += 1;
                pdef[pidx(pi4)] += 1;
                swapped[sidx(t1)] = true;
                swapped[sidx(t2)] = true;
            }
        }
        do_swap
    }

    /// Edge swapping on the current face (`EdgeSwapping(usemetric)`): by
    /// node valence (topological) or by triangle badness (metric).
    ///
    /// If quads touch surface points it is [`MeshOptimize2d::generic_improve`]
    /// instead.
    pub fn edge_swapping(&mut self, usemetric: bool) {
        let seia = self.mesh.surface_elements_of_face(self.faceindex);
        if check_mixed_element(self.mesh, &seia) {
            return self.generic_improve();
        }

        let nse = self.mesh.surface_elements().len();
        let np = self.mesh.points().len();
        let mut sc = std::mem::take(&mut self.scratch);
        let face_points = fill_point_rows(self.mesh, self.faceindex, &mut sc.rows);
        sc.neighbors.resize(sc.neighbors.len().max(nse), [(SurfaceElementIndex::INVALID, 0i32); 3]);
        sc.swapped.resize(sc.swapped.len().max(nse), false);
        sc.pdef.resize(sc.pdef.len().max(np), 0);
        sc.pangle.resize(sc.pangle.len().max(np), 0.0);
        sc.cache.reserve(np);
        let elements_on_node = &sc.rows;
        let neighbors = &mut sc.neighbors;
        let swapped = &mut sc.swapped;
        let pdef = &mut sc.pdef;
        let pangle = &mut sc.pangle;
        let cache = &mut sc.cache;
        const MINANGLE: [f64; 8] = [0.0, 1.481, 2.565, 3.627, 4.683, 5.736, 7.0, 9.0];

        let p = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();
        for &sei in &seia {
            let sel = &self.mesh.surface_elements()[sidx(sei)];
            for j in 0..3 {
                let typ = self.mesh.points()[pidx(sel[j])].typ();
                if typ == PointType::Fixed || typ == PointType::Edge {
                    let a = angle(
                        &(p(self.mesh, sel[(j + 1) % 3]) - p(self.mesh, sel[j])),
                        &(p(self.mesh, sel[(j + 2) % 3]) - p(self.mesh, sel[j])),
                    );
                    pangle[pidx(sel[j])] += a;
                }
            }
        }
        for &sei in &seia {
            let sel = &self.mesh.surface_elements()[sidx(sei)];
            for j in 0..3 {
                let pi = sel[j];
                let typ = self.mesh.points()[pidx(pi)].typ();
                if typ == PointType::Inner || typ == PointType::Surface {
                    pdef[pidx(pi)] = -6;
                } else {
                    for (k, &ma) in MINANGLE.iter().enumerate() {
                        if pangle[pidx(pi)] >= ma {
                            pdef[pidx(pi)] = -1 - k as i32;
                        }
                    }
                }
            }
        }
        for &sei in &seia {
            let sel = self.mesh.surface_elements()[sidx(sei)];
            for j in 0..3 {
                pdef[pidx(sel[j])] += 1;
            }
            neighbors[sidx(sei)] = [(SurfaceElementIndex::INVALID, 0); 3];
            let index = sel.index();
            for j in 0..3 {
                let pi1 = sel[(j + 1) % 3];
                let pi2 = sel[(j + 2) % 3];
                if self.mesh.segment_between(pi1, pi2).is_some() {
                    continue;
                }
                for &sei_other in &elements_on_node[pidx(pi1)] {
                    if sei_other == sei {
                        continue;
                    }
                    let other = &self.mesh.surface_elements()[sidx(sei_other)];
                    if other.index() != index {
                        continue;
                    }
                    let mut pi1_other = -1i32;
                    let mut pi2_other = -1i32;
                    let mut common_edge = false;
                    for k in 0..3 {
                        if other[k] == pi1 {
                            pi1_other = k as i32;
                        }
                        if other[k] == pi2 {
                            pi2_other = k as i32;
                            common_edge = true;
                        }
                    }
                    if common_edge {
                        neighbors[sidx(sei)][j] = (sei_other, 3 - pi1_other - pi2_other);
                    }
                }
            }
        }

        let mut t = 4;
        let mut done = false;
        while !done && t >= 2 {
            let mut candidates: Vec<(SurfaceElementIndex, usize)> = Vec::new();
            for &t1 in &seia {
                let el = &self.mesh.surface_elements()[sidx(t1)];
                if el.is_deleted() || swapped[sidx(t1)] || el.np() != 3 {
                    continue;
                }
                for o1 in 0..3 {
                    if self.edge_swapping_one(usemetric, neighbors, swapped, t1, o1, t, pdef, cache, true) {
                        candidates.push((t1, o1));
                    }
                }
            }
            candidates.sort();
            for (t1, o1) in candidates {
                done |= self.edge_swapping_one(usemetric, neighbors, swapped, t1, o1, t, pdef, cache, false);
            }
            t -= 1;
        }

        // back to the defaults: the face's elements and points (swaps keep
        // to them)
        for &sei in &seia {
            sc.neighbors[sidx(sei)] = [(SurfaceElementIndex::INVALID, 0i32); 3];
            sc.swapped[sidx(sei)] = false;
            for &pi in self.mesh.surface_elements()[sidx(sei)].pnums() {
                sc.pdef[pidx(pi)] = 0;
                sc.pangle[pidx(pi)] = 0.0;
            }
        }
        for &pi in &face_points {
            sc.pdef[pidx(pi)] = 0;
            sc.pangle[pidx(pi)] = 0.0;
        }
        clear_point_rows(&mut sc.rows, &face_points);
        self.scratch = sc;
    }

    /// Tries to collapse the edge `pi1 pi2` by moving `pi2` into `pi1`
    /// (`CombineImproveEdge`); returns the change in badness.
    #[allow(clippy::too_many_arguments)]
    fn combine_improve_edge(
        &mut self,
        elementsonnode: &[Vec<SurfaceElementIndex>],
        normals: &[Vec3],
        fixed: &mut [bool],
        cache: &mut PointCaches,
        bufs: &mut (Vec<SurfaceElementIndex>, Vec<SurfaceElementIndex>),
        pi1: PointIndex,
        pi2: PointIndex,
        check_only: bool,
    ) -> f64 {
        if !pi1.is_valid() || !pi2.is_valid() {
            return 0.0;
        }
        if fixed[pidx(pi2)] {
            return 0.0;
        }
        let loch = 0.5 * (cache.h(self.mesh, pi1) + cache.h(self.mesh, pi2));
        let mut faceindex = FaceRegionIndex::INVALID;
        let (hasbothpi, hasonepi) = (&mut bufs.0, &mut bufs.1);
        hasbothpi.clear();
        hasonepi.clear();
        for &sei2 in &elementsonnode[pidx(pi1)] {
            let el2 = &self.mesh.surface_elements()[sidx(sei2)];
            if el2.is_deleted() {
                continue;
            }
            if el2[0] == pi2 || el2[1] == pi2 || el2[2] == pi2 {
                faceindex = el2.index();
                hasbothpi.push(sei2);
            }
        }
        if hasbothpi.is_empty() {
            return 0.0;
        }
        let nv = normals[pidx(pi2)];
        for &sei2 in &elementsonnode[pidx(pi2)] {
            let el2 = &self.mesh.surface_elements()[sidx(sei2)];
            if el2.is_deleted() {
                continue;
            }
            if !el2.pnums()[..3].contains(&pi1) {
                hasonepi.push(sei2);
            }
        }

        let mw = self.metricweight;
        let p = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();
        let mut bad1 = 0.0;
        let mut illegal1 = 0;
        let mut illegal2 = 0;
        for &sei in hasonepi.iter().chain(hasbothpi.iter()) {
            let el = &self.mesh.surface_elements()[sidx(sei)];
            bad1 += calc_triangle_badness_n(
                &p(self.mesh, el[0]),
                &p(self.mesh, el[1]),
                &p(self.mesh, el[2]),
                &nv,
                mw,
                loch,
            );
            illegal1 += 1 - i32::from(self.mesh.legal_trig(el));
        }
        let hb0 = &self.mesh.surface_elements()[sidx(hasbothpi[0])];
        let pos = hb0.pnums()[..3].iter().position(|&q| q == pi1).map_or(-1, |k| k as i32);
        // Pos returns -1 if absent, which indexes before the array upstream
        let gi1 = if pos >= 0 { hb0.geominfo()[pos as usize] } else { PointGeomInfo::default() };

        let mut bad2 = 0.0;
        for &sei in hasonepi.iter() {
            let mut el = self.mesh.surface_elements()[sidx(sei)];
            for i in 0..3 {
                if el[i] == pi2 {
                    el[i] = pi1;
                    el.geominfo_mut()[i] = gi1;
                }
            }
            let (q0, q1, q2) = (p(self.mesh, el[0]), p(self.mesh, el[1]), p(self.mesh, el[2]));
            bad2 += calc_triangle_badness_n(&q0, &q1, &q2, &nv, mw, loch);
            let hnv = (q1 - q0).cross(&(q2 - q0));
            if hnv * nv < 0.0 {
                bad2 += 1e10;
            }
            let mut elnormals = [Vec3::splat(0.0); 3];
            for l in 0..3 {
                let mut normal = normals[pidx(el[l])];
                if self.mesh.points()[pidx(el[l])].typ() != PointType::Surface {
                    let surfnr = self.mesh.face_descriptor(el.index()).expect("face descriptor").surfnr();
                    normal = cache.normal(self.geo, surfnr, el[l], &p(self.mesh, el[l]), &el.geominfo()[l]);
                }
                elnormals[l] = normal;
                if normal * nv < 0.5 {
                    bad2 += 1e10;
                }
            }
            if self.maxbend_cos > -2.0 {
                for l in 0..3 {
                    if el[l] == pi1 {
                        for m in 0..3 {
                            let lim =
                                if self.maxbend_cos < nv * elnormals[m] { self.maxbend_cos } else { nv * elnormals[m] };
                            if m != l && elnormals[l] * elnormals[m] < lim {
                                bad2 += 1e10;
                            }
                        }
                    }
                }
            }
            illegal2 += 1 - i32::from(self.mesh.legal_trig(&el));
        }

        let mut should = illegal2 <= illegal1 && bad2 < bad1 && bad2 < 1e4;
        if illegal2 < illegal1 {
            should = true;
            bad1 += 1e4;
        }
        let d_badness = f64::from(u8::from(should)) * (bad2 - bad1);
        if check_only {
            return d_badness;
        }
        if should {
            let mut gi = PointGeomInfo::default();
            for &sei in hasbothpi.iter() {
                let el1p = &self.mesh.surface_elements()[sidx(sei)];
                if el1p.is_deleted() || el1p.index() != faceindex {
                    continue;
                }
                for l in 0..el1p.np() {
                    if el1p[l] == pi1 {
                        gi = el1p.geominfo()[l];
                    }
                }
                break;
            }
            for &sei2 in &elementsonnode[pidx(pi2)] {
                let el = self.mesh.surface_element_mut(sei2).unwrap_or_else(|| unreachable!());
                if el.is_deleted() || el.pnums().contains(&pi1) {
                    continue;
                }
                for l in 0..el.np() {
                    if el[l] == pi2 {
                        el[l] = pi1;
                        el.geominfo_mut()[l] = gi;
                    }
                    fixed[pidx(el[l])] = true;
                }
            }
            for &sei in hasbothpi.iter() {
                self.mesh.surface_element_mut(sei).unwrap_or_else(|| unreachable!()).delete();
            }
        }
        d_badness
    }

    /// Edge collapsing on the current face (`CombineImprove`); runs
    /// [`split_improve`](Self::split_improve) first. Deleted elements stay
    /// until the next `Compress`.
    pub fn combine_improve(&mut self) {
        self.split_improve();
        let seia = self.mesh.surface_elements_of_face(self.faceindex);
        if check_mixed_element(self.mesh, &seia) {
            return;
        }
        let np = self.mesh.points().len();
        let mut sc = std::mem::take(&mut self.scratch);
        let face_points = fill_point_rows(self.mesh, self.faceindex, &mut sc.rows);
        let elementsonnode = &sc.rows;

        // the face's points in ascending order: the only non-empty rows
        let mut edges: Vec<(PointIndex, PointIndex)> = Vec::new();
        let mut local: Vec<(PointIndex, PointIndex)> = Vec::new();
        for &pi in &face_points {
            let row = &elementsonnode[pidx(pi)];
            local.clear();
            for &ei in row {
                let elem = &self.mesh.surface_elements()[sidx(ei)];
                if elem.is_deleted() {
                    continue;
                }
                for j in 0..3 {
                    let (mut a, mut b) = (elem[j], elem[(j + 1) % 3]);
                    if b < a {
                        std::mem::swap(&mut a, &mut b);
                    }
                    if a == pi {
                        local.push((a, b));
                    }
                }
            }
            local.sort();
            local.dedup();
            edges.extend_from_slice(&local);
        }

        // fixed and normals are read and written at the face's points only
        sc.fixed.resize(sc.fixed.len().max(np), false);
        sc.normals.resize(sc.normals.len().max(np), Vec3::splat(0.0));
        let fixed = &mut sc.fixed;
        for &pi in &face_points {
            fixed[pidx(pi)] = self.mesh.points()[pidx(pi)].typ() != PointType::Surface;
        }
        for &pi in self.mesh.locked_points() {
            if !elementsonnode[pidx(pi)].is_empty() {
                fixed[pidx(pi)] = true;
            }
        }
        sc.cache.reserve(np);
        let cache = &mut sc.cache;
        let mut bufs = (Vec::new(), Vec::new());
        let normals = &mut sc.normals;
        for &pi in &face_points {
            let p = pidx(pi);
            let row = &elementsonnode[p];
            if let Some(&first) = row.first() {
                let hel = &self.mesh.surface_elements()[sidx(first)];
                let pi = PointIndex::from_usize(p);
                for k in 0..3 {
                    if hel[k] == pi {
                        let surfnr = self.mesh.face_descriptor(hel.index()).expect("face descriptor").surfnr();
                        normals[p] =
                            cache.normal(self.geo, surfnr, pi, self.mesh.points()[p].point(), &hel.geominfo()[k]);
                        break;
                    }
                }
            }
        }

        let mut candidates: Vec<(f64, i64)> = Vec::new();
        for (i, &(pi1, pi2)) in edges.iter().enumerate() {
            let d = self.combine_improve_edge(elementsonnode, normals, fixed, cache, &mut bufs, pi1, pi2, true);
            if d < 0.0 {
                candidates.push((d, i as i64));
            }
            let d = self.combine_improve_edge(elementsonnode, normals, fixed, cache, &mut bufs, pi2, pi1, true);
            if d < 0.0 {
                candidates.push((d, -(i as i64)));
            }
        }
        candidates.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or_else(|| unreachable!()).then(a.1.cmp(&b.1)));
        for (_, ei) in candidates {
            let (mut pi1, mut pi2) = edges[ei.unsigned_abs() as usize];
            if ei < 0 {
                std::mem::swap(&mut pi1, &mut pi2);
            }
            self.combine_improve_edge(elementsonnode, normals, fixed, cache, &mut bufs, pi1, pi2, false);
        }
        for &pi in &face_points {
            sc.fixed[pidx(pi)] = false;
            sc.normals[pidx(pi)] = Vec3::splat(0.0);
        }
        clear_point_rows(&mut sc.rows, &face_points);
        self.scratch = sc;
    }

    /// Splits each illegal triangle and its neighbour across its longest
    /// non-segment edge at the edge's midpoint (`SplitImprove`). With no
    /// face set, runs on every face and compresses.
    pub fn split_improve(&mut self) {
        if !self.faceindex.is_valid() {
            self.mesh.calc_surfaces_of_node();
            for fi in 0..self.mesh.nfd() {
                self.faceindex = FaceRegionIndex::from_usize(fi);
                self.split_improve();
            }
            self.faceindex = FaceRegionIndex::INVALID;
            self.mesh.compress();
            return;
        }
        let faceindex = self.faceindex;
        let elements = self.mesh.surface_elements_of_face(faceindex);
        if elements.iter().any(|&e| self.mesh.surface_elements()[sidx(e)].np() != 3) {
            return;
        }
        // the elements on each non-segment edge: first and last
        let mut els_on_edge: netgen_gprim::fxhash::FxHashMap<
            [PointIndex; 2],
            (SurfaceElementIndex, SurfaceElementIndex),
        > = netgen_gprim::fxhash::FxHashMap::default();
        for &sei in &elements {
            let sel = &self.mesh.surface_elements()[sidx(sei)];
            for j in 0..3 {
                let (pi1, pi2) = (sel[(j + 1) % 3], sel[(j + 2) % 3]);
                if self.mesh.segment_between(pi1, pi2).is_some() {
                    continue;
                }
                let k = if pi1 < pi2 { [pi1, pi2] } else { [pi2, pi1] };
                els_on_edge.entry(k).and_modify(|e| e.1 = sei).or_insert((sei, sei));
            }
        }
        let p = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();
        for &sei in &elements {
            let sel = self.mesh.surface_elements()[sidx(sei)];
            if sel.is_deleted() || self.mesh.legal_trig(&sel) {
                continue;
            }
            let mut edge = [PointIndex::INVALID; 2];
            let mut edge_len = 0.0;
            let (mut pi1, mut pi2, mut pi3) = (PointIndex::INVALID, PointIndex::INVALID, PointIndex::INVALID);
            let (mut gi1, mut gi2, mut gi3) =
                (PointGeomInfo::default(), PointGeomInfo::default(), PointGeomInfo::default());
            for j in 1..4 {
                let (a, b) = (sel[(j - 1) % 3], sel[j % 3]);
                if self.mesh.segment_between(a, b).is_some() {
                    continue;
                }
                let len = (p(self.mesh, b) - p(self.mesh, a)).length();
                if len > edge_len {
                    edge = if a < b { [a, b] } else { [b, a] };
                    edge_len = len;
                    pi1 = a;
                    pi2 = b;
                    pi3 = sel[(j + 1) % 3];
                    gi1 = sel.geominfo()[(j - 1) % 3];
                    gi2 = sel.geominfo()[j % 3];
                    gi3 = sel.geominfo()[(j + 1) % 3];
                }
            }
            assert!(edge_len != 0.0, "Couldn't find edge to split, something is wrong");
            let (e0, e1) = els_on_edge[&edge];
            let other_i = if e0 == sei { e1 } else { e0 };
            let other = self.mesh.surface_elements()[sidx(other_i)];
            let mut pi4 = PointIndex::INVALID;
            let mut gi4 = PointGeomInfo::default();
            for j in 0..3 {
                if other[j] != pi1 && other[j] != pi2 {
                    pi4 = other[j];
                    gi4 = other.geominfo()[j];
                    break;
                }
            }
            let (p5, gi5) =
                self.geo.point_between(&p(self.mesh, pi1), &p(self.mesh, pi2), 0.5, faceindex.nr1(), &gi1, &gi2);
            let pi5 = self.mesh.add_point(p5);
            for tri in [
                [(pi1, gi1), (pi5, gi5), (pi3, gi3)],
                [(pi5, gi5), (pi2, gi2), (pi3, gi3)],
                [(pi1, gi1), (pi4, gi4), (pi5, gi5)],
                [(pi4, gi4), (pi2, gi2), (pi5, gi5)],
            ] {
                let mut e = netgen_mesh::Element2d::trig([tri[0].0, tri[1].0, tri[2].0]);
                e.set_index(faceindex);
                for k in 0..3 {
                    e.geominfo_mut()[k] = tri[k].1;
                }
                self.mesh.add_surface_element(e);
            }
            self.mesh.surface_element_mut(sei).unwrap_or_else(|| unreachable!()).delete();
            self.mesh.surface_element_mut(other_i).unwrap_or_else(|| unreachable!()).delete();
        }
    }

    /// Smooths the surface points of the current face (`ImproveMesh`).
    pub fn improve_mesh(&mut self, mp: &MeshingParameters) {
        crate::smoothing2::improve_mesh_2d(self, mp);
    }
}

/// Optimizes all faces of a surface mesh (`NetgenGeometry::OptimizeSurface`):
/// `mp.optsteps2d` times, for every face, the steps of `mp.optimize2d`
/// (`s`/`S` topological/metric edge swapping, `m` smoothing, `c`
/// combining), then `Compress`.
pub fn optimize_surface(mesh: &mut Mesh, geo: &dyn SurfaceGeometry, mp: &MeshingParameters) {
    {
        let mut meshopt = MeshOptimize2d::new(mesh, geo);
        for _ in 0..mp.optsteps2d {
            for fi in 0..meshopt.mesh.nfd() {
                meshopt.set_face_index(FaceRegionIndex::from_usize(fi));
                meshopt.set_metric_weight(mp.elsizeweight);
                let maxbend = geo.bent_edge_angle(mp);
                if maxbend > 0.0 {
                    meshopt.set_max_bend(maxbend);
                }
                for step in mp.optimize2d.chars() {
                    match step {
                        's' => meshopt.edge_swapping(false),
                        'S' => meshopt.edge_swapping(true),
                        'm' => meshopt.improve_mesh(mp),
                        'c' => meshopt.combine_improve(),
                        _ => {}
                    }
                }
            }
        }
    }
    mesh.calc_surfaces_of_node();
    mesh.compress();
}
