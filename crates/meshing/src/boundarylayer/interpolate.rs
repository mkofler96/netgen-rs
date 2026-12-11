//! Smoothing of the growth vectors (`boundarylayer_interpolate.cpp`): along
//! the edges the tangential parts are interpolated between the edge ends,
//! on the surfaces they are averaged over the neighbours.

use std::collections::BTreeSet;

use netgen_gprim::math::acos;
use netgen_gprim::Vec3;
use netgen_mesh::{Mesh, PointIndex, PointType, Segment, SurfaceElementIndex};

use super::{pidx, point2sel, test, BoundaryLayerTool, Gw};

/// A neighbour of a point on the surface (`detail::Neighbor`).
struct Neighbor {
    pi: PointIndex,
    sei: SurfaceElementIndex,
    weight: f64,
}

/// The surface neighbours of each point, weighted by inverse distance and
/// angle (`BuildNeighbors`).
fn build_neighbors(points: &[PointIndex], mesh: &Mesh) -> Vec<Vec<Neighbor>> {
    let p2sel = point2sel(mesh);
    let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();
    let mut neighbors = Vec::with_capacity(points.len());
    for &pi in points {
        let mut nb: Vec<Neighbor> = Vec::new();
        let mut angles = Vec::new();
        let mut inv_dists = Vec::new();
        for &sei in &p2sel[pidx(pi)] {
            let sel = &mesh.surface_elements()[sei.idx().expect("element")];
            for &pi1 in sel.pnums() {
                if pi1 == pi {
                    continue;
                }
                let pi2 = sel.pnums().iter().copied().find(|&q| q != pi && q != pi1).unwrap_or(pi1);
                nb.push(Neighbor { pi: pi1, sei, weight: 0.0 });
                inv_dists.push(1.0 / (pt(pi1) - pt(pi)).length());
                let dot = (pt(pi1) - pt(pi)).normalized() * (pt(pi2) - pt(pi)).normalized();
                angles.push(acos(dot));
            }
        }
        let mut sum_inv_dist = 0.0;
        for d in &inv_dists {
            sum_inv_dist += d;
        }
        let mut sum_angle = 0.0;
        for a in &angles {
            sum_angle += a;
        }
        let mut sum_weight = 0.0;
        for i in 0..inv_dists.len() {
            nb[i].weight = inv_dists[i] * angles[i] / sum_inv_dist / sum_angle;
            sum_weight += nb[i].weight;
        }
        for n in nb.iter_mut() {
            n.weight /= sum_weight;
        }
        neighbors.push(nb);
    }
    neighbors
}

impl BoundaryLayerTool<'_> {
    fn ensure_gw(&mut self, pi: PointIndex) -> (Gw, f64) {
        let th = self.total_height;
        *self.growth_vector_map.entry(pi).or_insert((Gw::Point(pi), th))
    }

    fn get_gw(&mut self, pi: PointIndex) -> Vec3 {
        let (g, h) = self.ensure_gw(pi);
        h * self.gw(g)
    }

    fn add_gw(&mut self, pi: PointIndex, v: Vec3) {
        let (g, h) = self.ensure_gw(pi);
        *self.gw_mut(g) += 1.0 / h * v;
    }

    /// The tangent of edge `index` at `pi` from its two neighbours on it
    /// (`getEdgeTangent`).
    fn edge_tangent(&self, pi: PointIndex, index: i32, segs: &[Segment]) -> Vec3 {
        let mut pts: Vec<PointIndex> = Vec::new();
        for seg in segs {
            if seg.index().nr1() != index {
                continue;
            }
            let other = if seg[0] == pi { seg[1] } else { seg[0] };
            if !pts.contains(&other) {
                pts.push(other);
            }
        }
        assert!(pts.len() == 2, "Something went wrong in getEdgeTangent!");
        (self.pt(pts[1]) - self.pt(pts[0])).normalized()
    }

    /// Interpolates the tangential growth along the new edges
    /// (`InterpolateGrowthVectors`).
    pub(crate) fn interpolate_growth_vectors(&mut self) {
        self.point_types = self.mesh.points().iter().map(|p| p.typ()).collect();
        let mut new_max_edge_nr = self.max_edge_nr;
        for seg in self.segments.iter().chain(self.new_segments.iter()) {
            new_max_edge_nr = new_max_edge_nr.max(seg.index().nr1());
        }
        if self.max_edge_nr >= new_max_edge_nr {
            return;
        }
        let all: Vec<Segment> = self.segments.iter().chain(self.new_segments.iter()).copied().collect();
        let mut edgenr2seg: Vec<Vec<usize>> = vec![Vec::new(); new_max_edge_nr as usize + 1];
        let mut point2seg: Vec<Vec<usize>> = vec![Vec::new(); self.mesh.points().len()];
        for (i, seg) in all.iter().enumerate() {
            edgenr2seg[seg.index().nr1() as usize].push(i);
            point2seg[pidx(seg[0])].push(i);
            point2seg[pidx(seg[1])].push(i);
        }
        for t in point2seg.iter_mut() {
            t.sort();
        }

        for edgenr in 1..=new_max_edge_nr {
            let mut no_angles = true;
            let mut faces: Vec<SurfaceElementIndex> = Vec::new();
            for &si in &edgenr2seg[edgenr as usize] {
                let seg = all[si];
                faces.clear();
                if pidx(seg[0]) < self.p2sel.len() {
                    for &sei in &self.p2sel[pidx(seg[0])] {
                        let fi = self.mesh.surface_elements()[sei.idx().expect("element")].index().nr1();
                        if test(&self.moved_surfaces, fi)
                            && self.p2sel.get(pidx(seg[1])).is_some_and(|r| r.contains(&sei))
                        {
                            faces.push(sei);
                        }
                    }
                }
                let sel = |sei: SurfaceElementIndex| self.mesh.surface_elements()[sei.idx().expect("element")];
                if faces.len() == 2 && sel(faces[0]).index() != sel(faces[1]).index() {
                    let n0 = self.normal_of(&sel(faces[0]));
                    let n1 = self.normal_of(&sel(faces[1]));
                    if n0 * n1 < 0.99 {
                        no_angles = false;
                    }
                } else {
                    no_angles = false;
                }
            }
            if no_angles {
                for &si in &edgenr2seg[edgenr as usize] {
                    for k in 0..2 {
                        let pi = all[si][k];
                        if pi >= self.first_new_pi {
                            continue;
                        }
                        match self.point_types[pidx(pi)] {
                            PointType::Edge => self.point_types[pidx(pi)] = PointType::Surface,
                            PointType::Fixed => {
                                let mut n = Vec3::splat(0.0);
                                for &sei in &self.p2sel[pidx(pi)] {
                                    n += self.normal_of(&self.mesh.surface_elements()[sei.idx().expect("element")]);
                                }
                                n.normalize();
                                let is_corner = self.p2sel[pidx(pi)].iter().any(|&sei| {
                                    self.normal_of(&self.mesh.surface_elements()[sei.idx().expect("element")]) * n
                                        < 0.99
                                });
                                if !is_corner {
                                    self.point_types[pidx(pi)] = PointType::Surface;
                                }
                            }
                            _ => {}
                        }
                    }
                }
            }
        }

        for edgenr in self.max_edge_nr + 1..=new_max_edge_nr {
            let mut edge_len = 0.0;
            let mut any_grows = false;
            let is_end_point = |pi: PointIndex| {
                let segs = &point2seg[pidx(pi)];
                if segs.len() == 1 {
                    return true;
                }
                let first = all[segs[0]].index();
                segs.iter().any(|&s| all[s].index() != first)
            };
            let mut points: Vec<PointIndex> = Vec::new();
            for &si in &edgenr2seg[edgenr as usize] {
                let seg = all[si];
                if self.get_gw(seg[0]).length2() != 0.0 || self.get_gw(seg[1]).length2() != 0.0 {
                    any_grows = true;
                }
                if points.is_empty() {
                    for i in 0..2 {
                        if is_end_point(seg[i]) {
                            points.push(seg[i]);
                            points.push(seg[1 - i]);
                            edge_len += (self.pt(seg[1]) - self.pt(seg[0])).length();
                            break;
                        }
                    }
                }
            }
            if !any_grows || points.is_empty() {
                continue;
            }
            let mut points_set: BTreeSet<PointIndex> = BTreeSet::new();
            points_set.insert(points[0]);
            points_set.insert(points[1]);
            let mut point_found = true;
            while point_found {
                if is_end_point(*points.last().expect("point")) {
                    break;
                }
                point_found = false;
                let plast = *points.last().expect("point");
                for &si in &point2seg[pidx(plast)] {
                    let seg = all[si];
                    if seg.index().nr1() != edgenr {
                        continue;
                    }
                    if plast != seg[0] && plast != seg[1] {
                        continue;
                    }
                    let pnew = if plast == seg[0] { seg[1] } else { seg[0] };
                    if points_set.contains(&pnew) && (pnew != points[0] || points.len() == 2) {
                        continue;
                    }
                    edge_len += (self.pt(plast) - self.pt(pnew)).length();
                    points.push(pnew);
                    points_set.insert(pnew);
                    point_found = true;
                    break;
                }
            }
            if !point_found {
                continue;
            }
            let (first, last) = (points[0], *points.last().expect("point"));
            if self.get_gw(first).length2() == 0.0 && self.get_gw(last).length2() == 0.0 {
                continue;
            }
            let t1 = (self.pt(points[1]) - self.pt(points[0])).normalized();
            let gt1 = self.get_gw(first) * t1 * t1;
            let t2 = (self.pt(last) - self.pt(points[points.len() - 2])).normalized();
            let gt2 = self.get_gw(last) * t2 * t2;
            let mut len = 0.0;
            for i in 1..points.len() - 1 {
                let pi = points[i];
                len += (self.pt(pi) - self.pt(points[i - 1])).length();
                let segs: Vec<Segment> = point2seg[pidx(pi)].iter().map(|&s| all[s]).collect();
                let t = self.edge_tangent(pi, edgenr, &segs);
                let lam = len / edge_len;
                let interpol = (1.0 - lam) * (gt1 * t) * t + lam * (gt2 * t) * t;
                self.add_gw(pi, interpol);
            }
        }
    }

    /// Averages the tangential growth over the surface neighbours
    /// (`InterpolateSurfaceGrowthVectors`).
    pub(crate) fn interpolate_surface_growth_vectors(&mut self) {
        let np_old = self.np;
        let has_moved = |s: &Self, pi: PointIndex| {
            pidx(pi) >= np_old || !s.mapto[pidx(pi)].is_empty() || s.special_boundary_points.contains_key(&pi)
        };
        let mut points_set: BTreeSet<PointIndex> = BTreeSet::new();
        for sel in self.mesh.surface_elements() {
            for &pi in sel.pnums() {
                if self.point_types[pidx(pi)] == PointType::Surface && has_moved(self, pi) {
                    points_set.insert(pi);
                }
            }
        }
        let points: Vec<PointIndex> = points_set.into_iter().collect();
        let mut corrections = vec![Vec3::splat(0.0); self.mesh.points().len()];
        let neighbors = build_neighbors(&points, self.mesh);
        let surf_normals: Vec<Vec3> = self.mesh.surface_elements().iter().map(|sel| self.normal_of(sel)).collect();

        const N_STEPS: usize = 64;
        for _step in 0..N_STEPS {
            // upstream's inner loop variable shadows the step: lambda follows
            // the point's position in the list
            for i in 0..points.len() {
                let pi = points[i];
                let p_neighbors = &neighbors[i];
                let mut g_vectors = Vec::with_capacity(p_neighbors.len());
                let mut max_len = 0.0f64;
                let mut sum_len = 0.0;
                for s in p_neighbors {
                    let mut gw_other = self.growthvectors[pidx(s.pi)] + corrections[pidx(s.pi)];
                    let n = surf_normals[s.sei.idx().expect("element")];
                    gw_other = gw_other - (gw_other * n) * n;
                    let len = gw_other.length2();
                    sum_len += len;
                    max_len = max_len.max(len);
                    g_vectors.push(gw_other);
                }
                if max_len == 0.0 {
                    continue;
                }
                let mut lambda = 0.0;
                if i as f64 > N_STEPS as f64 / 4.0 {
                    lambda = 2.0 * (i as f64 - N_STEPS as f64 / 4.0) / (N_STEPS as f64 / 2.0);
                }
                lambda = lambda.min(1.0);
                let mut correction = Vec3::splat(0.0);
                for k in 0..p_neighbors.len() {
                    let v = g_vectors[k];
                    let weight = lambda * p_neighbors[k].weight + (1.0 - lambda) * v.length2() / sum_len;
                    correction += weight * v;
                }
                corrections[pidx(pi)] = correction;
            }
        }
        for &pi in &points {
            self.growthvectors[pidx(pi)] += corrections[pidx(pi)];
        }
    }

    /// Smooths the displacement of the moved boundaries' points over the
    /// original surface (`FixSurfaceElements`).
    pub(crate) fn fix_surface_elements(&mut self) {
        self.non_bl_growth_vectors.clear();
        let mut points_set: BTreeSet<PointIndex> = BTreeSet::new();
        for k in 0..self.nse {
            let sel = &self.mesh.surface_elements()[k];
            if sel.np() == 3 && test(&self.is_boundary_moved, sel.index().nr1()) {
                for &pi in sel.pnums() {
                    if self.point_types[pidx(pi)] == PointType::Surface {
                        points_set.insert(pi);
                    }
                }
            }
        }
        let points: Vec<PointIndex> = points_set.into_iter().collect();
        let mut corrections = vec![Vec3::splat(0.0); self.mesh.points().len()];
        let neighbors = build_neighbors(&points, self.mesh);
        let ensure = |s: &mut Self, pi: PointIndex| -> (Gw, f64) {
            if !s.growth_vector_map.contains_key(&pi) {
                s.non_bl_growth_vectors.insert(pi, Vec3::splat(0.0));
                s.growth_vector_map.insert(pi, (Gw::NonBl(pi), 1.0));
            }
            s.growth_vector_map[&pi]
        };

        const N_STEPS: usize = 32;
        for _step in 0..N_STEPS {
            for i in 0..points.len() {
                let pi = points[i];
                let mut g_vectors = Vec::with_capacity(neighbors[i].len());
                let mut max_len = 0.0f64;
                let mut sum_len = 0.0;
                for s in &neighbors[i] {
                    let (g, h) = ensure(self, s.pi);
                    let v = h * self.gw(g) + corrections[pidx(s.pi)];
                    let len = v.length2();
                    sum_len += len;
                    max_len = max_len.max(len);
                    g_vectors.push(v);
                }
                if max_len == 0.0 {
                    continue;
                }
                let mut lambda = 0.0;
                if i as f64 > N_STEPS as f64 / 4.0 {
                    lambda = 2.0 * (i as f64 - N_STEPS as f64 / 4.0) / (N_STEPS as f64 / 2.0);
                }
                lambda = lambda.min(1.0);
                let mut correction = Vec3::splat(0.0);
                for k in 0..neighbors[i].len() {
                    let v = g_vectors[k];
                    let weight = lambda * neighbors[i][k].weight + (1.0 - lambda) * v.length2() / sum_len;
                    correction += weight * v;
                }
                corrections[pidx(pi)] = correction;
            }
        }
        for &pi in &points {
            let (g, h) = ensure(self, pi);
            *self.gw_mut(g) += 1.0 / h * corrections[pidx(pi)];
        }
    }
}
