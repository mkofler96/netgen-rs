//! 2D Delaunay meshing of a domain (`delaunay2d.cpp`): the mesh size tree
//! is filled with points (`BlockFillLocalH`), all points are triangulated
//! by Bowyer-Watson insertion, boundary edges are recovered by swaps and the
//! triangles inside the front are kept.

use netgen_gprim::fxhash::FxHashMap as HashMap;

use netgen_gprim::{dist, dist2, BBox, DelaunayTree2, Point2, Point3, Vec2};
use netgen_mesh::{
    Element2d, ElementType, FaceRegion, FaceRegionIndex, Front2Inside, LocalH, Mesh, PointIndex, Segment,
    SurfaceElementIndex,
};

use crate::adfront2::AdFront2;
use crate::improve2::point_to_surface_elements;
use crate::meshing2::Meshing2;
use crate::params::MeshingParameters;

fn p2(p: &Point3) -> Point2 {
    Point2::from([p[0], p[1]])
}

fn p3(p: Point2) -> Point3 {
    Point3::from([p[0], p[1], 0.0])
}

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point index")
}

impl Front2Inside for AdFront2 {
    fn n_lines(&self) -> usize {
        self.nfl() as usize
    }

    fn line_points(&self, i: usize) -> (Point3, Point3) {
        let l = self.lines()[i].l();
        (*self.point(l[0]).p(), *self.point(l[1]).p())
    }

    fn same_side(&self, lp1: &Point2, lp2: &Point2, testlines: Option<&[usize]>) -> bool {
        let mut cnt = 0;
        let mut test = |i: usize| {
            let line = &self.lines()[i];
            if !line.valid() {
                return;
            }
            let l = line.l();
            let p1 = p2(self.point(l[0]).p());
            let q2 = p2(self.point(l[1]).p());
            // p1 + alpha v = lp1 + beta vl
            let v = q2 - p1;
            let vl = *lp2 - *lp1;
            let (m00, m10, m01, m11) = (v[0], v[1], -vl[0], -vl[1]);
            let rhs = *lp1 - p1;
            let det = m00 * m11 - m01 * m10;
            if det == 0.0 {
                return;
            }
            let idet = 1.0 / det;
            let (i00, i01, i10, i11) = (idet * m11, -idet * m01, -idet * m10, idet * m00);
            let s0 = i00 * rhs[0] + i01 * rhs[1];
            let s1 = i10 * rhs[0] + i11 * rhs[1];
            if (0.0..=1.0).contains(&s0) && (0.0..=1.0).contains(&s1) {
                cnt += 1;
            }
        };
        match testlines {
            Some(t) => t.iter().for_each(|&i| test(i)),
            None => (0..self.lines().len()).for_each(&mut test),
        }
        cnt % 2 == 0
    }
}

/// A triangle with its circumcircle (`DelaunayTrig`).
#[derive(Clone, Copy, Debug)]
struct DelaunayTrig {
    pnums: [PointIndex; 3],
    c: Point2,
    r: f64,
    rad2: f64,
    visited_pi: PointIndex,
}

impl DelaunayTrig {
    fn new(p0: PointIndex, p1: PointIndex, p2: PointIndex, points: &[Point2]) -> Self {
        let (a, b, c) = (points[pidx(p0)], points[pidx(p1)], points[pidx(p2)]);
        let v1 = b - a;
        let v2 = c - a;
        // CalcInverse of the 2x2 matrix with rows v1, v2
        let det = v1[0] * v2[1] - v1[1] * v2[0];
        let (i00, i01, i10, i11) = if det == 0.0 {
            (0.0, 0.0, 0.0, 0.0)
        } else {
            let idet = 1.0 / det;
            (idet * v2[1], -idet * v1[1], -idet * v2[0], idet * v1[0])
        };
        let rhs0 = 0.5 * (v1 * v1);
        let rhs1 = 0.5 * (v2 * v2);
        let sol = Vec2::from([i00 * rhs0 + i01 * rhs1, i10 * rhs0 + i11 * rhs1]);
        let center = a + sol;
        let rad2 = dist2(&center, &a);
        Self { pnums: [p0, p1, p2], c: center, r: rad2.sqrt(), rad2, visited_pi: PointIndex::INVALID }
    }

    fn is_valid(&self) -> bool {
        self.pnums[0].is_valid()
    }
}

/// The point to insert lies in no circumcircle (upstream's "point not in
/// any circle").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PointNotInAnyCircle(pub PointIndex);

/// A Delaunay triangulation grown point by point (`DelaunayMesh`).
struct DelaunayMesh {
    edge_to_trig: HashMap<(PointIndex, PointIndex), [i32; 2]>,
    trigs: Vec<DelaunayTrig>,
    tree: DelaunayTree2,
    intersecting: Vec<usize>,
    edges: Vec<(PointIndex, PointIndex)>,
}

fn sorted(a: PointIndex, b: PointIndex) -> (PointIndex, PointIndex) {
    if b < a {
        (b, a)
    } else {
        (a, b)
    }
}

impl DelaunayMesh {
    /// Starts with a triangle around `bbox`, whose corners are appended to
    /// `points`.
    fn new(points: &mut Vec<Point2>, mut bbox: BBox<2>) -> Self {
        let (pmin, pmax) = (*bbox.pmin(), *bbox.pmax());
        let vdiag = pmax - pmin;
        let w = vdiag[0];
        let h = vdiag[1];
        let q0 = pmin + Vec2::from([-3.0 * h, -h]);
        let q1 = pmin + Vec2::from([w + 3.0 * h, -h]);
        let q2 = bbox.center() + Vec2::from([0.0, 1.5 * h + 0.5 * w]);
        for q in [q0, q1, q2] {
            bbox.add(&q);
        }
        let mut dm = Self {
            edge_to_trig: HashMap::default(),
            trigs: Vec::new(),
            tree: DelaunayTree2::new(*bbox.pmin(), *bbox.pmax()),
            intersecting: Vec::new(),
            edges: Vec::new(),
        };
        let pi0 = PointIndex::from_usize(points.len());
        points.push(q0);
        let pi1 = PointIndex::from_usize(points.len());
        points.push(q1);
        let pi2 = PointIndex::from_usize(points.len());
        points.push(q2);
        dm.append_trig(pi0, pi1, pi2, points);
        dm
    }

    fn edge(&self, eli: usize, edge: usize) -> (PointIndex, PointIndex) {
        let t = &self.trigs[eli].pnums;
        sorted(t[(edge + 1) % 3], t[(edge + 2) % 3])
    }

    fn neighbour(&self, eli: usize, edge: usize) -> i32 {
        match self.edge_to_trig.get(&self.edge(eli, edge)) {
            None => -1,
            Some(i2) => {
                if i2[0] == eli as i32 {
                    i2[1]
                } else {
                    i2[0]
                }
            }
        }
    }

    fn set_neighbour(&mut self, eli: usize, edge: usize) {
        let e = self.edge(eli, edge);
        match self.edge_to_trig.get_mut(&e) {
            None => {
                self.edge_to_trig.insert(e, [eli as i32, -1]);
            }
            Some(i2) => {
                if i2[0] == -1 {
                    i2[0] = eli as i32;
                } else if i2[1] == -1 {
                    i2[1] = eli as i32;
                }
            }
        }
    }

    fn unset_neighbours(&mut self, eli: usize) {
        for edge in 0..3 {
            let e = self.edge(eli, edge);
            let i2 = self.edge_to_trig.get_mut(&e).expect("edge of a triangle not in the table");
            if i2[0] == eli as i32 {
                i2[0] = i2[1];
            }
            i2[1] = -1;
        }
    }

    fn append_trig(&mut self, pi0: PointIndex, pi1: PointIndex, pi2: PointIndex, points: &[Point2]) {
        let el = DelaunayTrig::new(pi0, pi1, pi2, points);
        self.trigs.push(el);
        let ti = self.trigs.len() - 1;
        let rv = Vec2::from([el.r, el.r]);
        self.tree.insert(&(el.c - rv), &(el.c + rv), ti);
        for i in 0..3 {
            self.set_neighbour(ti, i);
        }
    }

    /// The triangles whose circumcircle contains point `pi_new` (or that
    /// it lies outside of, within tolerance) and the boundary of their
    /// union (`CalcIntersecting`).
    fn calc_intersecting(&mut self, pi_new: PointIndex, points: &[Point2]) -> Result<(), PointNotInAnyCircle> {
        let newp = points[pidx(pi_new)];
        self.intersecting.clear();
        self.edges.clear();

        let mut definitive: i32 = -1;
        let mut minquot = 1e20;
        let trigs = &self.trigs;
        self.tree.get_first_intersecting(&newp, &newp, |i_trig| {
            let trig = &trigs[i_trig];
            let rad2 = trig.rad2;
            let d2 = dist2(&trig.c, &newp);
            if d2 >= rad2 {
                return false;
            }
            if d2 < 0.999 * rad2 {
                definitive = i_trig as i32;
                return true;
            }
            if definitive == -1 || d2 < 0.99 * minquot * rad2 {
                minquot = d2 / rad2;
                definitive = i_trig as i32;
            }
            false
        });

        if definitive == -1 {
            for (i_trig, trig) in self.trigs.iter().enumerate() {
                if !trig.is_valid() {
                    continue;
                }
                let d2 = dist2(&trig.c, &newp);
                if d2 < (1.0 - 1e-10) * trig.rad2 {
                    definitive = i_trig as i32;
                    break;
                }
            }
        }
        if definitive == -1 {
            return Err(PointNotInAnyCircle(pi_new));
        }
        let definitive = definitive as usize;

        let mut trigs_to_visit = vec![definitive];
        self.intersecting.push(definitive);
        self.trigs[definitive].visited_pi = pi_new;

        while let Some(ti) = trigs_to_visit.pop() {
            self.trigs[ti].visited_pi = pi_new;
            for ei in 0..3 {
                let nb = self.neighbour(ti, ei);
                if nb == -1 {
                    continue;
                }
                let nb = nb as usize;
                if self.trigs[nb].visited_pi == pi_new {
                    continue;
                }
                self.trigs[nb].visited_pi = pi_new;
                let trig_nb = &self.trigs[nb];
                let mut is_intersecting = dist2(&newp, &trig_nb.c) < trig_nb.rad2 * (1.0 + 1e-12);
                if !is_intersecting {
                    let trig = &self.trigs[ti].pnums;
                    let q0 = points[pidx(trig[(ei + 1) % 3])];
                    let q1 = points[pidx(trig[(ei + 2) % 3])];
                    let q2 = points[pidx(trig[ei])];
                    let v = q1 - q0;
                    let mut n = Vec2::from([-v[1], v[0]]);
                    let l = n.length();
                    n /= l;
                    let mut d = n * (newp - q1);
                    let scal = n * (q2 - q1);
                    if scal > 0.0 {
                        d *= -1.0;
                    }
                    if d > -1e-10 {
                        is_intersecting = true;
                    }
                }
                if is_intersecting {
                    trigs_to_visit.push(nb);
                    self.intersecting.push(nb);
                }
            }
        }

        // find outer edges
        for &j in &self.intersecting {
            let trig = &self.trigs[j].pnums;
            for k in 0..3 {
                let edge = sorted(trig[k], trig[(k + 1) % 3]);
                if let Some(l) = self.edges.iter().position(|&e| e == edge) {
                    self.edges.remove(l);
                } else {
                    self.edges.push(edge);
                }
            }
        }
        Ok(())
    }

    /// Inserts point `pi_new` (`AddPoint`).
    fn add_point(&mut self, pi_new: PointIndex, points: &[Point2]) -> Result<(), PointNotInAnyCircle> {
        self.calc_intersecting(pi_new, points)?;
        let intersecting = std::mem::take(&mut self.intersecting);
        for &j in &intersecting {
            self.unset_neighbours(j);
            self.trigs[j].pnums = [PointIndex::INVALID; 3];
        }
        let edges = std::mem::take(&mut self.edges);
        for &(a, b) in &edges {
            self.append_trig(a, b, pi_new, points);
        }
        for &j in &intersecting {
            self.tree.delete_element(j);
        }
        self.intersecting = intersecting;
        self.edges = edges;
        Ok(())
    }
}

/// Position of a triangle or edge relative to the front.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Position {
    Unknown,
    Boundary,
    Inside,
    Outside,
}

impl Meshing2<'_> {
    /// Fills the inside of the front with points where the mesh size tree
    /// is coarse, plus points outside for a smooth grading
    /// (`BlockFillLocalH`).
    fn block_fill_local_h_2d(&mut self, mesh: &mut Mesh, mp: &MeshingParameters) {
        let filldist = mp.filldist;
        let mut bbox: BBox<3> = BBox::empty();
        let mut maxh: f64 = 0.0;
        let nfl = self.adfront.nfl() as usize;
        let line_pts = |front: &AdFront2, i: usize| front.line_points(i);
        for i in 0..nfl {
            let (q1, q2) = line_pts(&self.adfront, i);
            maxh = maxh.max(dist(&q1, &q2));
            bbox.add(&q1);
            bbox.add(&q2);
        }
        let d = bbox.diam();
        bbox.increase(d / 2.0);
        let meshbox = bbox;

        let mut loch2 = LocalH::new(*bbox.pmin(), *bbox.pmax(), 1.0, 2);
        if mp.maxh < maxh {
            maxh = mp.maxh;
        }

        let mut npoints;
        loop {
            let lh = mesh.local_h_mut(1).expect("mesh size tree");
            lh.clear_root_flags();
            for i in 0..nfl {
                let (q1, q2) = line_pts(&self.adfront, i);
                let mut b = BBox::from_point(q1);
                b.add(&q2);
                let filld = filldist * b.diam();
                b.increase(filld);
                lh.cut_boundary(&b);
            }
            lh.find_inner_boxes_2d(&self.adfront);
            npoints = lh.inner_points();
            let mut changed = false;
            for p in &npoints {
                if lh.get_h(*p) > 1.2 * maxh {
                    lh.set_h(*p, maxh);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }

        let prims = [211, 223, 227, 229, 233, 239, 241, 251, 257, 263];
        let mut pi = 0;
        if !npoints.is_empty() {
            while npoints.len() % prims[pi] == 0 {
                pi += 1;
            }
        }
        let prim = prims[pi];
        for i in 0..npoints.len() {
            let hi = (prim * i) % npoints.len();
            if meshbox.contains(&npoints[hi]) {
                let gpnum = mesh.add_point(npoints[hi]);
                self.adfront.add_point(npoints[hi], gpnum, None, true);
            }
        }

        // find outer points
        loch2.clear_flags();
        for i in 0..nfl {
            let (q1, q2) = line_pts(&self.adfront, i);
            let mut b = BBox::from_point(q1);
            b.add(&q2);
            loch2.set_h(b.center(), b.diam());
        }
        for i in 0..nfl {
            let (q1, q2) = line_pts(&self.adfront, i);
            let mut b = BBox::from_point(q1);
            b.add(&q2);
            b.increase(filldist * b.diam());
            loch2.cut_boundary(&b);
        }
        loch2.find_inner_boxes_2d(&self.adfront);

        // outer points: smooth mesh grading
        for p in loch2.outer_points() {
            if meshbox.contains(&p) {
                let gpnum = mesh.add_point(p);
                self.adfront.add_point(p, gpnum, None, true);
            }
        }
    }

    /// Meshes domain `domainnr` by Delaunay triangulation instead of the
    /// advancing front (`Delaunay`). New elements get index `domainnr`.
    ///
    /// # Errors
    ///
    /// If a point lies in no circumcircle (upstream throws).
    pub fn delaunay(
        &mut self,
        mesh: &mut Mesh,
        domainnr: i32,
        mp: &MeshingParameters,
    ) -> Result<(), PointNotInAnyCircle> {
        let first_point_blockfill = mesh.points().len();
        self.block_fill_local_h_2d(mesh, mp);
        let last_point_blockfill = mesh.points().len();

        // bounding box for the starting triangle
        let mut bbox: BBox<2> = BBox::empty();
        let mut add = |p: Point2| bbox.add(&p);
        for i in 0..self.adfront.nfl() as usize {
            let (q1, q2) = self.adfront.line_points(i);
            add(p2(&q1));
            add(p2(&q2));
        }
        for k in first_point_blockfill..last_point_blockfill {
            add(p2(mesh.points()[k].point()));
        }
        for &lp in mesh.locked_points() {
            add(p2(mesh.points()[pidx(lp)].point()));
        }

        let mut add_point = vec![false; mesh.points().len() + 1];
        let mut addpoints: Vec<PointIndex> = Vec::new();
        for line in self.adfront.lines() {
            for j in 0..2 {
                let pnum = self.adfront.point(line.l()[j]).global_index();
                if !add_point[pidx(pnum)] {
                    addpoints.push(pnum);
                }
                add_point[pidx(pnum)] = true;
            }
        }

        let mut tempmesh = Mesh::new();
        tempmesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 0));
        tempmesh.add_face_descriptor(FaceRegion::new(2, 1, 0, 0));
        tempmesh.add_face_descriptor(FaceRegion::new(3, 1, 0, 0));

        let mut compress: Vec<PointIndex> = Vec::new();
        let mut icompress = vec![PointIndex::INVALID; mesh.points().len()];
        let mut temp_points: Vec<Point2> = Vec::new();
        let blockfill = (first_point_blockfill..last_point_blockfill).map(PointIndex::from_usize);
        for pi in addpoints.iter().copied().chain(blockfill) {
            let p = *mesh.points()[pidx(pi)].point();
            icompress[pidx(pi)] = tempmesh.add_point(p);
            compress.push(pi);
            temp_points.push(p2(&p));
        }
        let npts = temp_points.len();
        let mut dmesh = DelaunayMesh::new(&mut temp_points, bbox);
        for k in 0..npts {
            dmesh.add_point(PointIndex::from_usize(k), &temp_points)?;
        }
        for k in 0..3 {
            tempmesh.add_point(p3(temp_points[npts + k]));
        }

        for line in self.adfront.lines() {
            let mut seg = Segment::default();
            for j in 0..2 {
                seg[j] = icompress[pidx(self.adfront.point(line.l()[j]).global_index())];
            }
            tempmesh.add_segment(seg);
        }

        for trig in &dmesh.trigs {
            if !trig.is_valid() {
                continue;
            }
            let mut el = Element2d::new(ElementType::Trig).unwrap_or_else(|_| unreachable!());
            for k in 0..3 {
                el[k] = trig.pnums[k];
            }
            el.set_index(FaceRegionIndex::from_nr1(1));
            tempmesh.add_surface_element(el);
        }

        let tp = |m: &Mesh, pi: PointIndex| p2(m.points()[pidx(pi)].point());
        let sel =
            |m: &Mesh, sei: SurfaceElementIndex| m.surface_elements()[sei.idx().unwrap_or_else(|| unreachable!())];

        let mut conforming = false;
        while !conforming {
            conforming = true;
            let mut marked = vec![false; tempmesh.points().len() + 1];
            // check for trigs cutting a boundary edge (non-conforming mesh)
            let point_to_trigs = point_to_surface_elements(&tempmesh, FaceRegionIndex::INVALID);
            for si in 0..tempmesh.segments().len() {
                let seg = tempmesh.segments()[si];
                let pi0 = seg[0];
                let mut pi1 = seg[1];
                if marked[pidx(pi0)] || marked[pidx(pi1)] {
                    continue;
                }
                let mut count_adjacent = 0;
                for &sei in &point_to_trigs[pidx(pi0)] {
                    let el = sel(&tempmesh, sei);
                    for i in 0..3 {
                        if el[i] == pi1 {
                            count_adjacent += 1;
                        }
                    }
                }
                if count_adjacent == 2 {
                    continue;
                }
                let mut pi2 = PointIndex::INVALID;
                let mut pi3 = PointIndex::INVALID;
                let mut cutting: Vec<SurfaceElementIndex> = Vec::new();
                for &sei in &point_to_trigs[pidx(pi0)] {
                    let el = sel(&tempmesh, sei);
                    pi2 = if el[0] == pi0 { el[1] } else { el[0] };
                    pi3 = if el[2] == pi0 { el[1] } else { el[2] };
                    let (mut alpha, mut beta) = (0.0, 0.0);
                    let itype = crate::boundarylayer::layer2d::intersect(
                        tp(&tempmesh, pi0),
                        tp(&tempmesh, pi1),
                        tp(&tempmesh, pi2),
                        tp(&tempmesh, pi3),
                        &mut alpha,
                        &mut beta,
                    );
                    if itype == crate::boundarylayer::layer2d::Intersection::X {
                        cutting.push(sei);
                        break;
                    }
                }
                if cutting.is_empty() {
                    continue;
                }
                for &sei in &point_to_trigs[pidx(pi2)] {
                    if sei == cutting[0] {
                        continue;
                    }
                    let el = sel(&tempmesh, sei);
                    for i in 0..3 {
                        if el[i] == pi3 {
                            cutting.push(sei);
                        }
                    }
                }
                // two trigs cutting a boundary edge: swap
                if cutting.len() == 2 {
                    conforming = false;
                    if marked[pidx(pi2)] || marked[pidx(pi3)] {
                        continue;
                    }
                    let el1 = sel(&tempmesh, cutting[1]);
                    pi1 = PointIndex::from_usize((pidx(el1[0]) + pidx(el1[1]) + pidx(el1[2])) - pidx(pi2) - pidx(pi3));
                    if marked[pidx(pi1)] {
                        continue;
                    }
                    for q in [pi0, pi1, pi2, pi3] {
                        marked[pidx(q)] = true;
                    }
                    let e0 = tempmesh.surface_element_mut(cutting[0]).unwrap_or_else(|| unreachable!());
                    e0[0] = pi2;
                    e0[1] = pi1;
                    e0[2] = pi0;
                    let e1 = tempmesh.surface_element_mut(cutting[1]).unwrap_or_else(|| unreachable!());
                    e1[0] = pi3;
                    e1[1] = pi0;
                    e1[2] = pi1;
                }
            }
        }

        let point_to_trigs = point_to_surface_elements(&tempmesh, FaceRegionIndex::INVALID);
        let nse = tempmesh.surface_elements().len();
        let mut trig_pos = vec![Position::Unknown; nse];
        let mut edge_pos: HashMap<(PointIndex, PointIndex), Position> = HashMap::default();
        for si in 0..tempmesh.segments().len() {
            let seg = tempmesh.segments()[si];
            edge_pos.insert(sorted(seg[0], seg[1]), Position::Boundary);
            let mut els = Vec::new();
            for &sei in &point_to_trigs[pidx(seg[0])] {
                let el = sel(&tempmesh, sei);
                for i in 0..3 {
                    if el[i] == seg[1] {
                        els.push(sei);
                    }
                }
            }
            for sei in els {
                let el = sel(&tempmesh, sei);
                let pi2 =
                    PointIndex::from_usize((pidx(el[0]) + pidx(el[1]) + pidx(el[2])) - pidx(seg[0]) - pidx(seg[1]));
                let (a, b, c) = (tp(&tempmesh, seg[0]), tp(&tempmesh, seg[1]), tp(&tempmesh, pi2));
                let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
                let pos = if area > 0.0 { Position::Inside } else { Position::Outside };
                edge_pos.entry(sorted(seg[0], pi2)).or_insert(pos);
                edge_pos.entry(sorted(seg[1], pi2)).or_insert(pos);
                trig_pos[sei.idx().unwrap_or_else(|| unreachable!())] = pos;
            }
        }

        // advance from boundary edges/trigs to all others
        let mut have_unknown = true;
        while have_unknown {
            have_unknown = false;
            for s in 0..nse {
                let el = &tempmesh.surface_elements()[s];
                if trig_pos[s] == Position::Unknown {
                    have_unknown = true;
                    for i in 0..3 {
                        let e = sorted(el[(i + 1) % 3], el[(i + 2) % 3]);
                        if let Some(&p) = edge_pos.get(&e) {
                            if p != Position::Boundary {
                                trig_pos[s] = p;
                                break;
                            }
                        }
                    }
                }
                if trig_pos[s] != Position::Unknown {
                    for i in 0..3 {
                        let e = sorted(el[(i + 1) % 3], el[(i + 2) % 3]);
                        match edge_pos.get(&e) {
                            Some(&p) if p != Position::Boundary => {}
                            _ => {
                                edge_pos.insert(e, trig_pos[s]);
                            }
                        }
                    }
                }
            }
        }

        // add inside trigs to the actual mesh
        for s in 0..nse {
            if trig_pos[s] != Position::Inside {
                continue;
            }
            let mut el = tempmesh.surface_elements()[s];
            let q = |pi: PointIndex| *tempmesh.points()[pidx(pi)].point();
            let (a, b, c) = (q(el[0]), q(el[1]), q(el[2]));
            let (v1, v2) = (b - a, c - a);
            if v1[0] * v2[1] - v1[1] * v2[0] < 0.0 {
                let h = el[1];
                el[1] = el[2];
                el[2] = h;
            }
            for k in 0..3 {
                el[k] = compress[pidx(el[k])];
            }
            el.set_index(FaceRegionIndex::from_nr1(domainnr));
            mesh.add_surface_element(el);
        }
        Ok(())
    }
}
