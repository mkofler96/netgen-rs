//! Mesh size functions of [`Mesh`]: the bounding box, the per-layer
//! [`LocalH`] trees and the functions filling them (`meshclass.cpp`:
//! `GetBox`, `SetLocalH`, `RestrictLocalH*`, `CalcLocalH*`, `GetH`,
//! `GetMinH`, `LoadLocalMeshSize`).

use netgen_gprim::fxhash::FxHashMap as HashMap;

use netgen_gprim::geomtest3d::compute_cylinder_radius;
use netgen_gprim::point::{center2, center3};
use netgen_gprim::{dist, max2, min2, Point3, Vec3};

use crate::cpp_io::{Istream, ParseError};
use crate::element::PointType;
use crate::index::{PointIndex, SegmentIndex, SurfaceElementIndex};
use crate::localh::LocalH;
use crate::mesh::Mesh;

/// What [`Mesh::restrict_local_h_by`] restricts (`resthtype`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum RestrictH {
    /// All surface elements of face descriptor `nr` (1-based)
    /// (`RESTRICTH_FACE`).
    Face,
    /// All segments on geometry edge `nr` (`RESTRICTH_EDGE`).
    Edge,
    /// Surface element `nr` (1-based) (`RESTRICTH_SURFACEELEMENT`).
    SurfaceElement,
    /// Point `nr` (1-based) (`RESTRICTH_POINT`).
    Point,
    /// Segment `nr` (1-based) (`RESTRICTH_SEGMENT`).
    Segment,
}

fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

impl Mesh {
    fn p(&self, pi: PointIndex) -> Point3 {
        *self.point(pi).unwrap_or_else(|| panic!("no point {pi:?}")).point()
    }

    /// Bounding box of all points, or (for `dom >= 1`) of the first three
    /// points of the live surface elements of face descriptor `dom`
    /// (`GetBox(pmin, pmax, dom)`). An empty set gives the origin.
    pub fn get_box(&self, dom: i32) -> (Point3, Point3) {
        if self.points().is_empty() {
            return (Point3::splat(0.0), Point3::splat(0.0));
        }
        let mut pmin = Point3::splat(1e10);
        let mut pmax = Point3::splat(-1e10);
        let mut grow = |p: &Point3| {
            for j in 0..3 {
                pmin[j] = min2(pmin[j], p[j]);
                pmax[j] = max2(pmax[j], p[j]);
            }
        };
        if dom <= 0 {
            for p in self.points() {
                grow(p.point());
            }
        } else {
            for el in self.surface_elements() {
                if el.is_deleted() || el.index().nr1() != dom {
                    continue;
                }
                for j in 0..3 {
                    grow(&self.p(el[j]));
                }
            }
        }
        if pmin[0] > 0.5e10 {
            return (Point3::splat(0.0), Point3::splat(0.0));
        }
        (pmin, pmax)
    }

    /// Bounding box of the points of type `ptyp` or lower (fixed < edge <
    /// surface < inner) (`GetBox(pmin, pmax, POINTTYPE)`). Unlike
    /// [`get_box`](Self::get_box), no matching point gives `(1e10, -1e10)`.
    pub fn get_box_of_type(&self, ptyp: PointType) -> (Point3, Point3) {
        if self.points().is_empty() {
            return (Point3::splat(0.0), Point3::splat(0.0));
        }
        let mut pmin = Point3::splat(1e10);
        let mut pmax = Point3::splat(-1e10);
        for p in self.points().iter().filter(|p| p.typ() <= ptyp) {
            for j in 0..3 {
                pmin[j] = min2(pmin[j], p[j]);
                pmax[j] = max2(pmax[j], p[j]);
            }
        }
        (pmin, pmax)
    }

    /// Installs `loch` as the mesh size tree of `layer` (1-based). Layers
    /// added on the way share the tree of layer 1 (`SetLocalH(loch, layer)`).
    ///
    /// # Panics
    ///
    /// If `layer < 1`.
    pub fn set_local_h(&mut self, loch: LocalH, layer: usize) {
        assert!(layer >= 1, "layers are 1-based");
        if layer > self.lochfunc.len() {
            let first = self.lochfunc[0];
            self.lochfunc.resize(layer, first);
        }
        self.lochtrees.push(loch);
        self.lochfunc[layer - 1] = Some(self.lochtrees.len() - 1);
    }

    /// Installs a new tree over the cube around `[pmin, pmax]` for `layer`
    /// (`SetLocalH(pmin, pmax, grading, layer)`).
    pub fn set_local_h_box(&mut self, pmin: Point3, pmax: Point3, grading: f64, layer: usize) {
        let c = center2(&pmin, &pmax);
        let (a, b, cc) = (pmax[0] - pmin[0], pmax[1] - pmin[1], pmax[2] - pmin[2]);
        // max3
        let mut d = if a > b {
            if a > cc {
                a
            } else {
                cc
            }
        } else if b > cc {
            b
        } else {
            cc
        };
        d /= 2.0;
        let v = Vec3::splat(d);
        let dim = self.dimension() as usize;
        self.set_local_h(LocalH::new(c - v, c + v, grading, dim), layer);
    }

    /// Index of the tree of `layer` (`lochfunc[layer-1]`); `None` if there is
    /// none or `layer` is out of range.
    fn tree_of(&self, layer: usize) -> Option<usize> {
        layer.checked_sub(1).and_then(|l| self.lochfunc.get(l)).copied().flatten()
    }

    /// Does `layer` have a mesh size tree? (`LocalHFunctionGenerated`)
    pub fn has_local_h(&self, layer: usize) -> bool {
        self.tree_of(layer).is_some()
    }

    /// The mesh size tree of `layer`; with a single layer slot, that one for
    /// any layer (`GetLocalH`).
    pub fn local_h(&self, layer: usize) -> Option<&LocalH> {
        let t = if self.lochfunc.len() == 1 { self.lochfunc[0] } else { self.tree_of(layer) };
        t.map(|t| &self.lochtrees[t])
    }

    /// The mesh size tree of `layer`, mutable (`LocalHFunction`).
    pub fn local_h_mut(&mut self, layer: usize) -> Option<&mut LocalH> {
        self.tree_of(layer).map(|t| &mut self.lochtrees[t])
    }

    /// Lower bound for requested sizes (`SetMinimalH`).
    pub fn set_minimal_h(&mut self, h: f64) {
        self.hmin = h;
    }

    /// The lower bound for requested sizes.
    pub fn minimal_h(&self) -> f64 {
        self.hmin
    }

    /// Global maximal size (`SetGlobalH`).
    pub fn set_global_h(&mut self, h: f64) {
        self.hglob = h;
    }

    /// The global maximal size.
    pub fn global_h(&self) -> f64 {
        self.hglob
    }

    /// Maximal sizes per domain (`SetMaxHDomain`).
    pub fn set_max_h_domain(&mut self, mhd: &[f64]) {
        self.maxhdomain = mhd.to_vec();
    }

    /// Maximal size in domain `dom` (`MaxHDomain`): entry `dom - 1`, `1e10`
    /// otherwise.
    ///
    /// Quirk kept from upstream: the range check is `0 <= dom < len`, so the
    /// last domain always gets `1e10`. `dom == 0` is undefined behaviour
    /// upstream and gives `1e10` here.
    pub fn max_h_domain(&self, dom: i32) -> f64 {
        if dom >= 1 && (dom as usize) < self.maxhdomain.len() {
            self.maxhdomain[(dom - 1) as usize]
        } else {
            1e10
        }
    }

    /// The mesh size at `p`: the tree's size, capped by the global size
    /// (`GetH`).
    pub fn get_h(&self, p: Point3, layer: usize) -> f64 {
        let mut hmin = self.hglob;
        if let Some(lh) = self.local_h(layer) {
            let hl = lh.get_h(p);
            if hl < self.hglob {
                hmin = hl;
            }
        }
        hmin
    }

    /// The smallest tree box size meeting `[pmin, pmax]`, capped by the
    /// global size (`GetMinH`).
    pub fn get_min_h(&self, pmin: Point3, pmax: Point3, layer: usize) -> f64 {
        let mut hmin = self.hglob;
        if let Some(lh) = self.local_h(layer) {
            let hl = lh.get_min_h(pmin, pmax);
            if hl < hmin {
                hmin = hl;
            }
        }
        hmin
    }

    fn ensure_local_h(&mut self, grading: f64, layer: usize) -> usize {
        if let Some(t) = self.tree_of(layer) {
            return t;
        }
        let (pmin, pmax) = self.get_box(-1);
        self.set_local_h_box(pmin, pmax, grading, layer);
        self.tree_of(layer).unwrap_or_else(|| unreachable!())
    }

    /// Requests size `hloc` (at least the minimal size) at `p`
    /// (`RestrictLocalH(p, hloc, layer)`). Without a tree for `layer`, one
    /// with grading 0.8 is made around the mesh first.
    pub fn restrict_local_h(&mut self, p: Point3, hloc: f64, layer: usize) {
        let hloc = if hloc < self.hmin { self.hmin } else { hloc };
        let t = self.ensure_local_h(0.8, layer);
        self.lochtrees[t].set_h(p, hloc);
    }

    /// Requests size `hloc` at points spaced at most `hloc` along the segment
    /// `p1 p2` (`RestrictLocalHLine`).
    pub fn restrict_local_h_line(&mut self, p1: Point3, p2: Point3, hloc: f64, layer: usize) {
        let hloc = if hloc < self.hmin { self.hmin } else { hloc };
        // int(...) truncates; out-of-range values are UB upstream, saturated here
        let steps = (dist(&p1, &p2) / hloc) as i32 + 2;
        let v = p2 - p1;
        for i in 0..=steps {
            let p = p1 + (f64::from(i) / f64::from(steps)) * v;
            self.restrict_local_h(p, hloc, layer);
        }
    }

    /// Restricts the size on an entity (`RestrictLocalH(resthtype, nr,
    /// loch)`): at the centroid of the first three points of surface
    /// elements, along segments, or at a point. Layer 1.
    ///
    /// # Panics
    ///
    /// If `nr` names a missing element, point or edge descriptor.
    pub fn restrict_local_h_by(&mut self, rht: RestrictH, nr: i32, loch: f64) {
        match rht {
            RestrictH::Face => {
                let sels: Vec<SurfaceElementIndex> = (0..self.surface_elements().len())
                    .filter(|&i| self.surface_elements()[i].index().nr1() == nr)
                    .map(SurfaceElementIndex::from_usize)
                    .collect();
                for sei in sels {
                    self.restrict_local_h_surface_element(sei, loch);
                }
            }
            RestrictH::Edge => {
                let segs: Vec<SegmentIndex> = (0..self.segments().len())
                    .filter(|&i| {
                        let ed = self.edge_descriptor(self.segments()[i].index());
                        ed.expect("segment without edge descriptor").edgenr() == nr
                    })
                    .map(SegmentIndex::from_usize)
                    .collect();
                for si in segs {
                    self.restrict_local_h_segment(si, loch);
                }
            }
            RestrictH::Point => {
                let p = self.p(PointIndex::from_nr1(nr));
                self.restrict_local_h(p, loch, 1);
            }
            RestrictH::SurfaceElement => self.restrict_local_h_surface_element(SurfaceElementIndex::from_nr1(nr), loch),
            RestrictH::Segment => self.restrict_local_h_segment(SegmentIndex::from_nr1(nr), loch),
        }
    }

    /// Restricts the size at the centroid of the first three points of a
    /// surface element (`RestrictLocalH(sel, loch)`), layer 1.
    ///
    /// # Panics
    ///
    /// If the element does not exist.
    pub fn restrict_local_h_surface_element(&mut self, sei: SurfaceElementIndex, loch: f64) {
        let el = *self.surface_element(sei).expect("no such surface element");
        let c = center3(&self.p(el[0]), &self.p(el[1]), &self.p(el[2]));
        self.restrict_local_h(c, loch, 1);
    }

    /// Restricts the size along a segment (`RestrictLocalH(seg, loch)`),
    /// layer 1.
    ///
    /// # Panics
    ///
    /// If the segment does not exist.
    pub fn restrict_local_h_segment(&mut self, si: SegmentIndex, loch: f64) {
        let seg = *self.segment(si).expect("no such segment");
        let (p1, p2) = (self.p(seg[0]), self.p(seg[1]));
        self.restrict_local_h_line(p1, p2, loch, 1);
    }

    /// Fills the tree of `layer` from the element sizes (`CalcLocalH`): the
    /// longest non-identified edge of each triangle at its centroid; for
    /// other surface elements twice the length of the first and of the third
    /// edge (points 0-1 and 2-3, also for second order elements, like
    /// upstream); the length of each non-identified segment at its midpoint.
    ///
    /// Without a tree, one over the mesh's bounding box with `grading` is made.
    ///
    /// # Panics
    ///
    /// If an element refers to a missing point.
    pub fn calc_local_h(&mut self, grading: f64, layer: usize) {
        let t = self.ensure_local_h(grading, layer);
        let mut requests: Vec<(Point3, f64)> = Vec::new();
        let ident = self.identifications();
        for el in self.surface_elements() {
            if el.np() == 3 {
                let mut hel = -1.0;
                for j in 0..3 {
                    let (a, b) = (el[j], el[(j + 1) % 3]);
                    if !ident.used_symmetric(a, b) {
                        let hedge = dist(&self.p(a), &self.p(b));
                        if hedge > hel {
                            hel = hedge;
                        }
                    }
                }
                if hel > 0.0 {
                    requests.push((center3(&self.p(el[0]), &self.p(el[1]), &self.p(el[2])), hel));
                }
            } else {
                for (a, b) in [(el[0], el[1]), (el[2], el[3])] {
                    let (p1, p2) = (self.p(a), self.p(b));
                    requests.push((center2(&p1, &p2), 2.0 * dist(&p1, &p2)));
                }
            }
        }
        for seg in self.segments() {
            if !ident.used_symmetric(seg[0], seg[1]) {
                let (p1, p2) = (self.p(seg[0]), self.p(seg[1]));
                requests.push((center2(&p1, &p2), dist(&p1, &p2)));
            }
        }
        for (p, h) in requests {
            self.lochtrees[t].set_h(p, h);
        }
    }

    /// Restricts the size at both points of every point pair to their
    /// distance (`CalcLocalHFromPointDistances`).
    ///
    /// Quirk kept from upstream: the tree is made for `layer`, but the
    /// restrictions go to layer 1.
    pub fn calc_local_h_from_point_distances(&mut self, grading: f64, layer: usize) {
        self.ensure_local_h(grading, layer);
        let np = self.points().len();
        for i in 0..np {
            for j in i + 1..np {
                let p1 = *self.points()[i].point();
                let p2 = *self.points()[j].point();
                let hl = dist(&p1, &p2);
                self.restrict_local_h(p1, hl, 1);
                self.restrict_local_h(p2, hl, 1);
            }
        }
    }

    /// Restricts the size by the surface curvature
    /// (`CalcLocalHFromSurfaceCurvature`): along every edge shared by two
    /// surface elements (not a segment), to the radius of the cylinder
    /// through the four points over `elperr`; and at segment midpoints to the
    /// segment length.
    ///
    /// Like upstream, an element pairs with the *first* element seen on an
    /// edge, only the first three edges of an element count, and the
    /// restrictions go to layer 1 while the tree is made for `layer`.
    pub fn calc_local_h_from_surface_curvature(&mut self, grading: f64, elperr: f64, layer: usize) {
        self.ensure_local_h(grading, layer);

        // lookups only, so HashMaps stand in for upstream's ClosedHashTables
        let bedges: netgen_gprim::fxhash::FxHashSet<[PointIndex; 2]> =
            self.segments().iter().map(|s| sorted2(s[0], s[1])).collect();
        let mut edges: HashMap<[PointIndex; 2], usize> = HashMap::default();
        let mut lines: Vec<(Point3, Point3, f64)> = Vec::new();

        for (i, sel) in self.surface_elements().iter().enumerate() {
            if !sel[0].is_valid() {
                continue;
            }
            let np = sel.np();
            for j in 0..3 {
                let i2 = sorted2(sel[j % np], sel[(j + 1) % np]);
                if bedges.contains(&i2) {
                    continue;
                }
                if let Some(&other) = edges.get(&i2) {
                    let elother = &self.surface_elements()[other];
                    let third = |e: &crate::Element2d| {
                        let mut k = 0;
                        while e[k] == i2[0] || e[k] == i2[1] {
                            k += 1;
                        }
                        e[k]
                    };
                    let (pi3, pi4) = (third(sel), third(elother));
                    let (a, b) = (self.p(i2[0]), self.p(i2[1]));
                    let rad = compute_cylinder_radius(&a, &b, &self.p(pi3), &self.p(pi4));
                    lines.push((a, b, rad / elperr));
                } else {
                    edges.insert(i2, i);
                }
            }
        }
        // the restrictions do not change the mesh, so collecting first keeps
        // upstream's order
        for (a, b, h) in lines {
            self.restrict_local_h_line(a, b, h, 1);
        }

        let segs: Vec<(Point3, Point3)> = self.segments().iter().map(|s| (self.p(s[0]), self.p(s[1]))).collect();
        for (p1, p2) in segs {
            self.restrict_local_h(center2(&p1, &p2), dist(&p1, &p2), 1);
        }
    }

    /// Applies a mesh size file (`LoadLocalMeshSize`): a count, then `x y z
    /// h` per point; a count, then `x1 y1 z1 x2 y2 z2 h` per line. Layer 1.
    ///
    /// Upstream also rejects a file whose last number is not followed by
    /// whitespace; this reader does not.
    ///
    /// # Errors
    ///
    /// If the text is malformed. Restrictions before the error stay applied.
    pub fn load_local_mesh_size(&mut self, text: &str) -> Result<(), ParseError> {
        let is = &mut Istream::new(text);
        let nmsp = is.int().map_err(|_| is.error("mesh-size file error: no points found"))?;
        for _ in 0..nmsp {
            let p = Point3::new(is.double()?, is.double()?, is.double()?);
            let h = is.double()?;
            self.restrict_local_h(p, h, 1);
        }
        let nmsl = is.int().map_err(|_| is.error("mesh-size file error: no line definitions found"))?;
        for _ in 0..nmsl {
            let p1 = Point3::new(is.double()?, is.double()?, is.double()?);
            let p2 = Point3::new(is.double()?, is.double()?, is.double()?);
            let h = is.double()?;
            self.restrict_local_h_line(p1, p2, h, 1);
        }
        Ok(())
    }
}
