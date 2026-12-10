//! Local mesh size: the grading octree (`LocalH` / `GradingBox` in
//! `localh.hpp` / `localh.cpp`).
//!
//! The tree stores a desired element size `hopt` per box. [`LocalH::set_h`]
//! refines down to the requested size and spreads a graded size to the
//! neighbourhood, so that the size grows by at most `grading` per box size.
//!
//! ## Fidelity
//!
//! Box centres and half sizes are `f32` upstream, and several expressions
//! (e.g. `2 * h2`, `xmid - h2` with a float `h2`) are evaluated in single
//! precision. The port keeps every one of those conversions, so sizes, box
//! layout and box creation order are identical to upstream.
//!
//! Boxes live in an arena in creation order (upstream's `boxes` array); the
//! root is box 0, except in trees made by [`LocalH::copy_in`] (see there).
//!
//! ## Not ported (yet)
//!
//! The 2D `FindInnerBoxes` (it comes with `AdFront2`), `DoArchive`.

use netgen_gprim::{max2, min2, BBox, Box3d, Point2, Point3, Vec2, Vec3};

/// What [`LocalH::find_inner_boxes`] needs of a closed 3D front
/// (implemented by the volume mesher's advancing front).
pub trait Front3Inside {
    /// Number of faces; faces are numbered from 1.
    fn n_faces(&self) -> i32;
    /// Bounding box of face `i`.
    fn face_box(&self, i: i32) -> Box3d;
    /// Are the points on the same side of the front, counting crossings of
    /// the faces `testfaces` (all faces, via a search tree, for `None`)?
    fn same_side(&self, p1: &Point3, p2: &Point3, testfaces: Option<&[i32]>) -> bool;
}

/// The 2D advancing front as [`LocalH::find_inner_boxes_2d`] sees it.
pub trait Front2Inside {
    /// Number of lines (`GetNFL`); lines `0..n` are the front.
    fn n_lines(&self) -> usize;
    /// End points of line `i`.
    fn line_points(&self, i: usize) -> (Point3, Point3);
    /// Are the points on the same side of the front, counting crossings of
    /// the lines `testlines` (all for `None`)? (`SameSide`)
    fn same_side(&self, p1: &Point2, p2: &Point2, testlines: Option<&[usize]>) -> bool;
}

/// Moves the entries of `inds` whose box meets `b` to the front, Hoare
/// style like upstream, and returns their number.
fn reorder_by_box(inds: &mut [usize], boxes: &[BBox<2>], b: &BBox<2>) -> usize {
    let mut iused: isize = 0;
    let mut inotused: isize = inds.len() as isize - 1;
    while iused <= inotused {
        while iused <= inotused && b.intersects(&boxes[inds[iused as usize]]) {
            iused += 1;
        }
        while iused <= inotused && !b.intersects(&boxes[inds[inotused as usize]]) {
            inotused -= 1;
        }
        if iused < inotused {
            inds.swap(iused as usize, inotused as usize);
            iused += 1;
            inotused -= 1;
        }
    }
    iused as usize
}

/// Index of a box in a [`LocalH`] tree.
pub type BoxId = u32;

/// A link to a box, in four bytes (an `Option<BoxId>`).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
struct Link(Option<std::num::NonZeroU32>);

impl Link {
    const NONE: Link = Link(None);
    fn some(id: BoxId) -> Self {
        Link(std::num::NonZeroU32::new(id + 1))
    }
    fn get(self) -> Option<BoxId> {
        self.0.map(|n| n.get() - 1)
    }
}

impl IntoIterator for Link {
    type Item = BoxId;
    type IntoIter = std::option::IntoIter<BoxId>;
    fn into_iter(self) -> Self::IntoIter {
        self.get().into_iter()
    }
}

impl IntoIterator for &Link {
    type Item = BoxId;
    type IntoIter = std::option::IntoIter<BoxId>;
    fn into_iter(self) -> Self::IntoIter {
        self.get().into_iter()
    }
}

/// Flags of a grading box.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct GradingBoxFlags {
    /// The box intersects the boundary.
    pub cutboundary: bool,
    /// The box is inside the domain.
    pub isinner: bool,
    /// Old cell (unused upstream).
    pub oldcell: bool,
    /// The box centre is inside the domain.
    pub pinner: bool,
}

/// A cube of the octree (`GradingBox`).
#[derive(Clone, PartialEq, Debug)]
pub struct GradingBox {
    xmid: [f32; 3],
    h2: f32,
    childs: [Link; 8],
    father: Link,
    hopt: f64,
    /// Flags.
    pub flags: GradingBoxFlags,
}

impl GradingBox {
    /// The box spanned by `x1` and `x2`; only the x extent sets the size
    /// (`GradingBox(ax1, ax2)`).
    fn new(x1: &[f64; 3], x2: &[f64; 3]) -> Self {
        let h2 = (0.5 * (x2[0] - x1[0])) as f32;
        let xmid = std::array::from_fn(|i| (0.5 * (x1[i] + x2[i])) as f32);
        Self {
            xmid,
            h2,
            childs: [Link::NONE; 8],
            father: Link::NONE,
            hopt: f64::from(2.0 * h2),
            flags: GradingBoxFlags::default(),
        }
    }

    /// Centre (`PMid`).
    pub fn pmid(&self) -> Point3 {
        Point3::new(f64::from(self.xmid[0]), f64::from(self.xmid[1]), f64::from(self.xmid[2]))
    }

    /// Centre as stored, in single precision.
    pub fn xmid(&self) -> [f32; 3] {
        self.xmid
    }

    /// Half the edge length (`H2`), stored in single precision.
    pub fn h2(&self) -> f32 {
        self.h2
    }

    /// Desired mesh size in the box (`HOpt`).
    pub fn hopt(&self) -> f64 {
        self.hopt
    }

    /// Child `i` (bit 0: x, bit 1: y, bit 2: z above the centre).
    pub fn child(&self, i: usize) -> Option<BoxId> {
        self.childs[i].get()
    }

    /// The parent box.
    pub fn father(&self) -> Option<BoxId> {
        self.father.get()
    }

    /// Does the box have children? (`HasChilds`)
    pub fn has_childs(&self) -> bool {
        self.childs.iter().any(|c| c.get().is_some())
    }

    /// `2 * h2`, evaluated in single precision like upstream.
    fn size(&self) -> f64 {
        f64::from(2.0 * self.h2)
    }

    /// Is the axis-parallel box `[pmin, pmax]` disjoint from this box in the
    /// first `dim` coordinates? (`h2` promoted to double first)
    fn misses(&self, pmin: &Point3, pmax: &Point3, dim: usize) -> bool {
        let h2 = f64::from(self.h2);
        (0..dim).any(|i| {
            let x = f64::from(self.xmid[i]);
            pmax[i] < x - h2 || pmin[i] > x + h2
        })
    }
}

/// The mesh size function (`LocalH`).
#[derive(Clone, PartialEq, Debug)]
pub struct LocalH {
    boxes: Vec<GradingBox>,
    root: BoxId,
    grading: f64,
    boundingbox: BBox<3>,
    dimension: usize,
}

impl LocalH {
    /// A tree over a slightly enlarged cube around `[pmin, pmax]`, as a
    /// quadtree for `dimension` 2 and an octree otherwise (`LocalH(pmin,
    /// pmax, grading, dimension)`).
    ///
    /// Like upstream, the enlargement only covers the first `dimension`
    /// coordinates (at most 3); the others of the root box are 0.
    pub fn new(pmin: Point3, pmax: Point3, grading: f64, dimension: usize) -> Self {
        let mut x1 = [0.0; 3];
        let mut x2 = [0.0; 3];
        // a small enlargement, non-regular points
        let val = 0.0879;
        let edim = dimension.min(3);
        for i in 0..edim {
            let f = val * (i + 1) as f64;
            x1[i] = (1.0 + f) * pmin[i] - f * pmax[i];
            x2[i] = 1.1 * pmax[i] - 0.1 * pmin[i];
        }
        let mut hmax = x2[0] - x1[0];
        for i in 1..edim {
            hmax = max2(x2[i] - x1[i], hmax);
        }
        for i in 0..edim {
            x2[i] = x1[i] + hmax;
        }
        Self { boxes: vec![GradingBox::new(&x1, &x2)], root: 0, grading, boundingbox: BBox::new(pmin, pmax), dimension }
    }

    /// A tree around `bbox` (`LocalH(box, grading, dimension)`).
    pub fn from_box(bbox: &BBox<3>, grading: f64, dimension: usize) -> Self {
        Self::new(*bbox.pmin(), *bbox.pmax(), grading, dimension)
    }

    /// The boxes intersecting `bbox`, with links between them kept
    /// (`Copy(bbox)`); `None` if the root does not intersect `bbox` (upstream
    /// returns a tree with a null root).
    ///
    /// Quirk kept from upstream: box 0 of the copy is the unlinked root that
    /// constructing a new tree creates, so the copied boxes start at index 1
    /// and box 0 still shows up in [`outer_points`](Self::outer_points),
    /// [`widen_refinement`](Self::widen_refinement) and [`n_boxes`](Self::n_boxes).
    pub fn copy_in(&self, bbox: &BBox<3>) -> Option<LocalH> {
        let mut lh = LocalH::from_box(&self.boundingbox, self.grading, self.dimension);
        let mut mapping: Vec<Option<BoxId>> = vec![None; self.boxes.len()];
        for (i, b) in self.boxes.iter().enumerate() {
            let h = f64::from(b.h2);
            let c = b.pmid();
            let bx = BBox::new(Point3::new(c[0] - h, c[1] - h, c[2] - h), Point3::new(c[0] + h, c[1] + h, c[2] + h));
            if !bx.intersects(bbox) {
                continue;
            }
            mapping[i] = Some(lh.boxes.len() as BoxId);
            lh.boxes.push(GradingBox { childs: [Link::NONE; 8], father: Link::NONE, ..b.clone() });
        }
        for (i, b) in self.boxes.iter().enumerate() {
            let Some(new) = mapping[i] else { continue };
            let childs = b.childs.map(|c| c.get().and_then(|c| mapping[c as usize]).map_or(Link::NONE, Link::some));
            let father = b.father.get().and_then(|f| mapping[f as usize]).map_or(Link::NONE, Link::some);
            let nb = &mut lh.boxes[new as usize];
            nb.childs = childs;
            nb.father = father;
        }
        lh.root = mapping[self.root as usize]?;
        Some(lh)
    }

    /// Removes all boxes but the root (`Delete`).
    ///
    /// Upstream frees the boxes but keeps dangling pointers to them in its
    /// box list; here they are dropped.
    pub fn delete(&mut self) {
        let root = self.boxes[self.root as usize].clone();
        self.boxes = vec![GradingBox { childs: [Link::NONE; 8], ..root }];
        self.root = 0;
    }

    /// Sets the grading (`SetGrading`).
    pub fn set_grading(&mut self, grading: f64) {
        self.grading = grading;
    }

    /// The grading.
    pub fn grading(&self) -> f64 {
        self.grading
    }

    /// The box the tree was made for (`GetBoundingBox`).
    pub fn bounding_box(&self) -> &BBox<3> {
        &self.boundingbox
    }

    /// The dimension the tree was made with: 2 for a quadtree, anything
    /// else is an octree.
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// Number of coordinates the tree splits: 2 or 3.
    fn tdim(&self) -> usize {
        if self.dimension == 2 {
            2
        } else {
            3
        }
    }

    /// Number of boxes (`GetNBoxes`).
    pub fn n_boxes(&self) -> usize {
        self.boxes.len()
    }

    /// The boxes in creation order.
    pub fn boxes(&self) -> &[GradingBox] {
        &self.boxes
    }

    /// Box `id`.
    pub fn grading_box(&self, id: BoxId) -> &GradingBox {
        &self.boxes[id as usize]
    }

    /// The root box.
    pub fn root(&self) -> BoxId {
        self.root
    }

    fn b(&self, id: BoxId) -> &GradingBox {
        &self.boxes[id as usize]
    }

    fn b_mut(&mut self, id: BoxId) -> &mut GradingBox {
        &mut self.boxes[id as usize]
    }

    /// Requests mesh size `h` at `p` (`SetH`): refines the tree down to a box
    /// of size at most `h` and spreads `h + grading * boxsize` to the
    /// neighbours. Points outside the root box are ignored.
    pub fn set_h(&mut self, p: Point3, h: f64) {
        let dim = self.tdim();
        let root = self.b(self.root);
        let rh2 = f64::from(root.h2);
        if (0..dim).any(|i| (p[i] - f64::from(root.xmid[i])).abs() > rh2) {
            return;
        }

        let mut bid = self.find(p);
        if self.b(bid).hopt <= 1.2 * h {
            return;
        }

        while self.b(bid).size() > h {
            let b = self.b(bid);
            let h2 = f64::from(b.h2);
            let mut childnr = 0;
            let mut x1 = [0.0; 3];
            let mut x2 = [0.0; 3];
            for i in 0..dim {
                let xm = f64::from(b.xmid[i]);
                if p[i] > xm {
                    childnr += 1 << i;
                    x1[i] = xm;
                    x2[i] = x1[i] + h2;
                } else {
                    x2[i] = xm;
                    x1[i] = x2[i] - h2;
                }
            }
            let mut ngb = GradingBox::new(&x1, &x2);
            ngb.father = Link::some(bid);
            let nid = self.boxes.len() as BoxId;
            self.boxes.push(ngb);
            self.b_mut(bid).childs[childnr] = Link::some(nid);
            bid = nid;
        }

        self.b_mut(bid).hopt = h;

        let hbox = self.b(bid).size();
        let hnp = h + self.grading * hbox;
        for i in 0..dim {
            let mut np = p;
            np[i] = p[i] + hbox;
            self.set_h(np, hnp);
            np[i] = p[i] - hbox;
            self.set_h(np, hnp);
        }
    }

    /// The desired mesh size at `x` (`GetH`).
    pub fn get_h(&self, x: Point3) -> f64 {
        self.b(self.find(x)).hopt
    }

    /// The smallest box size among the boxes meeting `[pmin, pmax]`
    /// (`GetMinH`); `1e8` if the root box misses it. The corners may come in
    /// any order.
    ///
    /// Note that this is the *box size* `2 h2`, not `hopt`, like upstream.
    pub fn get_min_h(&self, pmin: Point3, pmax: Point3) -> f64 {
        let mut pmin2 = Point3::default();
        let mut pmax2 = Point3::default();
        for j in 0..3 {
            if pmin[j] < pmax[j] {
                pmin2[j] = pmin[j];
                pmax2[j] = pmax[j];
            } else {
                pmin2[j] = pmax[j];
                pmax2[j] = pmin[j];
            }
        }
        self.get_min_h_rec(&pmin2, &pmax2, self.root)
    }

    fn get_min_h_rec(&self, pmin: &Point3, pmax: &Point3, id: BoxId) -> f64 {
        let b = self.b(id);
        if b.misses(pmin, pmax, self.tdim()) {
            return 1e8;
        }
        let mut hmin = b.size();
        for c in b.childs.iter().flatten() {
            hmin = min2(hmin, self.get_min_h_rec(pmin, pmax, c));
        }
        hmin
    }

    /// Marks the boxes meeting `bbox` as cutting the boundary
    /// (`CutBoundary`). Children of a box that becomes marked are first
    /// unmarked.
    pub fn cut_boundary(&mut self, bbox: &BBox<3>) {
        self.cut_boundary_rec(bbox.pmin(), bbox.pmax(), self.root);
    }

    fn cut_boundary_rec(&mut self, pmin: &Point3, pmax: &Point3, id: BoxId) {
        if self.b(id).misses(pmin, pmax, self.tdim()) {
            return;
        }
        let childs = self.b(id).childs;
        if !self.b(id).flags.cutboundary {
            for c in childs.iter().flatten() {
                self.b_mut(c).flags.cutboundary = false;
            }
        }
        self.b_mut(id).flags.cutboundary = true;
        for c in childs.iter().flatten() {
            self.cut_boundary_rec(pmin, pmax, c);
        }
    }

    /// The leaf box containing `p` (`Find`). Points outside the root box end
    /// up in a boundary leaf.
    pub fn find(&self, p: Point3) -> BoxId {
        let mut id = self.root;
        loop {
            let b = self.b(id);
            let mut childnr = 0;
            for i in 0..self.tdim() {
                if p[i] > f64::from(b.xmid[i]) {
                    childnr += 1 << i;
                }
            }
            match b.childs[childnr].get() {
                Some(c) => id = c,
                None => return id,
            }
        }
    }

    /// Marks the boxes inside the closed front `front` (`FindInnerBoxes`
    /// for `AdFront3`): the root's centre is classified by a ray to its
    /// corner, children inherit from parents not cutting the boundary and are
    /// classified by the faces between their centre and the parent's
    /// otherwise.
    pub fn find_inner_boxes(&mut self, front: &impl Front3Inside) {
        let nf = front.n_faces();
        for b in &mut self.boxes {
            b.flags.isinner = false;
        }
        let root = self.root;
        let rpmid = self.b(root).pmid();
        let rh2 = f64::from(self.b(root).h2);
        let rx2 = rpmid + Vec3::splat(rh2);
        let pinner = !front.same_side(&rpmid, &rx2, None);
        let r = self.b_mut(root);
        r.flags.isinner = false;
        r.flags.pinner = pinner;

        let mut faceinds: Vec<i32> = (1..=nf).collect();
        let faceboxes: Vec<Box3d> = (1..=nf).map(|i| front.face_box(i)).collect();
        for c in self.b(root).childs.into_iter().flatten() {
            self.find_inner_boxes_rec2(c, front, &faceboxes, &mut faceinds, nf as usize);
        }
    }

    fn find_inner_boxes_rec2(
        &mut self,
        id: BoxId,
        front: &impl Front3Inside,
        faceboxes: &[Box3d],
        faceinds: &mut [i32],
        nfinbox: usize,
    ) {
        let b = self.b(id);
        let father = self.b(b.father.get().unwrap_or_else(|| unreachable!()));
        let c = b.pmid();
        let v = Vec3::splat(f64::from(b.h2));
        let boxc = Box3d::from_points(&(c - v), &(c + v));
        let fc = father.pmid();
        let boxcfc = Box3d::from_points(&c, &fc);

        let mut faceused = Vec::new();
        let mut faceused2 = Vec::new();
        let mut facenotused = Vec::new();
        for &fi in &faceinds[..nfinbox] {
            let facebox = &faceboxes[(fi - 1) as usize];
            if boxc.intersects(facebox) {
                faceused.push(fi);
            } else {
                facenotused.push(fi);
            }
            if boxcfc.intersects(facebox) {
                faceused2.push(fi);
            }
        }
        faceinds[..faceused.len()].copy_from_slice(&faceused);
        faceinds[faceused.len()..faceused.len() + facenotused.len()].copy_from_slice(&facenotused);

        let ff = father.flags;
        let (isinner, pinner) = if !ff.cutboundary {
            (ff.isinner, ff.pinner)
        } else {
            let pinner = if ff.isinner {
                true
            } else if front.same_side(&c, &fc, Some(&faceused2)) {
                ff.pinner
            } else {
                !ff.pinner
            };
            (if b.flags.cutboundary { false } else { pinner }, pinner)
        };
        let bm = self.b_mut(id);
        bm.flags.isinner = isinner;
        bm.flags.pinner = pinner;

        let nf = faceused.len();
        for c in self.b(id).childs.into_iter().flatten() {
            self.find_inner_boxes_rec2(c, front, faceboxes, faceinds, nf);
        }
    }

    /// Marks the boxes inside the closed 2D front `front` (`FindInnerBoxes`
    /// for `AdFront2`): like the 3D version, with the lines between a box
    /// centre and its father's centre counted.
    pub fn find_inner_boxes_2d(&mut self, front: &impl Front2Inside) {
        let root = self.root;
        let r = self.b(root);
        let rpmid = Point2::from([r.pmid()[0], r.pmid()[1]]);
        let rh2 = f64::from(r.h2);
        let rx2 = rpmid + Vec2::from([rh2, rh2]);
        let pinner = !front.same_side(&rpmid, &rx2, None);
        let r = self.b_mut(root);
        r.flags.isinner = false;
        r.flags.cutboundary = true;
        r.flags.pinner = pinner;

        let nf = front.n_lines();
        let mut faceinds: Vec<usize> = (0..nf).collect();
        let faceboxes: Vec<BBox<2>> = (0..nf)
            .map(|i| {
                let (p1, p2) = front.line_points(i);
                BBox::new(Point2::from([p1[0], p1[1]]), Point2::from([p2[0], p2[1]]))
            })
            .collect();
        for c in self.b(root).childs.into_iter().flatten() {
            self.find_inner_boxes_rec2_2d(c, front, &faceboxes, &mut faceinds);
        }
    }

    fn find_inner_boxes_rec2_2d(
        &mut self,
        id: BoxId,
        front: &impl Front2Inside,
        faceboxes: &[BBox<2>],
        faceinds: &mut [usize],
    ) {
        let b = self.b(id);
        let father = self.b(b.father.get().unwrap_or_else(|| unreachable!()));
        let ff = father.flags;
        let c = Point2::from([b.pmid()[0], b.pmid()[1]]);
        let mut flags = b.flags;
        if !ff.cutboundary {
            flags.isinner = ff.isinner;
            flags.pinner = ff.pinner;
            flags.cutboundary = false;
        } else {
            if ff.isinner {
                // upstream prints "how is this possible ???"
                flags.pinner = true;
            } else {
                let fc = Point2::from([father.pmid()[0], father.pmid()[1]]);
                let boxcfc = BBox::new(c, fc);
                let iused = reorder_by_box(faceinds, faceboxes, &boxcfc);
                let sameside = front.same_side(&c, &fc, Some(&faceinds[..iused]));
                flags.pinner = if sameside { ff.pinner } else { !ff.pinner };
            }
            flags.isinner = if flags.cutboundary { false } else { flags.pinner };
        }
        let mut iused = 0;
        if !faceinds.is_empty() {
            let h2 = f64::from(self.b(id).h2);
            let v = Vec2::from([h2, h2]);
            let boxc = BBox::new(c - v, c + v);
            iused = reorder_by_box(faceinds, faceboxes, &boxc);
        }
        self.b_mut(id).flags = flags;
        if flags.isinner || flags.cutboundary {
            for ch in self.b(id).childs.into_iter().flatten() {
                self.find_inner_boxes_rec2_2d(ch, front, faceboxes, &mut faceinds[..iused]);
            }
        }
    }

    /// Marks the boxes not cutting the boundary whose centre `inner` accepts
    /// as inner boxes, with their subtrees cleared (`FindInnerBoxesRec`
    /// with an inside test, a private helper upstream).
    pub fn find_inner_boxes_by(&mut self, inner: &impl Fn(&Point3) -> bool) {
        self.find_inner_boxes_rec(inner, self.root);
    }

    fn find_inner_boxes_rec(&mut self, inner: &impl Fn(&Point3) -> bool, id: BoxId) {
        if self.b(id).flags.cutboundary {
            for c in self.b(id).childs.into_iter().flatten() {
                self.find_inner_boxes_rec(inner, c);
            }
        } else {
            let mut pmid = self.b(id).pmid();
            if self.dimension == 2 {
                pmid[2] = 0.0;
            }
            if inner(&pmid) {
                self.set_inner_boxes_rec(id);
            }
        }
    }

    fn set_inner_boxes_rec(&mut self, id: BoxId) {
        self.b_mut(id).flags.isinner = true;
        for c in self.b(id).childs.into_iter().flatten() {
            self.clear_flags_rec(c);
        }
    }

    /// Clears the boundary and inner flags of all boxes (`ClearFlags`).
    pub fn clear_flags(&mut self) {
        self.clear_flags_rec(self.root);
    }

    fn clear_flags_rec(&mut self, id: BoxId) {
        let b = self.b_mut(id);
        b.flags.cutboundary = false;
        b.flags.isinner = false;
        for c in b.childs.into_iter().flatten() {
            self.clear_flags_rec(c);
        }
    }

    /// Clears the boundary and inner flags of the root (`ClearRootFlags`).
    pub fn clear_root_flags(&mut self) {
        let root = self.root;
        let b = self.b_mut(root);
        b.flags.cutboundary = false;
        b.flags.isinner = false;
    }

    /// Requests `1.001 hopt` at the 27 points around every box centre, one
    /// `hopt` apart (`WidenRefinement`). Boxes created on the way are
    /// widened too, like upstream.
    pub fn widen_refinement(&mut self) {
        let mut i = 0;
        while i < self.boxes.len() {
            let h = self.boxes[i].hopt;
            let c = self.boxes[i].pmid();
            for i1 in -1..=1 {
                for i2 in -1..=1 {
                    for i3 in -1..=1 {
                        let p =
                            Point3::new(c[0] + f64::from(i1) * h, c[1] + f64::from(i2) * h, c[2] + f64::from(i3) * h);
                        self.set_h(p, 1.001 * h);
                    }
                }
            }
            i += 1;
        }
    }

    /// Centres of the inner boxes (`GetInnerPoints`): in 3D all boxes marked
    /// inner, in 2D the inner boxes with children reachable through inner or
    /// boundary boxes.
    pub fn inner_points(&self) -> Vec<Point3> {
        let mut points = Vec::new();
        if self.dimension == 2 {
            self.inner_points_rec(self.root, &mut points);
        } else {
            points.extend(self.boxes.iter().filter(|b| b.flags.isinner).map(GradingBox::pmid));
        }
        points
    }

    fn inner_points_rec(&self, id: BoxId, points: &mut Vec<Point3>) {
        let b = self.b(id);
        if b.flags.isinner && b.has_childs() {
            points.push(b.pmid());
        }
        if b.flags.isinner || b.flags.cutboundary {
            for c in b.childs.iter().flatten() {
                self.inner_points_rec(c, points);
            }
        }
    }

    /// Centres of the boxes neither inner nor cutting the boundary
    /// (`GetOuterPoints`).
    pub fn outer_points(&self) -> Vec<Point3> {
        self.boxes.iter().filter(|b| !b.flags.isinner && !b.flags.cutboundary).map(GradingBox::pmid).collect()
    }

    /// Lowers `hopt` where a box is much larger than its neighbourhood, so
    /// the size function has no local maxima smaller than its surroundings
    /// (`Convexify`).
    pub fn convexify(&mut self) {
        self.convexify_rec(self.root);
    }

    fn convexify_rec(&mut self, id: BoxId) {
        let b = self.b(id);
        let center = b.pmid();
        let size = b.size();
        let dx = 0.6 * size;
        let hopt = b.hopt;
        let mut maxh = hopt;
        for i in 0..3 {
            let mut hp = center;
            hp[i] += dx;
            maxh = max2(maxh, self.get_h(hp));
            hp[i] = center[i] - dx;
            maxh = max2(maxh, self.get_h(hp));
        }
        if maxh < 0.95 * hopt {
            self.set_h(center, maxh);
        }
        // children are read one by one: set_h may have added some
        for i in 0..8 {
            if let Some(c) = self.b(id).childs[i].get() {
                self.convexify_rec(c);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn set_h_refines_and_grades() {
        let mut lh = LocalH::new(Point3::splat(0.0), Point3::splat(1.0), 0.3, 3);
        let root_h = lh.get_h(Point3::splat(0.5));
        lh.set_h(Point3::new(0.2, 0.2, 0.2), 0.05);
        assert!(lh.get_h(Point3::new(0.2, 0.2, 0.2)) <= 0.05);
        let far = lh.get_h(Point3::new(0.9, 0.9, 0.9));
        assert!(far > 0.05 && far <= root_h);
        assert!(lh.n_boxes() > 10);
        // monotone along a line away from the refined point
        let hs: Vec<f64> = (0..8).map(|k| lh.get_h(Point3::new(0.2 + 0.1 * k as f64, 0.2, 0.2))).collect();
        assert!(hs.windows(2).all(|w| w[0] <= w[1] * 1.0001), "{hs:?}");
        assert!(lh.get_min_h(Point3::splat(0.15), Point3::splat(0.25)) <= 0.05);
    }

    #[test]
    fn copy_in_keeps_an_orphan_root() {
        let mut lh = LocalH::new(Point3::splat(0.0), Point3::splat(1.0), 0.5, 3);
        lh.set_h(Point3::splat(0.1), 0.1);
        let bbox = BBox::new(Point3::splat(0.0), Point3::splat(0.2));
        let c = lh.copy_in(&bbox).unwrap();
        assert_eq!(c.root(), 1);
        assert_eq!(c.get_h(Point3::splat(0.1)), lh.get_h(Point3::splat(0.1)));
        assert!(c.n_boxes() < lh.n_boxes() + 1);
    }

    #[test]
    fn quadtree_ignores_z() {
        let mut lh = LocalH::new(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0), 0.3, 2);
        lh.set_h(Point3::new(0.5, 0.5, 7.0), 0.1);
        assert!(lh.get_h(Point3::new(0.5, 0.5, -3.0)) <= 0.1);
        assert_eq!(lh.grading_box(lh.root()).xmid()[2], 0.0);
    }
}
