//! Spatial search trees (`adtree.hpp`): [`PointTree3`] (`Point3dTree`, an
//! alternating digital tree over `ADTree3`) and [`BoxTree`].
//!
//! Upstream links nodes with raw pointers from a block allocator and indexes
//! elements with a closed hash table. Here nodes live in a `Vec` arena and are
//! linked by index, and elements are found through a `HashMap`. The tree shape,
//! traversal order and floating-point arithmetic are the same as upstream, so
//! queries return the same elements **in the same order**. Mesh generation
//! depends on that order.
//!
//! Not ported (unused outside gprim, or to be ported with their only user):
//! `ADTree`, `ADTree3Div/M/F/FM`, `ADTree6`, `T_ADTree`, and `DelaunayTree`
//! (used only by `meshing/delaunay*.cpp`).

use crate::fxhash::FxHashMap as HashMap;
use std::hash::Hash;

use crate::bbox::BBox;
use crate::point::{dist, Point, Point2, Point3};

type NodeId = u32;

#[derive(Clone, Debug)]
struct Adt3Node<T> {
    left: Option<NodeId>,
    right: Option<NodeId>,
    father: Option<NodeId>,
    sep: f32,
    data: [f32; 3],
    pi: Option<T>,
    nchilds: i32,
}

impl<T> Adt3Node<T> {
    fn new() -> Self {
        Self { left: None, right: None, father: None, sep: 0.0, data: [0.0; 3], pi: None, nchilds: 0 }
    }
}

/// A point search tree in 3D (`Point3dTree<T>` / `ADTree3<T>` upstream).
///
/// Coordinates are stored as `f32`, like upstream, so queries are only as
/// exact as single precision.
#[derive(Clone, Debug)]
pub struct PointTree3<T> {
    nodes: Vec<Adt3Node<T>>,
    cmin: [f32; 3],
    cmax: [f32; 3],
    ela: HashMap<T, NodeId>,
}

fn to_f32(p: &Point3) -> [f32; 3] {
    [p[0] as f32, p[1] as f32, p[2] as f32]
}

impl<T: Copy + Eq + Hash> PointTree3<T> {
    const ROOT: NodeId = 0;

    /// An empty tree for points inside the box `[pmin, pmax]`.
    ///
    /// Points outside the box can still be inserted; the box only sets where
    /// the tree splits.
    pub fn new(pmin: &Point3, pmax: &Point3) -> Self {
        let cmin = to_f32(pmin);
        let cmax = to_f32(pmax);
        let mut root = Adt3Node::new();
        root.sep = (cmin[0] + cmax[0]) / 2.0;
        Self { nodes: vec![root], cmin, cmax, ela: HashMap::default() }
    }

    fn node(&self, id: NodeId) -> &Adt3Node<T> {
        &self.nodes[id as usize]
    }

    fn node_mut(&mut self, id: NodeId) -> &mut Adt3Node<T> {
        &mut self.nodes[id as usize]
    }

    /// Inserts point `p` with id `pi` (`Insert`). Reuses the first deleted
    /// node on the search path, like upstream.
    pub fn insert(&mut self, p: &Point3, pi: T) {
        let p = to_f32(p);
        let mut bmin = self.cmin;
        let mut bmax = self.cmax;
        let mut node = Self::ROOT;
        let mut next = Some(Self::ROOT);
        let mut dir = 0;
        let mut lr = false;

        while let Some(n) = next {
            node = n;
            if self.node(n).pi.is_none() {
                let nd = self.node_mut(n);
                nd.data = p;
                nd.pi = Some(pi);
                self.ela.insert(pi, n);
                return;
            }
            let sep = self.node(n).sep;
            if sep > p[dir] {
                next = self.node(n).left;
                bmax[dir] = sep;
                lr = false;
            } else {
                next = self.node(n).right;
                bmin[dir] = sep;
                lr = true;
            }
            dir += 1;
            if dir == 3 {
                dir = 0;
            }
        }

        let id = NodeId::try_from(self.nodes.len()).expect("PointTree3: too many nodes");
        let mut new = Adt3Node::new();
        new.data = p;
        new.pi = Some(pi);
        new.sep = (bmin[dir] + bmax[dir]) / 2.0;
        new.father = Some(node);
        self.nodes.push(new);
        self.ela.insert(pi, id);
        if lr {
            self.node_mut(node).right = Some(id);
        } else {
            self.node_mut(node).left = Some(id);
        }
        let mut up = Some(node);
        while let Some(n) = up {
            self.node_mut(n).nchilds += 1;
            up = self.node(n).father;
        }
    }

    /// Calls `f` with the id of every point in the closed box `[pmin, pmax]`.
    pub fn for_each_in(&self, pmin: &Point3, pmax: &Point3, mut f: impl FnMut(T)) {
        let bmin = to_f32(pmin);
        let bmax = to_f32(pmax);
        let mut stack: Vec<(NodeId, usize)> = vec![(Self::ROOT, 0)];
        while let Some((id, dir)) = stack.pop() {
            let node = self.node(id);
            if let Some(pi) = node.pi {
                let d = &node.data;
                if (0..3).all(|i| d[i] >= bmin[i] && d[i] <= bmax[i]) {
                    f(pi);
                }
            }
            let ndir = if dir == 2 { 0 } else { dir + 1 };
            if let Some(l) = node.left {
                if bmin[dir] <= node.sep {
                    stack.push((l, ndir));
                }
            }
            if let Some(r) = node.right {
                if bmax[dir] >= node.sep {
                    stack.push((r, ndir));
                }
            }
        }
    }

    /// Ids of all points in the closed box `[pmin, pmax]`, in upstream's
    /// order (`GetIntersecting`).
    pub fn get_intersecting(&self, pmin: &Point3, pmax: &Point3) -> Vec<T> {
        let mut pis = Vec::new();
        self.get_intersecting_into(pmin, pmax, &mut pis);
        pis
    }

    /// Like [`PointTree3::get_intersecting`], reusing `pis` (cleared first).
    pub fn get_intersecting_into(&self, pmin: &Point3, pmax: &Point3, pis: &mut Vec<T>) {
        pis.clear();
        self.for_each_in(pmin, pmax, |pi| pis.push(pi));
    }

    /// Removes point `pi` (`DeleteElement`). Returns whether it was present.
    pub fn delete_element(&mut self, pi: T) -> bool {
        let Some(id) = self.ela.remove(&pi) else {
            return false;
        };
        self.node_mut(id).pi = None;
        let mut up = self.node(id).father;
        while let Some(n) = up {
            self.node_mut(n).nchilds -= 1;
            up = self.node(n).father;
        }
        true
    }

    /// Number of points in the tree.
    pub fn len(&self) -> usize {
        self.ela.len()
    }

    /// Is the tree empty?
    pub fn is_empty(&self) -> bool {
        self.ela.is_empty()
    }
}

// ---------------------------------------------------------------------------

/// Elements per leaf before it splits (`BoxTree::N`).
const BOX_TREE_LEAF_SIZE: usize = 100;

#[derive(Clone, Debug)]
struct Leaf<const D: usize, T> {
    /// `(pmin, pmax)` of each box: upstream's `Point<2*dim>`, split in two
    /// because stable Rust can't write `Point<{2 * D}>`.
    boxes: Vec<(Point<D>, Point<D>)>,
    index: Vec<T>,
}

impl<const D: usize, T> Leaf<D, T> {
    fn new() -> Self {
        Self { boxes: Vec::with_capacity(BOX_TREE_LEAF_SIZE), index: Vec::with_capacity(BOX_TREE_LEAF_SIZE) }
    }
}

/// Coordinate `d` of the `2*D`-dimensional point `(pmin, pmax)`.
#[inline]
fn coord<const D: usize>(b: &(Point<D>, Point<D>), d: usize) -> f64 {
    if d < D {
        b.0[d]
    } else {
        b.1[d - D]
    }
}

#[derive(Clone, Copy, Debug)]
enum BoxNode {
    Leaf(u32),
    Inner { children: [u32; 2], sep: f64 },
}

/// A search tree of axis-aligned boxes, answering "which boxes intersect this
/// box?" (`BoxTree<dim, T>` upstream).
///
/// Each box is stored as a point `(pmin, pmax)` in `2*D` dimensions in a k-d
/// tree with leaf buckets of 100 boxes. Queries are enlarged by a tolerance,
/// `1e-7 * diam(global box)` by default.
#[derive(Clone, Debug)]
pub struct BoxTree<const D: usize, T> {
    nodes: Vec<BoxNode>,
    leaves: Vec<Leaf<D, T>>,
    leaf_index: HashMap<T, u32>,
    global_min: Point<D>,
    global_max: Point<D>,
    tol: f64,
}

impl<const D: usize, T: Copy + Eq + Hash> BoxTree<D, T> {
    /// An empty tree for boxes inside `[pmin, pmax]`.
    pub fn new(pmin: &Point<D>, pmax: &Point<D>) -> Self {
        Self {
            nodes: vec![BoxNode::Leaf(0)],
            leaves: vec![Leaf::new()],
            leaf_index: HashMap::default(),
            global_min: *pmin,
            global_max: *pmax,
            tol: 1e-7 * dist(pmax, pmin),
        }
    }

    /// An empty tree for boxes inside `bbox`.
    pub fn from_bbox(bbox: &BBox<D>) -> Self {
        Self::new(bbox.pmin(), bbox.pmax())
    }

    /// Sets the query tolerance (`SetTolerance`).
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tol = tol;
    }

    /// The query tolerance (`GetTolerance`).
    pub fn tolerance(&self) -> f64 {
        self.tol
    }

    /// Number of leaves (`GetNLeaves`).
    pub fn n_leaves(&self) -> usize {
        self.leaves.len()
    }

    /// Number of nodes (`GetNNodes`).
    pub fn n_nodes(&self) -> usize {
        self.nodes.len()
    }

    /// Number of boxes in the tree.
    pub fn len(&self) -> usize {
        self.leaf_index.len()
    }

    /// Is the tree empty?
    pub fn is_empty(&self) -> bool {
        self.leaf_index.is_empty()
    }

    /// Calls `f` with the id of each box intersecting `[pmin, pmax]` (both
    /// enlarged by the tolerance) until `f` returns `true`
    /// (`GetFirstIntersecting`).
    pub fn get_first_intersecting(&self, pmin: &Point<D>, pmax: &Point<D>, mut f: impl FnMut(T) -> bool) {
        // query box in 2D dimensions: a stored box (bmin, bmax) intersects iff
        // bmin <= pmax + tol and bmax >= pmin - tol
        let mut tpmin = (self.global_min, Point::<D>::default());
        let mut tpmax = (Point::<D>::default(), self.global_max);
        for i in 0..D {
            tpmax.0[i] = pmax[i] + self.tol;
            tpmin.1[i] = pmin[i] - self.tol;
        }

        let mut stack: Vec<(u32, usize)> = vec![(0, 0)];
        while let Some((id, dir)) = stack.pop() {
            match self.nodes[id as usize] {
                BoxNode::Leaf(l) => {
                    let leaf = &self.leaves[l as usize];
                    for (b, &pi) in leaf.boxes.iter().zip(&leaf.index) {
                        let mut intersect = true;
                        for d in 0..D {
                            if b.0[d] > tpmax.0[d] {
                                intersect = false;
                            }
                        }
                        for d in 0..D {
                            if b.1[d] < tpmin.1[d] {
                                intersect = false;
                            }
                        }
                        if intersect && f(pi) {
                            return;
                        }
                    }
                }
                BoxNode::Inner { children, sep } => {
                    let newdir = if dir + 1 == 2 * D { 0 } else { dir + 1 };
                    if coord(&tpmin, dir) <= sep {
                        stack.push((children[0], newdir));
                    }
                    if coord(&tpmax, dir) >= sep {
                        stack.push((children[1], newdir));
                    }
                }
            }
        }
    }

    /// Ids of all boxes intersecting `[pmin, pmax]`, in upstream's order
    /// (`GetIntersecting`).
    pub fn get_intersecting(&self, pmin: &Point<D>, pmax: &Point<D>) -> Vec<T> {
        let mut pis = Vec::new();
        self.get_intersecting_into(pmin, pmax, &mut pis);
        pis
    }

    /// Like [`BoxTree::get_intersecting`], reusing `pis` (cleared first).
    pub fn get_intersecting_into(&self, pmin: &Point<D>, pmax: &Point<D>, pis: &mut Vec<T>) {
        pis.clear();
        self.get_first_intersecting(pmin, pmax, |pi| {
            pis.push(pi);
            false
        });
    }

    /// Inserts the box `bbox` with id `pi`.
    pub fn insert_bbox(&mut self, bbox: &BBox<D>, pi: T) {
        self.insert(bbox.pmin(), bbox.pmax(), pi);
    }

    fn leaf_add(&mut self, leaf: u32, b: (Point<D>, Point<D>), pi: T) {
        let l = &mut self.leaves[leaf as usize];
        l.boxes.push(b);
        l.index.push(pi);
        self.leaf_index.insert(pi, leaf);
    }

    /// Inserts the box `[pmin, pmax]` with id `pi` (`Insert`).
    pub fn insert(&mut self, pmin: &Point<D>, pmax: &Point<D>, pi: T) {
        let p = (*pmin, *pmax);
        let mut dir = 0;
        let mut node = 0u32;
        let leaf = loop {
            match self.nodes[node as usize] {
                BoxNode::Leaf(l) => break l,
                BoxNode::Inner { children, sep } => {
                    node = if coord(&p, dir) < sep { children[0] } else { children[1] };
                    dir += 1;
                    if dir == 2 * D {
                        dir = 0;
                    }
                }
            }
        };

        if self.leaves[leaf as usize].index.len() < BOX_TREE_LEAF_SIZE {
            self.leaf_add(leaf, p, pi);
            return;
        }

        // split the full leaf at the median of coordinate `dir`
        let old = std::mem::replace(&mut self.leaves[leaf as usize], Leaf::new());
        let coords: Vec<f64> = old.boxes.iter().map(|b| coord(b, dir)).collect();
        let mut order: Vec<usize> = (0..old.boxes.len()).collect();
        quick_sort_indices(&coords, &mut order);
        let isplit = BOX_TREE_LEAF_SIZE / 2;

        // leaf1 reuses the old leaf's slot; leaf2 is new
        let leaf1 = leaf;
        let leaf2 = u32::try_from(self.leaves.len()).expect("BoxTree: too many leaves");
        self.leaves.push(Leaf::new());
        for &i in &order[..isplit] {
            self.leaf_add(leaf1, old.boxes[i], old.index[i]);
        }
        for &i in &order[isplit..] {
            self.leaf_add(leaf2, old.boxes[i], old.index[i]);
        }

        let n1 = u32::try_from(self.nodes.len()).expect("BoxTree: too many nodes");
        self.nodes.push(BoxNode::Leaf(leaf1));
        self.nodes.push(BoxNode::Leaf(leaf2));
        let sep = 0.5 * (coords[order[isplit - 1]] + coords[order[isplit]]);
        self.nodes[node as usize] = BoxNode::Inner { children: [n1, n1 + 1], sep };

        let target = if coord(&p, dir) < sep { leaf1 } else { leaf2 };
        self.leaf_add(target, p, pi);
    }

    /// Removes box `pi` (`DeleteElement`). Returns whether it was present.
    ///
    /// Like upstream, the last box of the leaf moves into the freed slot, and
    /// leaves are never merged.
    pub fn delete_element(&mut self, pi: T) -> bool {
        let Some(leaf) = self.leaf_index.remove(&pi) else {
            return false;
        };
        let l = &mut self.leaves[leaf as usize];
        if let Some(i) = l.index.iter().position(|&x| x == pi) {
            l.index.swap_remove(i);
            l.boxes.swap_remove(i);
        }
        true
    }
}

/// Entries per leaf of a [`DelaunayTree2`].
const DT_N: usize = 100;

struct DtLeaf {
    p: Vec<[f64; 4]>,
    index: Vec<usize>,
    nr: usize,
}

struct DtNode {
    children: Option<[usize; 2]>,
    leaf: usize,
    sep: f64,
}

/// The box search tree of 2D Delaunay meshing (`DelaunayTree<2>`): boxes
/// are points `(pmin, pmax)` in 4D, kept in leaves of up to 100 that split
/// at the median of the next coordinate.
pub struct DelaunayTree2 {
    nodes: Vec<DtNode>,
    leaf_store: Vec<DtLeaf>,
    leaves: Vec<usize>,
    leaf_index: Vec<i64>,
    global_min: Point2,
    global_max: Point2,
    tol: f64,
}

impl DelaunayTree2 {
    /// An empty tree for boxes in `[pmin, pmax]`.
    pub fn new(pmin: Point2, pmax: Point2) -> Self {
        Self {
            nodes: vec![DtNode { children: None, leaf: 0, sep: 0.0 }],
            leaf_store: vec![DtLeaf { p: Vec::new(), index: Vec::new(), nr: 0 }],
            leaves: vec![0],
            leaf_index: Vec::new(),
            global_min: pmin,
            global_max: pmax,
            tol: 1e-7 * crate::point::dist(&pmax, &pmin),
        }
    }

    /// The query tolerance, `1e-7` of the diagonal (`GetTolerance`).
    pub fn tolerance(&self) -> f64 {
        self.tol
    }

    fn leaf_add(&mut self, leaf: usize, p: [f64; 4], aindex: usize) {
        let l = &mut self.leaf_store[leaf];
        l.p.push(p);
        l.index.push(aindex);
        if self.leaf_index.len() < aindex + 1 {
            self.leaf_index.resize(aindex + 1, -1);
        }
        self.leaf_index[aindex] = l.nr as i64;
    }

    /// Calls `func` with the boxes meeting `[pmin, pmax]` (enlarged by the
    /// tolerance) until it returns `true` (`GetFirstIntersecting`).
    pub fn get_first_intersecting(&self, pmin: &Point2, pmax: &Point2, mut func: impl FnMut(usize) -> bool) {
        let mut tpmin = [0.0; 4];
        let mut tpmax = [0.0; 4];
        for i in 0..2 {
            tpmin[i] = self.global_min[i];
            tpmax[i] = pmax[i] + self.tol;
            tpmin[i + 2] = pmin[i] - self.tol;
            tpmax[i + 2] = self.global_max[i];
        }
        let mut stack = vec![(0usize, 0usize)];
        while let Some((node, dir)) = stack.pop() {
            let n = &self.nodes[node];
            match n.children {
                None => {
                    let leaf = &self.leaf_store[n.leaf];
                    for (i, p) in leaf.p.iter().enumerate() {
                        let mut intersect = true;
                        for d in 0..2 {
                            if p[d] > tpmax[d] {
                                intersect = false;
                            }
                        }
                        for d in 2..4 {
                            if p[d] < tpmin[d] {
                                intersect = false;
                            }
                        }
                        if intersect && func(leaf.index[i]) {
                            return;
                        }
                    }
                }
                Some([c0, c1]) => {
                    let newdir = if dir + 1 == 4 { 0 } else { dir + 1 };
                    if tpmin[dir] <= n.sep {
                        stack.push((c0, newdir));
                    }
                    if tpmax[dir] >= n.sep {
                        stack.push((c1, newdir));
                    }
                }
            }
        }
    }

    /// Inserts the box `[pmin, pmax]` as `pi` (`Insert`).
    pub fn insert(&mut self, pmin: &Point2, pmax: &Point2, pi: usize) {
        let p = [pmin[0], pmin[1], pmax[0], pmax[1]];
        let mut dir = 0;
        let mut node = 0;
        while let Some([c0, c1]) = self.nodes[node].children {
            node = if p[dir] < self.nodes[node].sep { c0 } else { c1 };
            dir += 1;
            if dir == 4 {
                dir = 0;
            }
        }
        let leaf = self.nodes[node].leaf;
        if self.leaf_store[leaf].p.len() < DT_N {
            self.leaf_add(leaf, p, pi);
            return;
        }
        // split the leaf at the median in direction dir
        let n_elements = self.leaf_store[leaf].p.len();
        let coords: Vec<f64> = self.leaf_store[leaf].p.iter().map(|q| q[dir]).collect();
        let mut order: Vec<usize> = (0..n_elements).collect();
        quick_sort_indices(&coords, &mut order);
        let isplit = DT_N / 2;
        let old = std::mem::replace(&mut self.leaf_store[leaf], DtLeaf { p: Vec::new(), index: Vec::new(), nr: 0 });
        let leaf1 = leaf;
        self.leaf_store[leaf1].nr = old.nr;
        let leaf2 = self.leaf_store.len();
        self.leaf_store.push(DtLeaf { p: Vec::new(), index: Vec::new(), nr: self.leaves.len() });
        self.leaves.push(leaf2);
        self.leaves[old.nr] = leaf1;
        for &i in &order[..isplit] {
            self.leaf_add(leaf1, old.p[i], old.index[i]);
        }
        for &i in &order[isplit..DT_N] {
            self.leaf_add(leaf2, old.p[i], old.index[i]);
        }
        let node1 = self.nodes.len();
        self.nodes.push(DtNode { children: None, leaf: leaf1, sep: 0.0 });
        let node2 = self.nodes.len();
        self.nodes.push(DtNode { children: None, leaf: leaf2, sep: 0.0 });
        let sep = 0.5 * (old.p[order[isplit - 1]][dir] + old.p[order[isplit]][dir]);
        let n = &mut self.nodes[node];
        n.children = Some([node1, node2]);
        n.sep = sep;
        if p[dir] < sep {
            self.leaf_add(leaf1, p, pi);
        } else {
            self.leaf_add(leaf2, p, pi);
        }
    }

    /// Removes box `pi` (`DeleteElement`); the last box of its leaf takes
    /// its place.
    pub fn delete_element(&mut self, pi: usize) {
        let leaf = self.leaves[self.leaf_index[pi] as usize];
        self.leaf_index[pi] = -1;
        let l = &mut self.leaf_store[leaf];
        if let Some(i) = l.index.iter().position(|&x| x == pi) {
            l.index.swap_remove(i);
            l.p.swap_remove(i);
        }
    }
}

/// ngcore's `QuickSortI`: sorts `index` so that `data[index[..]]` ascends.
///
/// Reimplemented exactly (Hoare partition, middle pivot) rather than using
/// `sort_by`, because the order of equal keys decides which leaf a box lands in
/// and therefore the order of query results.
pub fn quick_sort_indices(data: &[f64], index: &mut [usize]) {
    if index.len() <= 1 {
        return;
    }
    let mut i: isize = 0;
    let mut j: isize = index.len() as isize - 1;
    let midval = index[((i + j) / 2) as usize];
    loop {
        while data[index[i as usize]] < data[midval] {
            i += 1;
        }
        while data[midval] < data[index[j as usize]] {
            j -= 1;
        }
        if i <= j {
            index.swap(i as usize, j as usize);
            i += 1;
            j -= 1;
        }
        if i > j {
            break;
        }
    }
    let (left, right) = (((j + 1).max(0)) as usize, i as usize);
    quick_sort_indices(data, &mut index[..left]);
    quick_sort_indices(data, &mut index[right..]);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point::Point2;

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 11) as f64) / ((1u64 << 53) as f64)
    }

    #[test]
    fn point_tree_matches_brute_force() {
        let mut seed = 1;
        let pts: Vec<Point3> = (0..2000).map(|_| Point3::new(lcg(&mut seed), lcg(&mut seed), lcg(&mut seed))).collect();
        let mut tree = PointTree3::new(&Point3::splat(0.0), &Point3::splat(1.0));
        for (i, p) in pts.iter().enumerate() {
            tree.insert(p, i);
        }
        for i in (0..2000).step_by(3) {
            assert!(tree.delete_element(i));
        }
        assert!(!tree.delete_element(0));
        let (qmin, qmax) = (Point3::new(0.2, 0.3, 0.1), Point3::new(0.5, 0.6, 0.9));
        let mut got = tree.get_intersecting(&qmin, &qmax);
        got.sort_unstable();
        let want: Vec<usize> = (0..2000)
            .filter(|i| i % 3 != 0)
            .filter(|&i| (0..3).all(|d| pts[i][d] as f32 >= qmin[d] as f32 && pts[i][d] as f32 <= qmax[d] as f32))
            .collect();
        assert_eq!(got, want);
    }

    #[test]
    fn box_tree_matches_brute_force() {
        let mut seed = 7;
        let boxes: Vec<(Point2, Point2)> = (0..3000)
            .map(|_| {
                let c = Point2::new(lcg(&mut seed), lcg(&mut seed));
                let h = 0.01 * lcg(&mut seed);
                (Point2::new(c[0] - h, c[1] - h), Point2::new(c[0] + h, c[1] + h))
            })
            .collect();
        let mut tree = BoxTree::<2, u32>::new(&Point2::splat(0.0), &Point2::splat(1.0));
        for (i, b) in boxes.iter().enumerate() {
            tree.insert(&b.0, &b.1, i as u32);
        }
        assert!(tree.n_leaves() > 30);
        for i in (0..3000).step_by(5) {
            assert!(tree.delete_element(i));
        }
        let tol = tree.tolerance();
        for q in 0..50 {
            let c = Point2::new(lcg(&mut seed), lcg(&mut seed));
            let (qmin, qmax) = (Point2::new(c[0] - 0.05, c[1] - 0.05), Point2::new(c[0] + 0.05, c[1] + 0.05));
            let mut got = tree.get_intersecting(&qmin, &qmax);
            got.sort_unstable();
            let want: Vec<u32> = (0..3000u32)
                .filter(|i| i % 5 != 0)
                .filter(|&i| {
                    let b = &boxes[i as usize];
                    (0..2).all(|d| b.0[d] <= qmax[d] + tol && b.1[d] >= qmin[d] - tol)
                })
                .collect();
            assert_eq!(got, want, "query {q}");
        }
    }

    #[test]
    fn quick_sort_indices_sorts() {
        let data = [3.0, 1.0, 2.0, 1.0, 5.0, 0.0, 2.0];
        let mut idx: Vec<usize> = (0..data.len()).collect();
        quick_sort_indices(&data, &mut idx);
        assert!(idx.windows(2).all(|w| data[w[0]] <= data[w[1]]));
    }
}
