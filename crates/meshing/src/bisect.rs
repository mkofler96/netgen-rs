//! Bisection refinement (`bisect.cpp`): marked tets are bisected at their
//! marked edge (Arnold-Mukherjee), prisms, identifications, trigs and quads
//! accordingly, closing hanging nodes, with the refinement hierarchy
//! (`mlbetweennodes`, parent elements, `level_nv`) kept in the mesh.
//!
//! Upstream keeps the marked elements between calls in the mesh
//! (`bisectioninfo`); here the caller keeps a [`BisectionInfo`]. Fields
//! upstream leaves uninitialized (newest vertices of the first marked
//! elements, orders of split quads) start at -1 / 1 here. Not ported: the
//! repair of bad elements (disabled upstream) and the quality loss output
//! (`quality_loss`, which needs `validate.cpp`).

use std::collections::HashMap;

use netgen_gprim::adtree::quick_sort_indices;
use netgen_gprim::point::center2;
use netgen_gprim::{dist, Point3};
use netgen_mesh::element::{Element, Element2d, ElementType, PointGeomInfo};
use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::{
    ElementIndex, FaceRegionIndex, PointIndex, SegmentIndex, SurfaceElementIndex, VolumeRegionIndex,
};
use netgen_mesh::{EdgePointGeomInfo, Mesh};

use crate::geometry::RefinementGeometry;

/// Options of [`bisect`] (`BisectionOptions`).
#[derive(Clone, Debug, Default)]
pub struct BisectionOptions {
    /// A file with the elements to refine (`refinementfilename`).
    pub refinementfilename: Option<String>,
    /// Refine the elements with the refinement flag (`usemarkedelements`).
    pub usemarkedelements: bool,
    /// Raise the order of marked elements not at singular points instead
    /// of refining them (`refine_hp`).
    pub refine_hp: bool,
    /// Raise the order of marked elements only (`refine_p`).
    pub refine_p: bool,
    /// Bisect marked elements once instead of three times (`onlyonce`).
    pub onlyonce: bool,
}

/// A tet with its marked edges (`MarkedTet`); the bit fields of upstream
/// are masked to their widths.
#[derive(Clone, Copy, Debug)]
pub struct MarkedTet {
    /// Points.
    pub pnums: [PointIndex; 4],
    /// Material.
    pub matindex: VolumeRegionIndex,
    /// Times to bisect (2 bits).
    pub marked: u8,
    /// Arnold-Mukherjee flag.
    pub flagged: bool,
    /// The marked edge (local points).
    pub tetedge1: u8,
    /// The marked edge (local points).
    pub tetedge2: u8,
    /// The marked edge of face k (without point k): the point it misses.
    pub faceedges: [i8; 4],
    /// Raise the order.
    pub incorder: bool,
    /// Order (6 bits).
    pub order: u8,
    /// The newest vertex.
    pub newest_vertex: i8,
}

impl Default for MarkedTet {
    fn default() -> Self {
        Self {
            pnums: [PointIndex::INVALID; 4],
            matindex: VolumeRegionIndex::INVALID,
            marked: 0,
            flagged: false,
            tetedge1: 0,
            tetedge2: 0,
            faceedges: [0; 4],
            incorder: false,
            order: 1,
            newest_vertex: -1,
        }
    }
}

/// A prism (or degenerate prism) with its marked edge (`MarkedPrism`).
#[derive(Clone, Copy, Debug, Default)]
pub struct MarkedPrism {
    /// Points.
    pub pnums: [PointIndex; 6],
    /// Material.
    pub matindex: VolumeRegionIndex,
    /// Times to bisect.
    pub marked: i32,
    /// The marked edge: the one without point k.
    pub markededge: i32,
    /// Raise the order.
    pub incorder: bool,
    /// Order (6 bits).
    pub order: u8,
}

/// Identified faces or (2D) edges (`MarkedIdentification`).
#[derive(Clone, Copy, Debug, Default)]
pub struct MarkedIdentification {
    /// Points of one side (3 or 4; 2 in 2D).
    pub np: usize,
    /// Points of both sides.
    pub pnums: [PointIndex; 8],
    /// Times to bisect.
    pub marked: i32,
    /// The marked edge: the one starting at point k.
    pub markededge: i32,
    /// Raise the order.
    pub incorder: bool,
    /// Order (6 bits).
    pub order: u8,
}

/// A trig with its marked edge (`MarkedTri`).
#[derive(Clone, Copy, Debug)]
pub struct MarkedTri {
    /// Points.
    pub pnums: [PointIndex; 3],
    /// Points' surface parameters.
    pub pgeominfo: [PointGeomInfo; 3],
    /// Times to bisect.
    pub marked: i32,
    /// The marked edge: the one without point k.
    pub markededge: i32,
    /// Face descriptor.
    pub surfid: FaceRegionIndex,
    /// Raise the order.
    pub incorder: bool,
    /// Order (6 bits).
    pub order: u8,
    /// The newest vertex.
    pub newest_vertex: i8,
}

impl Default for MarkedTri {
    fn default() -> Self {
        Self {
            pnums: [PointIndex::INVALID; 3],
            pgeominfo: [PointGeomInfo::default(); 3],
            marked: 0,
            markededge: 0,
            surfid: FaceRegionIndex::INVALID,
            incorder: false,
            order: 1,
            newest_vertex: -1,
        }
    }
}

/// A quad (points 1 2 4 3 of the element) with its marked direction
/// (`MarkedQuad`).
#[derive(Clone, Copy, Debug, Default)]
pub struct MarkedQuad {
    /// Points.
    pub pnums: [PointIndex; 4],
    /// Points' surface parameters.
    pub pgeominfo: [PointGeomInfo; 4],
    /// Times to bisect.
    pub marked: i32,
    /// 0/2: vertical, 1/3: horizontal.
    pub markededge: i32,
    /// Face descriptor.
    pub surfid: FaceRegionIndex,
    /// Raise the order.
    pub incorder: bool,
    /// Order (6 bits).
    pub order: u8,
}

/// The marked elements kept between bisections (`BisectionInfo`).
#[derive(Clone, Debug, Default)]
pub struct BisectionInfo {
    /// Tets.
    pub mtets: Vec<MarkedTet>,
    /// Prisms.
    pub mprisms: Vec<MarkedPrism>,
    /// Identifications.
    pub mids: Vec<MarkedIdentification>,
    /// Trigs.
    pub mtris: Vec<MarkedTri>,
    /// Quads.
    pub mquads: Vec<MarkedQuad>,
}

type IdMap = Vec<PointIndex>;
type EdgeNumbers = HashMap<[PointIndex; 2], i32>;

fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
    if a <= b {
        [a, b]
    } else {
        [b, a]
    }
}

fn pt(mesh: &Mesh, pi: PointIndex) -> Point3 {
    *mesh.points()[pi.idx().expect("valid point")].point()
}

fn idmap_get(m: &IdMap, pi: PointIndex) -> PointIndex {
    pi.idx().and_then(|i| m.get(i)).copied().unwrap_or(PointIndex::INVALID)
}

/// `BTSortEdges`: numbers the edges by length, edges of a prism stack or
/// identified edges sharing the number of the shortest; returns the count.
fn bt_sort_edges(mesh: &Mesh, idmaps: &[IdMap], edgenumber: &mut EdgeNumbers) -> i32 {
    const TETEDGES: [[usize; 2]; 6] = [[1, 2], [1, 3], [1, 4], [2, 3], [2, 4], [3, 4]];
    const PRISMEDGES: [[usize; 2]; 6] = [[1, 2], [1, 3], [2, 3], [4, 5], [4, 6], [5, 6]];
    const PYRAMIDEDGES: [[usize; 2]; 6] = [[1, 2], [3, 4], [1, 5], [2, 5], [3, 5], [4, 5]];
    let mut edges: Vec<[PointIndex; 2]> = Vec::new();
    let mut cntedges = 0;
    let mut add = |i2: [PointIndex; 2], edgenumber: &mut EdgeNumbers| {
        if let std::collections::hash_map::Entry::Vacant(e) = edgenumber.entry(i2) {
            cntedges += 1;
            edges.push(i2);
            e.insert(cntedges);
        }
    };
    for el in mesh.volume_elements() {
        let tip = match el.typ() {
            ElementType::Tet | ElementType::Tet10 => &TETEDGES,
            ElementType::Prism | ElementType::Prism12 => &PRISMEDGES,
            ElementType::Pyramid => &PYRAMIDEDGES,
            _ => panic!("Bisect, element type not handled in switch"),
        };
        for e in tip {
            add(sorted2(el[e[0] - 1], el[e[1] - 1]), edgenumber);
        }
    }
    for el in mesh.surface_elements() {
        let tip: &[[usize; 2]] = match el.typ() {
            ElementType::Trig | ElementType::Trig6 => &[[1, 2], [2, 3], [3, 1]],
            ElementType::Quad | ElementType::Quad6 => &[[1, 2], [2, 3], [3, 4], [4, 1]],
            _ => &[],
        };
        for e in tip {
            add(sorted2(el[e[0] - 1], el[e[1] - 1]), edgenumber);
        }
    }
    let cntedges = edges.len();
    let mut eclasses: Vec<i32> = (1..=cntedges as i32).collect();
    let join = |eclasses: &mut Vec<i32>, c1: i32, c2: i32| -> bool {
        let (a, b) = ((c1 - 1) as usize, (c2 - 1) as usize);
        if eclasses[a] > eclasses[b] {
            eclasses[a] = eclasses[b];
            true
        } else if eclasses[b] > eclasses[a] {
            eclasses[b] = eclasses[a];
            true
        } else {
            false
        }
    };
    loop {
        let mut go_on = false;
        for el in mesh.volume_elements() {
            let pairs: [[usize; 4]; 3] = match el.typ() {
                ElementType::Prism | ElementType::Prism12 => [[1, 2, 4, 5], [2, 3, 5, 6], [1, 3, 4, 6]],
                ElementType::Pyramid => [[1, 2, 4, 3], [1, 5, 4, 5], [2, 5, 3, 5]],
                _ => continue,
            };
            for p in pairs {
                let e1 = sorted2(el[p[0] - 1], el[p[1] - 1]);
                let e2 = sorted2(el[p[2] - 1], el[p[3] - 1]);
                let (c1, c2) = (edgenumber[&e1], edgenumber[&e2]);
                go_on |= join(&mut eclasses, c1, c2);
            }
        }
        for el2d in mesh.surface_elements() {
            let np = el2d.np();
            for i in 0..np {
                let e1 = sorted2(el2d[i], el2d[(i + 1) % np]);
                for m in idmaps {
                    let e2 = [idmap_get(m, e1[0]), idmap_get(m, e1[1])];
                    if !e2[0].is_valid() || !e2[1].is_valid() || e1[0] == e2[0] || e1[1] == e2[1] {
                        continue;
                    }
                    let e2 = sorted2(e2[0], e2[1]);
                    let Some(&c2) = edgenumber.get(&e2) else { continue };
                    let c1 = edgenumber[&e1];
                    go_on |= join(&mut eclasses, c1, c2);
                }
            }
        }
        if !go_on {
            break;
        }
    }
    let mut edgelength: Vec<f64> = edges.iter().map(|e| dist(&pt(mesh, e[0]), &pt(mesh, e[1]))).collect();
    for i in 1..=cntedges {
        let c = eclasses[i - 1] as usize;
        if c != i {
            if edgelength[i - 1] < edgelength[c - 1] {
                edgelength[c - 1] = edgelength[i - 1];
            }
            edgelength[i - 1] = 1e20;
        }
    }
    let mut eclasstab: Vec<Vec<usize>> = vec![Vec::new(); cntedges];
    for i in 1..=cntedges {
        eclasstab[(eclasses[i - 1] - 1) as usize].push(i - 1);
    }
    let mut sorted: Vec<usize> = (0..cntedges).collect();
    quick_sort_indices(&edgelength, &mut sorted);
    let mut cnt = 0;
    for &s in &sorted {
        for &e in &eclasstab[s] {
            cnt += 1;
            edgenumber.insert(edges[e], cnt);
        }
    }
    cnt
}

fn en(edgenumber: &EdgeNumbers, a: PointIndex, b: PointIndex) -> i32 {
    edgenumber.get(&sorted2(a, b)).copied().unwrap_or(0)
}

/// `BTDefineMarkedTet`
fn bt_define_marked_tet(el: &Element, edgenumber: &EdgeNumbers) -> MarkedTet {
    let mut mt = MarkedTet::default();
    for i in 0..4 {
        mt.pnums[i] = el[i];
    }
    let mut val = 0;
    for i in 0..3 {
        for j in i + 1..4 {
            let hval = en(edgenumber, mt.pnums[i], mt.pnums[j]);
            if hval > val {
                val = hval;
                mt.tetedge1 = i as u8;
                mt.tetedge2 = j as u8;
            }
        }
    }
    for k in 0..4 {
        let mut val = 0;
        for i in 0..3 {
            for j in i + 1..4 {
                if i != k && j != k {
                    let hval = en(edgenumber, mt.pnums[i], mt.pnums[j]);
                    if hval > val {
                        val = hval;
                        mt.faceedges[k] = (6 - k - i - j) as i8;
                    }
                }
            }
        }
    }
    mt
}

/// `BTDefineMarkedPrism`: prisms as they are, pyramids and tets as
/// degenerate prisms.
fn bt_define_marked_prism(typ: ElementType, p: &[PointIndex], edgenumber: &EdgeNumbers) -> MarkedPrism {
    let mut mp = MarkedPrism { order: 1, ..MarkedPrism::default() };
    match typ {
        ElementType::Prism | ElementType::Prism12 => mp.pnums.copy_from_slice(&p[..6]),
        ElementType::Pyramid => {
            for (i, &m) in [1, 2, 5, 4, 3, 5].iter().enumerate() {
                mp.pnums[i] = p[m - 1];
            }
        }
        ElementType::Tet | ElementType::Tet10 => {
            for (i, &m) in [1, 4, 3, 2, 4, 3].iter().enumerate() {
                mp.pnums[i] = p[m - 1];
            }
        }
        _ => {}
    }
    let mut val = 0;
    for i in 0..2 {
        for j in i + 1..3 {
            let hval = en(edgenumber, mp.pnums[i], mp.pnums[j]);
            if hval > val {
                val = hval;
                mp.markededge = (3 - i - j) as i32;
            }
        }
    }
    mp
}

/// `BTDefineMarkedId`: the identification of a surface element by `idmap`,
/// if it is one and this side has the smaller points.
fn bt_define_marked_id(el: &Element2d, edgenumber: &EdgeNumbers, idmap: &IdMap) -> Option<MarkedIdentification> {
    let mut mi = MarkedIdentification { np: el.np(), order: 1, ..MarkedIdentification::default() };
    let mut identified = true;
    let (mut min1, mut min2) = (PointIndex::INVALID, PointIndex::INVALID);
    let mut j = 0;
    while identified && j < mi.np {
        mi.pnums[j] = el[j];
        mi.pnums[j + mi.np] = idmap_get(idmap, el[j]);
        if j == 0 || el[j] < min1 {
            min1 = el[j];
        }
        if j == 0 || mi.pnums[j + mi.np] < min2 {
            min2 = mi.pnums[j + mi.np];
        }
        identified = mi.pnums[j + mi.np].is_valid() && mi.pnums[j + mi.np] != mi.pnums[j];
        j += 1;
    }
    if !(identified && min1 < min2) {
        return None;
    }
    let mut val = 0;
    for i in 0..mi.np {
        let hval = en(edgenumber, mi.pnums[i], mi.pnums[(i + 1) % mi.np]);
        if hval > val {
            val = hval;
            mi.markededge = i as i32;
        }
    }
    Some(mi)
}

/// `BTDefineMarkedTri`
fn bt_define_marked_tri(el: &Element2d, edgenumber: &EdgeNumbers) -> MarkedTri {
    let mut mt = MarkedTri::default();
    for i in 0..3 {
        mt.pnums[i] = el[i];
        mt.pgeominfo[i] = el.geominfo()[i];
    }
    mt.surfid = el.index();
    let mut val = -1;
    for i in 0..2 {
        for j in i + 1..3 {
            let hval = en(edgenumber, mt.pnums[i], mt.pnums[j]);
            if hval > val {
                val = hval;
                mt.markededge = (3 - i - j) as i32;
            }
        }
    }
    mt
}

/// `BTDefineMarkedQuad`: points 1 2 4 3.
fn bt_define_marked_quad(el: &Element2d) -> MarkedQuad {
    let mut mq = MarkedQuad { order: 1, ..MarkedQuad::default() };
    for i in 0..4 {
        mq.pnums[i] = el[i];
        mq.pgeominfo[i] = el.geominfo()[i];
    }
    mq.pnums.swap(2, 3);
    mq.pgeominfo.swap(2, 3);
    mq.surfid = el.index();
    mq
}

/// `BTMarkTets`: marks the elements larger than the mesh size asks.
fn bt_mark_tets(mtets: &mut [MarkedTet], mprisms: &mut [MarkedPrism], mesh: &Mesh) -> bool {
    let mut marked = false;
    let hv: Vec<f64> = mesh.points().iter().map(|p| mesh.get_h(*p.point(), 1)).collect();
    let h_of = |pn: &[PointIndex], nedge: usize| {
        let mut h = 0.0f64;
        for j in 0..nedge - 1 {
            for k in j + 1..nedge {
                let hh = netgen_gprim::dist2(&pt(mesh, pn[j]), &pt(mesh, pn[k]));
                if hh > h {
                    h = hh;
                }
            }
        }
        h.sqrt()
    };
    let hshould_of = |pn: &[PointIndex]| {
        let mut hs = 1e10f64;
        for p in pn {
            let hi = hv[p.idx().expect("valid point")];
            if hi < hs {
                hs = hi;
            }
        }
        hs
    };
    let mut hfac = 1.0;
    for step in 1..=2 {
        for t in mtets.iter_mut() {
            let h = h_of(&t.pnums, 4);
            let hshould = hshould_of(&t.pnums);
            if step == 1 {
                if h / hshould > hfac {
                    hfac = h / hshould;
                }
            } else if h > hshould * hfac {
                t.marked = 1;
                marked = true;
            } else {
                t.marked = 0;
            }
        }
        for p in mprisms.iter_mut() {
            let h = h_of(&p.pnums, 3);
            let hshould = hshould_of(&p.pnums);
            if step == 1 {
                if h / hshould > hfac {
                    hfac = h / hshould;
                }
            } else if h > hshould * hfac {
                p.marked = 1;
                marked = true;
            } else {
                p.marked = 0;
            }
        }
        if step == 1 {
            hfac = if hfac > 2.0 { hfac / 2.0 } else { 1.0 };
        }
    }
    marked
}

/// `BTBisectTet`: the two halves at new point `newp`.
fn bt_bisect_tet(oldtet: &MarkedTet, newp: PointIndex) -> (MarkedTet, MarkedTet) {
    let (te1, te2) = (oldtet.tetedge1 as i32, oldtet.tetedge2 as i32);
    let mut vis1 = 0;
    while vis1 == te1 || vis1 == te2 {
        vis1 += 1;
    }
    let vis2 = 6 - vis1 - te1 - te2;
    let istypep = (0..4).any(|i| oldtet.faceedges.iter().filter(|&&f| i32::from(f) == i).count() == 3);
    let mut t1 = MarkedTet { pnums: oldtet.pnums, ..MarkedTet::default() };
    let mut t2 = t1;
    t1.flagged = istypep && !oldtet.flagged;
    t2.flagged = t1.flagged;
    let nm = oldtet.marked.saturating_sub(1);
    t1.marked = nm;
    t2.marked = nm;
    t1.newest_vertex = oldtet.newest_vertex;
    let fe = |i: i32| i32::from(oldtet.faceedges[i as usize]);
    for i in 0..4i32 {
        if i == te1 {
            t2.newest_vertex = i as i8;
            t2.pnums[i as usize] = newp;
            t2.faceedges[i as usize] = oldtet.faceedges[i as usize];
            t2.faceedges[vis1 as usize] = i as i8;
            t2.faceedges[vis2 as usize] = i as i8;
            let mut j = 0;
            while j == i || j == fe(i) {
                j += 1;
            }
            let k = 6 - i - fe(i) - j;
            t2.tetedge1 = (j & 7) as u8;
            t2.tetedge2 = (k & 7) as u8;
            t2.faceedges[te2 as usize] = if istypep && oldtet.flagged { (6 - te1 - j - k) as i8 } else { te1 as i8 };
        }
        if i == te2 {
            t1.pnums[i as usize] = newp;
            t1.faceedges[i as usize] = oldtet.faceedges[i as usize];
            t1.faceedges[vis1 as usize] = i as i8;
            t1.faceedges[vis2 as usize] = i as i8;
            let mut j = 0;
            while j == i || j == fe(i) {
                j += 1;
            }
            let k = 6 - i - fe(i) - j;
            t1.tetedge1 = (j & 7) as u8;
            t1.tetedge2 = (k & 7) as u8;
            t1.faceedges[te1 as usize] = if istypep && oldtet.flagged { (6 - te2 - j - k) as i8 } else { te2 as i8 };
        }
    }
    t1.matindex = oldtet.matindex;
    t2.matindex = oldtet.matindex;
    t1.incorder = false;
    t1.order = oldtet.order;
    t2.incorder = false;
    t2.order = oldtet.order;
    (t1, t2)
}

/// `BTBisectPrism`
fn bt_bisect_prism(old: &MarkedPrism, newp1: PointIndex, newp2: PointIndex) -> (MarkedPrism, MarkedPrism) {
    let mut p1 = *old;
    let mut p2 = *old;
    let mut pe1 = 0;
    if pe1 == old.markededge {
        pe1 += 1;
    }
    let pe2 = 3 - old.markededge - pe1;
    p1.pnums[pe2 as usize] = newp1;
    p1.pnums[(pe2 + 3) as usize] = newp2;
    p1.markededge = pe2;
    p2.pnums[pe1 as usize] = newp1;
    p2.pnums[(pe1 + 3) as usize] = newp2;
    p2.markededge = pe1;
    let nm = (old.marked - 1).max(0);
    p1.marked = nm;
    p2.marked = nm;
    p1.incorder = false;
    p2.incorder = false;
    (p1, p2)
}

/// `BTBisectIdentification`
fn bt_bisect_identification(
    old: &MarkedIdentification,
    newp: &[PointIndex],
) -> (MarkedIdentification, MarkedIdentification) {
    let mut n1 = *old;
    let mut n2 = *old;
    let me = old.markededge as usize;
    if old.np == 2 {
        n1.pnums[1] = newp[0];
        n2.pnums[0] = newp[0];
        n1.pnums[3] = newp[1];
        n2.pnums[2] = newp[1];
        n1.markededge = 0;
        n2.markededge = 0;
    }
    if old.np == 3 {
        n1.pnums[(me + 1) % 3] = newp[0];
        n1.pnums[(me + 1) % 3 + 3] = newp[1];
        n1.markededge = ((me + 2) % 3) as i32;
        n2.pnums[me] = newp[0];
        n2.pnums[me + 3] = newp[1];
        n2.markededge = ((me + 1) % 3) as i32;
    } else if old.np == 4 {
        n1.pnums[(me + 1) % 4] = newp[0];
        n1.pnums[(me + 2) % 4] = newp[2];
        n1.pnums[(me + 1) % 4 + 4] = newp[1];
        n1.pnums[(me + 2) % 4 + 4] = newp[3];
        n1.markededge = ((me + 3) % 4) as i32;
        n2.pnums[me] = newp[0];
        n2.pnums[(me + 3) % 4] = newp[2];
        n2.pnums[me + 4] = newp[1];
        n2.pnums[(me + 3) % 4 + 4] = newp[3];
        n2.markededge = ((me + 1) % 4) as i32;
    }
    let nm = (old.marked - 1).max(0);
    n1.marked = nm;
    n2.marked = nm;
    n1.incorder = false;
    n2.incorder = false;
    (n1, n2)
}

/// `BTBisectTri`
fn bt_bisect_tri(old: &MarkedTri, newp: PointIndex, newpgi: PointGeomInfo) -> (MarkedTri, MarkedTri) {
    let mut t1 = *old;
    let mut t2 = *old;
    let mut pe1 = 0;
    if pe1 == old.markededge {
        pe1 += 1;
    }
    let pe2 = 3 - old.markededge - pe1;
    t1.pnums[pe2 as usize] = newp;
    t1.pgeominfo[pe2 as usize] = newpgi;
    t1.markededge = pe2;
    t1.newest_vertex = old.newest_vertex;
    t2.pnums[pe1 as usize] = newp;
    t2.pgeominfo[pe1 as usize] = newpgi;
    t2.markededge = pe1;
    t2.newest_vertex = pe1 as i8;
    let nm = (old.marked - 1).max(0);
    t1.marked = nm;
    t2.marked = nm;
    t1.incorder = false;
    t2.incorder = false;
    (t1, t2)
}

/// `BTBisectQuad`
fn bt_bisect_quad(
    old: &MarkedQuad,
    newp1: PointIndex,
    npgi1: PointGeomInfo,
    newp2: PointIndex,
    npgi2: PointGeomInfo,
) -> (MarkedQuad, MarkedQuad) {
    let mut q1 = *old;
    let mut q2 = *old;
    if old.markededge == 0 || old.markededge == 2 {
        q1.pnums[1] = newp1;
        q1.pgeominfo[1] = npgi1;
        q1.pnums[3] = newp2;
        q1.pgeominfo[3] = npgi2;
        q2.pnums[0] = newp1;
        q2.pgeominfo[0] = npgi1;
        q2.pnums[2] = newp2;
        q2.pgeominfo[2] = npgi2;
    } else {
        q1.pnums[2] = newp1;
        q1.pgeominfo[2] = npgi1;
        q1.pnums[3] = newp2;
        q1.pgeominfo[3] = npgi2;
        q2.pnums[0] = newp1;
        q2.pgeominfo[0] = npgi1;
        q2.pnums[1] = newp2;
        q2.pgeominfo[1] = npgi2;
    }
    let nm = (old.marked - 1).max(0);
    q1.marked = nm;
    q2.marked = nm;
    let me = if nm == 1 { 1 } else { 0 };
    q1.markededge = me;
    q2.markededge = me;
    (q1, q2)
}

type CutEdges = ClosedHashTable<[PointIndex; 2], PointIndex>;

fn mark_hanging_identifications(mids: &mut [MarkedIdentification], cutedges: &CutEdges) -> bool {
    let mut hanging = false;
    for mi in mids.iter_mut() {
        if mi.marked != 0 {
            hanging = true;
            continue;
        }
        let np = mi.np;
        for j in 0..np {
            let e1 = sorted2(mi.pnums[j], mi.pnums[(j + 1) % np]);
            let e2 = sorted2(mi.pnums[j + np], mi.pnums[(j + 1) % np + np]);
            if cutedges.contains(&e1) || cutedges.contains(&e2) {
                mi.marked = 1;
                hanging = true;
            }
        }
    }
    hanging
}

fn mark_hanging_tets(mtets: &mut [MarkedTet], cutedges: &CutEdges) -> bool {
    let mut hanging = false;
    for t in mtets.iter_mut() {
        if t.marked != 0 {
            hanging = true;
            continue;
        }
        for j in 0..3 {
            for k in j + 1..4 {
                if cutedges.contains(&sorted2(t.pnums[j], t.pnums[k])) {
                    t.marked = 1;
                    hanging = true;
                }
            }
        }
    }
    hanging
}

fn mark_hanging_prisms(mprisms: &mut [MarkedPrism], cutedges: &CutEdges) -> bool {
    let mut hanging = false;
    for p in mprisms.iter_mut() {
        if p.marked != 0 {
            hanging = true;
            continue;
        }
        for j in 0..2 {
            for k in j + 1..3 {
                let e1 = sorted2(p.pnums[j], p.pnums[k]);
                let e2 = sorted2(p.pnums[j + 3], p.pnums[k + 3]);
                if cutedges.contains(&e1) || cutedges.contains(&e2) {
                    p.marked = 1;
                    hanging = true;
                }
            }
        }
    }
    hanging
}

fn mark_hanging_tris(mtris: &mut [MarkedTri], cutedges: &CutEdges) -> bool {
    let mut hanging = false;
    for t in mtris.iter_mut() {
        if t.marked != 0 {
            hanging = true;
            continue;
        }
        for j in 0..2 {
            for k in j + 1..3 {
                if cutedges.contains(&sorted2(t.pnums[j], t.pnums[k])) {
                    t.marked = 1;
                    hanging = true;
                }
            }
        }
    }
    hanging
}

fn mark_hanging_quads(mquads: &mut [MarkedQuad], cutedges: &CutEdges) -> bool {
    let mut hanging = false;
    for q in mquads.iter_mut() {
        if q.marked != 0 {
            hanging = true;
            continue;
        }
        let used = |a: usize, b: usize| cutedges.contains(&sorted2(q.pnums[a], q.pnums[b]));
        if used(0, 1) || used(2, 3) {
            q.marked = 1;
            q.markededge = 0;
            hanging = true;
            continue;
        }
        if used(1, 3) || used(2, 0) {
            q.marked = 1;
            q.markededge = 1;
            hanging = true;
        }
    }
    hanging
}

/// `BisectTetsCopyMesh`: the marked elements of the mesh, unmarked.
fn bisect_tets_copy_mesh(mesh: &mut Mesh, info: &mut BisectionInfo, idmaps: &[IdMap]) {
    assert!(mesh.dimension() >= 2, "Mesh bisection is available in 2D and 3D");
    let ne = mesh.volume_elements().len();
    let nse = mesh.surface_elements().len();
    *info = BisectionInfo::default();
    let mut shortedges: HashMap<[PointIndex; 2], i32> = HashMap::new();
    for el in mesh.volume_elements() {
        if matches!(el.typ(), ElementType::Prism | ElementType::Prism12) {
            for j in 1..=3 {
                shortedges.insert(sorted2(el[j - 1], el[j + 2]), 1);
            }
        }
    }
    let mut edgenumber = EdgeNumbers::new();
    bt_sort_edges(mesh, idmaps, &mut edgenumber);
    for el in mesh.volume_elements() {
        match el.typ() {
            ElementType::Tet | ElementType::Tet10 => {
                let mut foundse = false;
                for j in 1..=3usize {
                    for k in j + 1..=4usize {
                        if shortedges.contains_key(&sorted2(el[j - 1], el[k - 1])) {
                            foundse = true;
                            let mut p3 = 1;
                            while p3 == j || p3 == k {
                                p3 += 1;
                            }
                            let mut p4 = 10 - j - k - p3;
                            let mut pi = [j, k, p3, p4];
                            let mut cnt = 0;
                            for _ in 1..=4 {
                                for m in 0..3 {
                                    if pi[m] > pi[m + 1] {
                                        pi.swap(m, m + 1);
                                        cnt += 1;
                                    }
                                }
                            }
                            if cnt % 2 == 1 {
                                std::mem::swap(&mut p3, &mut p4);
                            }
                            let hel = [el[j - 1], el[k - 1], el[p3 - 1], el[p4 - 1]];
                            let mut mp = bt_define_marked_prism(el.typ(), &hel, &edgenumber);
                            mp.matindex = el.index();
                            info.mprisms.push(mp);
                        }
                    }
                }
                if !foundse {
                    let mut mt = bt_define_marked_tet(el, &edgenumber);
                    mt.matindex = el.index();
                    info.mtets.push(mt);
                }
            }
            ElementType::Pyramid => {
                let mut mp = if shortedges.contains_key(&sorted2(el[0], el[1])) {
                    let hel = [el[1], el[2], el[3], el[0], el[4]];
                    bt_define_marked_prism(el.typ(), &hel, &edgenumber)
                } else {
                    bt_define_marked_prism(el.typ(), el.pnums(), &edgenumber)
                };
                mp.matindex = el.index();
                info.mprisms.push(mp);
            }
            ElementType::Prism | ElementType::Prism12 => {
                let mut mp = bt_define_marked_prism(el.typ(), el.pnums(), &edgenumber);
                mp.matindex = el.index();
                info.mprisms.push(mp);
            }
            _ => panic!("Bisect, element type not handled in switch, 4"),
        }
    }
    for el in mesh.surface_elements() {
        if matches!(el.typ(), ElementType::Trig | ElementType::Trig6) {
            info.mtris.push(bt_define_marked_tri(el, &edgenumber));
        } else {
            info.mquads.push(bt_define_marked_quad(el));
        }
        if mesh.dimension() == 3 {
            for m in idmaps {
                if let Some(mi) = bt_define_marked_id(el, &edgenumber, m) {
                    info.mids.push(mi);
                }
            }
        }
    }
    if mesh.dimension() == 2 {
        for seg in mesh.segments() {
            for m in idmaps {
                if seg[0].is_valid()
                    && seg[1].is_valid()
                    && idmap_get(m, seg[0]).is_valid()
                    && idmap_get(m, seg[1]).is_valid()
                {
                    let mut mi = MarkedIdentification { np: 2, order: 1, ..MarkedIdentification::default() };
                    mi.pnums[0] = seg[0];
                    mi.pnums[1] = seg[1];
                    mi.pnums[2] = idmap_get(m, seg[0]);
                    mi.pnums[3] = idmap_get(m, seg[1]);
                    let min1 = mi.pnums[0].min(mi.pnums[1]);
                    let min2 = mi.pnums[2].min(mi.pnums[3]);
                    if min1 > min2 {
                        continue;
                    }
                    info.mids.push(mi);
                }
            }
        }
    }
    mesh.mlparentelement = vec![ElementIndex::INVALID; ne];
    mesh.mlparentsurfaceelement = vec![SurfaceElementIndex::INVALID; nse];
}

/// Whitespace-separated tokens of a file, like `istream >> string`.
struct Tokens {
    s: Vec<u8>,
    pos: usize,
    ok: bool,
}

impl Tokens {
    fn new(s: Vec<u8>) -> Self {
        Self { s, pos: 0, ok: true }
    }
    fn next(&mut self) -> String {
        while self.pos < self.s.len() && self.s[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        if self.pos >= self.s.len() {
            self.ok = false;
            return String::new();
        }
        let start = self.pos;
        while self.pos < self.s.len() && !self.s[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        String::from_utf8_lossy(&self.s[start..self.pos]).into_owned()
    }
    fn double(&mut self) -> f64 {
        self.next().parse().unwrap_or(0.0)
    }
    fn ignore_line(&mut self) {
        while self.pos < self.s.len() && self.s[self.pos] != b'\n' {
            self.pos += 1;
        }
        if self.pos < self.s.len() {
            self.pos += 1;
        }
    }
    /// `ReadEnclString`: a string in `encl`, or a plain token.
    fn encl(&mut self, encl: u8) -> String {
        while self.pos < self.s.len() && matches!(self.s[self.pos], b' ' | b'\t' | b'\n') {
            self.pos += 1;
        }
        if self.pos < self.s.len() && self.s[self.pos] == encl {
            self.pos += 1;
            let start = self.pos;
            while self.pos < self.s.len() && self.s[self.pos] != encl {
                self.pos += 1;
            }
            let r = String::from_utf8_lossy(&self.s[start..self.pos]).into_owned();
            if self.pos < self.s.len() {
                self.pos += 1;
            } else {
                self.ok = false;
            }
            r
        } else {
            self.next()
        }
    }
}

fn is_int(st: &str) -> bool {
    st.bytes().all(|c| c.is_ascii_digit())
}

/// `Refinement::Bisect`: bisects the marked elements (by `opt`: the
/// refinement flags, a refinement file, or the mesh size), closes hanging
/// nodes, puts new points on the geometry, renumbers the new points by
/// identification classes and records the refinement hierarchy.
///
/// # Panics
///
/// For element types bisection does not handle, or a malformed refinement
/// file.
pub fn bisect(mesh: &mut Mesh, geo: &dyn RefinementGeometry, opt: &BisectionOptions, info: &mut BisectionInfo) {
    let ident = mesh.identifications();
    let mut idmaps: Vec<IdMap> = Vec::new();
    for i in 1..=ident.max_nr() {
        if ident.typ(i) == IdType::PERIODIC {
            idmaps.push(ident.map(i, mesh.points().len(), true));
        }
    }
    if mesh.level_nv.is_empty() {
        bisect_tets_copy_mesh(mesh, info, &idmaps);
        mesh.level_nv.push(mesh.compute_nvertices());
    }
    let np = mesh.compute_nvertices();
    mesh.set_np(np);

    if opt.refine_p {
        refine_p_orders(mesh);
        return;
    }

    let BisectionInfo { mtets, mprisms, mids, mtris, mquads } = info;
    let mut cutedges = CutEdges::new(10 + 9 * (mtets.len() + mprisms.len() + mtris.len() + mquads.len()));
    let first_newp = mesh.points().len();
    let mut noprojection = false;

    let marked = if let Some(fname) = &opt.refinementfilename {
        read_refinement_file(mesh, fname, mtets, mprisms, mids, mtris, mquads, &mut noprojection)
    } else if opt.usemarkedelements {
        let mut cntm = 0;
        if !mprisms.is_empty() {
            let (mut cnttet, mut cntprism) = (0, 0);
            for el in mesh.volume_elements() {
                if matches!(el.typ(), ElementType::Tet | ElementType::Tet10) {
                    mtets[cnttet].marked = (if opt.onlyonce { 3 } else { 1 }) * u8::from(el.refinement_flag());
                    if mtets[cnttet].marked != 0 {
                        cntm += 1;
                    }
                    cnttet += 1;
                } else {
                    cntprism += 1;
                    mprisms[cntprism - 1].marked = 2 * i32::from(el.refinement_flag());
                    if mprisms[cntprism - 1].marked != 0 {
                        cntm += 1;
                    }
                }
            }
        } else {
            for (i, t) in mtets.iter_mut().enumerate() {
                let flag = mesh.volume_elements()[i].refinement_flag();
                t.marked = (if opt.onlyonce { 1 } else { 3 }) * u8::from(flag);
                if t.marked != 0 {
                    cntm += 1;
                }
            }
        }
        let (mut cnttrig, mut cntquad) = (0, 0);
        for el in mesh.surface_elements() {
            if matches!(el.typ(), ElementType::Trig | ElementType::Trig6) {
                cnttrig += 1;
                mtris[cnttrig - 1].marked = if el.refinement_flag() {
                    if opt.onlyonce {
                        1
                    } else {
                        2
                    }
                } else {
                    0
                };
                if mtris[cnttrig - 1].marked != 0 {
                    cntm += 1;
                }
            } else {
                cntquad += 1;
                mquads[cntquad - 1].marked = if el.refinement_flag() { 4 - mesh.dimension() } else { 0 };
                if mquads[cntquad - 1].marked != 0 {
                    cntm += 1;
                }
            }
        }
        cntm > 0
    } else {
        bt_mark_tets(mtets, mprisms, mesh)
    };

    if marked {
        if opt.refine_p {
            for t in mtets.iter_mut() {
                t.incorder = t.marked != 0;
            }
            for t in mtets.iter_mut() {
                if t.incorder {
                    t.marked = 0;
                }
            }
            for p in mprisms.iter_mut() {
                p.incorder = p.marked != 0;
                if p.incorder {
                    p.marked = 0;
                }
            }
            for t in mtris.iter_mut() {
                t.incorder = t.marked != 0;
                if t.incorder {
                    t.marked = 0;
                }
            }
        }
        if opt.refine_hp {
            mark_hp_orders(mesh, np, mtets, mprisms, mtris);
        }

        loop {
            let nel = mtets.len();
            for ei in 0..nel {
                if mtets[ei].marked == 0 {
                    continue;
                }
                let oldtet = mtets[ei];
                let edge = sorted2(oldtet.pnums[oldtet.tetedge1 as usize], oldtet.pnums[oldtet.tetedge2 as usize]);
                let newp = match cutedges.get(&edge) {
                    Some(p) => p,
                    None => {
                        let npt = center2(&pt(mesh, edge[0]), &pt(mesh, edge[1]));
                        let p = mesh.add_point(npt);
                        cutedges.set(edge, p);
                        p
                    }
                };
                let (t1, t2) = bt_bisect_tet(&oldtet, newp);
                mtets[ei] = t1;
                mtets.push(t2);
                mesh.mlparentelement.push(ElementIndex::from_usize(ei));
            }
            let cut = |mesh: &mut Mesh, cutedges: &mut CutEdges, edge: [PointIndex; 2]| match cutedges.get(&edge) {
                Some(p) => p,
                None => {
                    let npt = center2(&pt(mesh, edge[0]), &pt(mesh, edge[1]));
                    let p = mesh.add_point(npt);
                    cutedges.set(edge, p);
                    p
                }
            };
            let npr = mprisms.len();
            for i in 0..npr {
                if mprisms[i].marked == 0 {
                    continue;
                }
                let old = mprisms[i];
                let mut pi1 = 0;
                if pi1 == old.markededge {
                    pi1 += 1;
                }
                let pi2 = 3 - pi1 - old.markededge;
                let (pi1, pi2) = (pi1 as usize, pi2 as usize);
                let newp1 = cut(mesh, &mut cutedges, sorted2(old.pnums[pi1], old.pnums[pi2]));
                let newp2 = cut(mesh, &mut cutedges, sorted2(old.pnums[pi1 + 3], old.pnums[pi2 + 3]));
                let (p1, p2) = bt_bisect_prism(&old, newp1, newp2);
                mprisms[i] = p1;
                mprisms.push(p2);
            }
            let nid = mids.len();
            for i in 0..nid {
                if mids[i].marked == 0 {
                    continue;
                }
                let old = mids[i];
                let (np_, me) = (old.np, old.markededge as usize);
                let mut edges = vec![
                    [old.pnums[me], old.pnums[(me + 1) % np_]],
                    [old.pnums[me + np_], old.pnums[(me + 1) % np_ + np_]],
                ];
                if np_ == 4 {
                    edges.push([old.pnums[(me + 2) % np_], old.pnums[(me + 3) % np_]]);
                    edges.push([old.pnums[(me + 2) % np_ + np_], old.pnums[(me + 3) % np_ + np_]]);
                }
                let newp: Vec<PointIndex> =
                    edges.iter().map(|e| cut(mesh, &mut cutedges, sorted2(e[0], e[1]))).collect();
                let (n1, n2) = bt_bisect_identification(&old, &newp);
                mids[i] = n1;
                mids.push(n2);
            }
            let hangingvol = mark_hanging_tets(mtets, &cutedges)
                | mark_hanging_prisms(mprisms, &cutedges)
                | mark_hanging_identifications(mids, &cutedges);

            let nsel = mtris.len();
            for i in 0..nsel {
                if mtris[i].marked == 0 {
                    continue;
                }
                let old = mtris[i];
                let me = old.markededge as usize;
                let oldpi1 = old.pnums[(me + 1) % 3];
                let oldpi2 = old.pnums[(me + 2) % 3];
                let edge = sorted2(oldpi1, oldpi2);
                let si = mesh.face_descriptor(old.surfid).expect("face descriptor").surfnr();
                let gi1 = old.pgeominfo[(me + 1) % 3];
                let gi2 = old.pgeominfo[(me + 2) % 3];
                let mut npgi = PointGeomInfo::default();
                let newp = if let Some(newp) = cutedges.get(&edge) {
                    npgi.u = 0.5 * (gi1.u + gi2.u);
                    npgi.v = 0.5 * (gi1.v + gi2.v);
                    let mut p = pt(mesh, newp);
                    geo.project_point_gi(si, &mut p, &mut npgi);
                    mesh.points_mut()[newp.idx().expect("valid point")].set_point(p);
                    newp
                } else {
                    let npt = center2(&pt(mesh, edge[0]), &pt(mesh, edge[1]));
                    let newp = mesh.add_point(npt);
                    cutedges.set(edge, newp);
                    let (p, gi) = geo.point_between(&pt(mesh, oldpi1), &pt(mesh, oldpi2), 0.5, si, &gi1, &gi2);
                    // upstream's newgi starts as a fresh PointGeomInfo
                    npgi = gi;
                    mesh.points_mut()[newp.idx().expect("valid point")].set_point(p);
                    newp
                };
                let (t1, t2) = bt_bisect_tri(&old, newp, npgi);
                mtris[i] = t1;
                mtris.push(t2);
                mesh.mlparentsurfaceelement.push(SurfaceElementIndex::from_usize(i));
            }
            let nquad = mquads.len();
            for i in 0..nquad {
                if mquads[i].marked == 0 {
                    continue;
                }
                let old = mquads[i];
                let (a, b, c, d) = if old.markededge == 0 || old.markededge == 2 { (0, 1, 2, 3) } else { (0, 2, 1, 3) };
                let (pgi11, pgi12, pgi21, pgi22) =
                    (old.pgeominfo[a], old.pgeominfo[b], old.pgeominfo[c], old.pgeominfo[d]);
                let edge1 = sorted2(old.pnums[a], old.pnums[b]);
                let edge2 = sorted2(old.pnums[c], old.pnums[d]);
                let newp1 = cut(mesh, &mut cutedges, edge1);
                let newp2 = cut(mesh, &mut cutedges, edge2);
                let si = mesh.face_descriptor(old.surfid).expect("face descriptor").surfnr();
                let (p1, npgi1) = geo.point_between(&pt(mesh, edge1[0]), &pt(mesh, edge1[1]), 0.5, si, &pgi11, &pgi12);
                mesh.points_mut()[newp1.idx().expect("valid point")].set_point(p1);
                let (p2, npgi2) = geo.point_between(&pt(mesh, edge2[0]), &pt(mesh, edge2[1]), 0.5, si, &pgi21, &pgi22);
                mesh.points_mut()[newp2.idx().expect("valid point")].set_point(p2);
                let (q1, q2) = bt_bisect_quad(&old, newp1, npgi1, newp2, npgi2);
                mquads[i] = q1;
                mquads.push(q2);
            }
            let hangingsurf = mark_hanging_tris(mtris, &cutedges) | mark_hanging_quads(mquads, &cutedges);
            let mut hangingedge =
                if mesh.dimension() == 3 { false } else { mark_hanging_identifications(mids, &cutedges) };

            let nseg = mesh.segments().len();
            for i in 0..nseg {
                let seg = mesh.segments()[i];
                let edge = sorted2(seg[0], seg[1]);
                let Some(newpi) = cutedges.get(&edge) else { continue };
                hangingedge = true;
                let mut nseg1 = seg;
                let mut nseg2 = seg;
                nseg1[1] = newpi;
                nseg2[0] = newpi;
                let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
                let (s1, s2, edgenr) = (ed.surfnr(0), ed.surfnr(1), ed.edgenr());
                let (p, newepgi): (Point3, EdgePointGeomInfo) = geo.point_between_edge(
                    &pt(mesh, seg[0]),
                    &pt(mesh, seg[1]),
                    0.5,
                    s1,
                    s2,
                    edgenr,
                    seg.epgeominfo(0),
                    seg.epgeominfo(1),
                );
                mesh.points_mut()[newpi.idx().expect("valid point")].set_point(p);
                *nseg1.epgeominfo_mut(1) = newepgi;
                *nseg2.epgeominfo_mut(0) = newepgi;
                *mesh.segment_mut(SegmentIndex::from_usize(i)).expect("segment") = nseg1;
                mesh.add_segment(nseg2);
            }
            if !(hangingvol || hangingsurf || hangingedge) {
                break;
            }
        }
    }

    if first_newp < mesh.points().len() {
        renumber_new_points(mesh, first_newp, &mut cutedges, mtets, mprisms, mids, mtris, mquads);
    }

    if opt.refine_hp {
        let mut v_order = vec![0i32; mesh.points().len()];
        let vi = |p: PointIndex| p.idx().expect("valid point");
        if mesh.dimension() == 3 {
            for t in mtets.iter_mut() {
                if t.incorder {
                    t.order = (t.order + 1) & 63;
                }
            }
            for t in mtets.iter() {
                for &p in &t.pnums {
                    v_order[vi(p)] = v_order[vi(p)].max(i32::from(t.order));
                }
            }
            for t in mtets.iter_mut() {
                for j in 0..4 {
                    if i32::from(t.order) < v_order[vi(t.pnums[j])] - 1 {
                        t.order = ((v_order[vi(t.pnums[j])] - 1) & 63) as u8;
                    }
                }
            }
        } else {
            for t in mtris.iter_mut() {
                if t.incorder {
                    t.order = (t.order + 1) & 63;
                }
            }
            for t in mtris.iter() {
                for &p in &t.pnums {
                    v_order[vi(p)] = v_order[vi(p)].max(i32::from(t.order));
                }
            }
            for t in mtris.iter_mut() {
                for j in 0..3 {
                    if i32::from(t.order) < v_order[vi(t.pnums[j])] - 1 {
                        t.order = ((v_order[vi(t.pnums[j])] - 1) & 63) as u8;
                    }
                }
            }
        }
    }

    // the elements back into the mesh
    mesh.clear_volume_elements();
    for _ in 0..mtets.len() {
        mesh.push_volume_element_raw(Element::new(ElementType::Tet).unwrap_or_else(|_| unreachable!()));
    }
    let have_orders = mtets.iter().any(|t| t.order != 1);
    if have_orders {
        mesh.allocate_hp_info_volume();
    }
    for (i, tet) in mtets.iter().enumerate() {
        let mut el = Element::tet(tet.pnums);
        el.set_index(tet.matindex);
        el.set_newest_vertex(tet.newest_vertex);
        let ei = ElementIndex::from_usize(i);
        mesh.set_volume_element(ei, el);
        if have_orders {
            let o = i32::from(tet.order);
            mesh.set_order_volume(ei, o, o, o);
        }
    }
    for mp in mprisms.iter() {
        let p = mp.pnums;
        let (deg1, deg2, deg3) = (p[0] == p[3], p[1] == p[4], p[2] == p[5]);
        let mut map: &[usize] = &[];
        if deg1 {
            map = &[3, 2, 5, 6, 1];
        }
        if deg2 {
            map = &[1, 3, 6, 4, 2];
        }
        if deg3 {
            map = &[2, 1, 4, 5, 3];
        }
        let mut el = match u8::from(deg1) + u8::from(deg2) + u8::from(deg3) {
            1 => {
                let mut el = Element::new(ElementType::Pyramid).unwrap_or_else(|_| unreachable!());
                for j in 0..5 {
                    el[j] = p[map[j] - 1];
                }
                el
            }
            2 => {
                let map: [usize; 4] = if !deg1 {
                    [1, 2, 3, 4]
                } else if !deg2 {
                    [2, 3, 1, 5]
                } else {
                    [3, 1, 2, 6]
                };
                Element::tet([p[map[0] - 1], p[map[1] - 1], p[map[2] - 1], p[map[3] - 1]])
            }
            _ => {
                let mut el = Element::new(ElementType::Prism).unwrap_or_else(|_| unreachable!());
                for j in 0..6 {
                    el[j] = p[j];
                }
                el
            }
        };
        el.set_index(mp.matindex);
        mesh.add_volume_element(el);
    }
    mesh.clear_surface_elements();
    for _ in 0..mtris.len() {
        mesh.push_surface_element_raw(Element2d::default());
    }
    let have_surf_orders = mtris.iter().any(|t| t.order != 1);
    if have_surf_orders {
        mesh.allocate_hp_info_surface();
    }
    for (i, trig) in mtris.iter().enumerate() {
        let mut el = Element2d::trig(trig.pnums);
        el.set_index(trig.surfid);
        el.geominfo_mut()[..3].copy_from_slice(&trig.pgeominfo);
        el.set_newest_vertex(trig.newest_vertex);
        let sei = SurfaceElementIndex::from_usize(i);
        mesh.set_surface_element(sei, el);
        if have_surf_orders {
            let o = i32::from(trig.order);
            mesh.set_order_surface(sei, o, o);
        }
    }
    mesh.rebuild_surface_element_lists();
    for i in 0..mesh.surface_elements().len() {
        let el = mesh.surface_elements()[i];
        let surfnr = mesh.face_descriptor(el.index()).expect("face descriptor").surfnr();
        let mut gis: Vec<PointGeomInfo> = el.geominfo().to_vec();
        let mut changed = false;
        for j in 0..el.np() {
            let p = pt(mesh, el[j]);
            changed |= geo.bisect_update_geom_info(surfnr, &p, &mut gis[j]);
        }
        if changed {
            let e = mesh.surface_element_mut(SurfaceElementIndex::from_usize(i)).expect("surface element");
            e.geominfo_mut().copy_from_slice(&gis);
        }
    }
    for q in mquads.iter() {
        let mut el = Element2d::new(ElementType::Quad).unwrap_or_else(|_| unreachable!());
        el.set_index(q.surfid);
        for j in 0..4 {
            el[j] = q.pnums[j];
        }
        let (a, b) = (el[2], el[3]);
        el[2] = b;
        el[3] = a;
        mesh.add_surface_element(el);
    }

    let np = mesh.points().len();
    mesh.mlbetweennodes.resize(np, [PointIndex::INVALID; 2]);
    if mesh.level_nv.len() <= 1 {
        mesh.mlbetweennodes.fill([PointIndex::INVALID; 2]);
    }
    mesh.level_nv.push(np);
    let mut isnewpoint = vec![false; np];
    for (edge, newpi) in cutedges.iter() {
        let k = newpi.idx().expect("valid point");
        isnewpoint[k] = true;
        mesh.mlbetweennodes[k] = edge;
    }
    mesh.rebuild_surface_element_lists();

    for i in 1..=mesh.identifications().max_nr() {
        let mut identmap = mesh.identifications().map(i, np, false);
        let mut added = true;
        while added {
            added = false;
            for (i2, newpi) in cutedges.iter() {
                if idmap_get(&identmap, newpi).is_valid() {
                    continue;
                }
                let oi = [idmap_get(&identmap, i2[0]), idmap_get(&identmap, i2[1])];
                if !oi[0].is_valid() || !oi[1].is_valid() {
                    continue;
                }
                if let Some(onewpi) = cutedges.get(&sorted2(oi[0], oi[1])) {
                    mesh.identifications_mut().add(newpi, onewpi, i);
                    identmap[newpi.idx().expect("valid point")] = onewpi;
                    added = true;
                }
            }
        }
    }

    if noprojection {
        for k in 0..np {
            let [a, b] = mesh.mlbetweennodes[k];
            if isnewpoint[k] && a.is_valid() {
                let c = center2(&pt(mesh, a), &pt(mesh, b));
                mesh.points_mut()[k].set_point(c);
            }
        }
    }

    mesh.update_topology();
    mesh.calc_surfaces_of_node();
}

/// The `refine_p` branch of `Bisect`: raises the order of flagged
/// elements, smoothed over points.
fn refine_p_orders(mesh: &mut Mesh) {
    let nse = mesh.surface_elements().len();
    for i in 0..mesh.volume_elements().len() {
        let el = mesh.volume_elements()[i];
        if el.refinement_flag() {
            let ei = ElementIndex::from_usize(i);
            let h = mesh.hp_info_volume(ei);
            let (ox, oy, oz) = (i32::from(h.orderx), i32::from(h.ordery), i32::from(h.orderz));
            mesh.set_order_volume(ei, ox + 1, oy + 1, oz + 1);
            if el.flags.strongrefflag {
                mesh.set_order_volume(ei, ox + 2, oy + 2, oz + 2);
            }
        }
    }
    for i in 0..nse {
        let el = mesh.surface_elements()[i];
        if el.refinement_flag() {
            let sei = SurfaceElementIndex::from_usize(i);
            let h = mesh.hp_info_surface(sei);
            let (ox, oy) = (i32::from(h.orderx), i32::from(h.ordery));
            mesh.set_order_surface(sei, ox + 1, oy + 1);
            if el.flags.strongrefflag {
                mesh.set_order_surface(sei, ox + 2, oy + 2);
            }
        }
    }
    let mut v_order = vec![0i32; mesh.points().len()];
    let vorder = |mesh: &Mesh, i: usize, vol: bool| {
        if vol {
            i32::from(mesh.hp_info_volume(ElementIndex::from_usize(i)).orderx)
        } else {
            i32::from(mesh.hp_info_surface(SurfaceElementIndex::from_usize(i)).orderx)
        }
    };
    for i in 0..mesh.volume_elements().len() {
        let o = vorder(mesh, i, true);
        for &p in mesh.volume_elements()[i].pnums() {
            let k = p.idx().expect("valid point");
            v_order[k] = v_order[k].max(o);
        }
    }
    for i in 0..nse {
        let o = vorder(mesh, i, false);
        for &p in mesh.surface_elements()[i].pnums() {
            let k = p.idx().expect("valid point");
            v_order[k] = v_order[k].max(o);
        }
    }
    for i in 0..mesh.volume_elements().len() {
        for j in 0..mesh.volume_elements()[i].np() {
            let k = mesh.volume_elements()[i][j].idx().expect("valid point");
            if vorder(mesh, i, true) < v_order[k] - 1 {
                let o = v_order[k] - 1;
                mesh.set_order_volume(ElementIndex::from_usize(i), o, o, o);
            }
        }
    }
    for i in 0..nse {
        for j in 0..mesh.surface_elements()[i].np() {
            let k = mesh.surface_elements()[i][j].idx().expect("valid point");
            if vorder(mesh, i, false) < v_order[k] - 1 {
                let o = v_order[k] - 1;
                mesh.set_order_surface(SurfaceElementIndex::from_usize(i), o, o);
            }
        }
    }
}

/// The `refine_hp` marking of `Bisect`: marked elements away from
/// singular points get a higher order instead of bisection.
fn mark_hp_orders(
    mesh: &Mesh,
    np: usize,
    mtets: &mut [MarkedTet],
    mprisms: &mut [MarkedPrism],
    mtris: &mut [MarkedTri],
) {
    let mut singv = vec![false; np];
    let k = |p: PointIndex| p.idx().expect("valid point");
    if mesh.dimension() == 3 {
        for seg in mesh.segments() {
            singv[k(seg[0])] = true;
            singv[k(seg[1])] = true;
        }
    } else {
        let mut bndind = vec![0i32; np];
        for seg in mesh.segments() {
            let ednr = mesh.edge_descriptor(seg.index()).expect("edge descriptor").edgenr();
            for pi in [seg[0], seg[1]] {
                if bndind[k(pi)] == 0 {
                    bndind[k(pi)] = ednr;
                } else if bndind[k(pi)] != ednr {
                    singv[k(pi)] = true;
                }
            }
        }
    }
    let sing = |p: &[PointIndex]| p.iter().any(|&pi| singv.get(k(pi)).copied().unwrap_or(false));
    for t in mtets.iter_mut() {
        t.incorder = t.marked != 0 && !sing(&t.pnums);
        if t.incorder {
            t.marked = 0;
        }
    }
    for p in mprisms.iter_mut() {
        p.incorder = p.marked != 0 && !sing(&p.pnums);
        if p.incorder {
            p.marked = 0;
        }
    }
    for t in mtris.iter_mut() {
        t.incorder = t.marked != 0 && !sing(&t.pnums);
        if t.incorder {
            t.marked = 0;
        }
    }
}

/// Renumbers the new points by (layer class, periodic class, number), the
/// classes of a new point being those of its parents
/// (`IdentificationRepresentatives`), so that identified refinements get
/// consistent numbers.
#[allow(clippy::too_many_arguments)]
fn renumber_new_points(
    mesh: &mut Mesh,
    first_newp: usize,
    cutedges: &mut CutEdges,
    mtets: &mut [MarkedTet],
    mprisms: &mut [MarkedPrism],
    mids: &mut [MarkedIdentification],
    mtris: &mut [MarkedTri],
    mquads: &mut [MarkedQuad],
) {
    let np = mesh.points().len();
    let mut parents = vec![[PointIndex::INVALID; 2]; np];
    for (edge, newpi) in cutedges.iter() {
        parents[newpi.idx().expect("valid point")] = edge;
    }
    let classes = |layers: bool| {
        let rep = identification_representatives(mesh, layers);
        let mut cls: Vec<usize> = rep.iter().map(|r| r.idx().expect("valid point")).collect();
        let mut newcls: HashMap<(usize, usize), usize> = HashMap::new();
        for pi in first_newp..np {
            let [a, b] = parents[pi];
            let (c0, c1) = (cls[a.idx().expect("parent")], cls[b.idx().expect("parent")]);
            let key = (c0.min(c1), c0.max(c1));
            let n = newcls.len();
            cls[pi] = *newcls.entry(key).or_insert(np + n);
        }
        cls
    };
    let cls = classes(false);
    let clsc = classes(true);
    let mut order: Vec<usize> = (first_newp..np).collect();
    order.sort_by_key(|&a| (clsc[a], cls[a], a));
    let mut op2np: Vec<PointIndex> = (0..np).map(PointIndex::from_usize).collect();
    for (i, &o) in order.iter().enumerate() {
        op2np[o] = PointIndex::from_usize(first_newp + i);
    }
    let hpoints: Vec<_> = order.iter().map(|&o| mesh.points()[o]).collect();
    for (i, p) in hpoints.into_iter().enumerate() {
        mesh.points_mut()[first_newp + i] = p;
    }
    let map = |p: &mut PointIndex| *p = op2np[p.idx().expect("valid point")];
    for t in mtets.iter_mut() {
        t.pnums.iter_mut().for_each(map);
    }
    for p in mprisms.iter_mut() {
        p.pnums.iter_mut().for_each(map);
    }
    for m in mids.iter_mut() {
        let n = 2 * m.np;
        m.pnums[..n].iter_mut().for_each(map);
    }
    for t in mtris.iter_mut() {
        t.pnums.iter_mut().for_each(map);
    }
    for q in mquads.iter_mut() {
        q.pnums.iter_mut().for_each(map);
    }
    for i in 0..mesh.segments().len() {
        let seg = mesh.segment_mut(SegmentIndex::from_usize(i)).expect("segment");
        for j in 0..seg.np() {
            let p = seg[j];
            seg[j] = op2np[p.idx().expect("valid point")];
        }
    }
    let cut: Vec<([PointIndex; 2], PointIndex)> = cutedges.iter().collect();
    cutedges.clear();
    for (edge, newpi) in cut {
        let (a, b) = (op2np[edge[0].idx().expect("p")], op2np[edge[1].idx().expect("p")]);
        cutedges.set(sorted2(a, b), op2np[newpi.idx().expect("p")]);
    }
}

/// `Mesh::IdentificationRepresentatives`: the smallest point of each class
/// of periodic (with `layers` also close surface, close edge and offset)
/// identifications.
pub fn identification_representatives(mesh: &Mesh, layers: bool) -> Vec<PointIndex> {
    let np = mesh.points().len();
    let mut rep: Vec<usize> = (0..np).collect();
    fn find(rep: &mut [usize], mut pi: usize) -> usize {
        while rep[pi] != pi {
            rep[pi] = rep[rep[pi]];
            pi = rep[pi];
        }
        pi
    }
    let idents = mesh.identifications();
    for (pair, nr) in idents.pair_numbers() {
        let t = idents.typ(nr);
        if t == IdType::PERIODIC
            || (layers && (t == IdType::CLOSESURFACES || t == IdType::CLOSEEDGES || t == IdType::OFFSET_POINT))
        {
            let (Some(a), Some(b)) = (pair[0].idx(), pair[1].idx()) else { continue };
            let r0 = find(&mut rep, a);
            let r1 = find(&mut rep, b);
            if r0 < r1 {
                rep[r1] = r0;
            }
            if r1 < r0 {
                rep[r0] = r1;
            }
        }
    }
    (0..np).map(|pi| PointIndex::from_usize(find(&mut rep, pi))).collect()
}

/// Reads the elements to refine from a `refinementinfo` file (or the old
/// format: one 0/1 per tet).
#[allow(clippy::too_many_arguments)]
fn read_refinement_file(
    mesh: &Mesh,
    fname: &str,
    mtets: &mut [MarkedTet],
    mprisms: &mut [MarkedPrism],
    mids: &mut [MarkedIdentification],
    mtris: &mut [MarkedTri],
    mquads: &mut [MarkedQuad],
    noprojection: &mut bool,
) -> bool {
    let bytes = std::fs::read(fname).unwrap_or_default();
    let mut inf = Tokens::new(bytes.clone());
    let mut marked = false;
    let mut st = inf.next();
    if st == "refinementinfo" {
        mtets.iter_mut().for_each(|t| t.marked = 0);
        mprisms.iter_mut().for_each(|t| t.marked = 0);
        mtris.iter_mut().for_each(|t| t.marked = 0);
        mquads.iter_mut().for_each(|t| t.marked = 0);
        // upstream clears as many identifications as there are prisms
        for i in 0..mprisms.len() {
            if let Some(m) = mids.get_mut(i) {
                m.marked = 0;
            }
        }
        st = inf.next();
        while inf.ok {
            if st.starts_with('#') {
                inf.ignore_line();
                st = inf.next();
            } else if st == "markedelementsfile" {
                inf.next();
                inf.encl(b'"');
                st = inf.next();
            } else if st == "noprojection" {
                *noprojection = true;
                st = inf.next();
            } else if st == "refine" {
                st = inf.next();
                if st == "elements" {
                    st = inf.next();
                    while inf.ok && is_int(&st) {
                        let k: usize = st.parse().unwrap_or(0);
                        if let Some(t) = k.checked_sub(1).and_then(|k| mtets.get_mut(k)) {
                            t.marked = 3;
                        }
                        marked = true;
                        st = inf.next();
                    }
                } else if st == "orthobrick" {
                    let bounds: [f64; 6] = std::array::from_fn(|_| inf.double());
                    let mut cnt = 0;
                    for (i, el) in mesh.volume_elements().iter().enumerate() {
                        let mut center = [0.0f64; 3];
                        for &p in el.pnums() {
                            let q = pt(mesh, p);
                            for l in 0..3 {
                                center[l] += q[l];
                            }
                        }
                        for c in &mut center {
                            *c *= 1.0 / el.np() as f64;
                        }
                        if (0..3).all(|l| bounds[l] <= center[l] && center[l] <= bounds[l + 3]) {
                            mtets[i].marked = 3;
                            cnt += 1;
                        }
                    }
                    if cnt > 0 {
                        marked = true;
                    }
                    st = inf.next();
                } else {
                    panic!("something wrong with refinementinfo file");
                }
            } else {
                // upstream loops forever on unknown keywords
                break;
            }
        }
    } else {
        let mut chars = bytes.iter().filter(|c| !c.is_ascii_whitespace());
        for t in mtets.iter_mut() {
            let ch = *chars.next().expect("something wrong with refinementinfo file (old format)");
            t.marked = u8::from(ch == b'1');
        }
        marked = true;
    }
    marked
}
