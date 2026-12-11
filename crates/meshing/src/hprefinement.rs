//! hp refinement (`hprefinement.cpp`, `classifyhpel.hpp`): elements at
//! singular points, edges and faces are split geometrically towards the
//! singularity, level by level, by the rules of [`crate::hpref_tables`].
//!
//! Upstream keeps the coarse mesh and the hp elements in the mesh; here
//! [`hp_refinement`] returns them. Where upstream reads uninitialized
//! point numbers (pyramid classification beyond its five points, the
//! unused slots of refined dummies), they are invalid here and count as
//! not singular.

use std::collections::HashMap;

use netgen_gprim::{Point3, Vec3};
use netgen_mesh::element::{Element, Element2d, ElementType, Segment};
use netgen_mesh::index::{
    EdgeRegionIndex, ElementIndex, FaceRegionIndex, PointIndex, SurfaceElementIndex, VolumeRegionIndex,
};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::{Mesh, MeshPoint};

use crate::curvedelems::build_curved_elements;
use crate::geometry::RefinementGeometry;
use crate::hpref_tables::*;

/// How elements are split (`SplittingType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplittingType {
    /// Towards the singularities (`SPLIT_HP`).
    Hp,
    /// Alfeld splits of all tets / 2D trigs (`SPLIT_ALFELD`).
    Alfeld,
    /// Powell splits of 2D trigs (`SPLIT_POWELL`).
    Powell,
}

/// An element of the hp refinement (`HPRefElement`).
#[derive(Clone, Copy, Debug)]
pub struct HpRefElement {
    /// The hp element type.
    pub typ: HpType,
    /// The points.
    pub pnums: [PointIndex; 8],
    /// The points' coordinates in the coarse element.
    pub param: [[f64; 3]; 8],
    /// The region (1-based, of the element's dimension).
    pub index: i32,
    /// The geometry edge of a segment.
    pub edgenr: i32,
    /// Refinement level.
    pub levelx: i32,
    /// Refinement level.
    pub levely: i32,
    /// Refinement level.
    pub levelz: i32,
    /// Number of points.
    pub np: usize,
    /// The coarse element it came from (0-based, of its dimension).
    pub coarse_elnr: usize,
    /// Domain left of a segment.
    pub domin: i32,
    /// Domain right of a segment.
    pub domout: i32,
    /// Singularity left of a segment.
    pub singedge_left: f64,
    /// Singularity right of a segment.
    pub singedge_right: f64,
}

impl Default for HpRefElement {
    /// `Reset`
    fn default() -> Self {
        Self {
            typ: HP_NONE,
            pnums: [PointIndex::INVALID; 8],
            param: [[0.0; 3]; 8],
            index: 0,
            edgenr: 0,
            levelx: 0,
            levely: 0,
            levelz: 0,
            np: 8,
            coarse_elnr: 0,
            domin: -1,
            domout: -1,
            singedge_left: 0.0,
            singedge_right: 0.0,
        }
    }
}

/// `MeshTopology::GetVertices`: the reference coordinates of the vertices.
pub(crate) fn ref_vertices(t: ElementType) -> &'static [[f64; 3]] {
    use ElementType::*;
    match t {
        Segment | Segment3 => &[[1., 0., 0.], [0., 0., 0.]],
        Trig | Trig6 => &[[1., 0., 0.], [0., 1., 0.], [0., 0., 0.]],
        Quad | Quad6 | Quad8 => &[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]],
        Tet | Tet10 => &[[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 0., 0.]],
        Pyramid | Pyramid13 => &[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1. - 1e-7]],
        Prism | Prism12 | Prism15 => {
            &[[1., 0., 0.], [0., 1., 0.], [0., 0., 0.], [1., 0., 1.], [0., 1., 1.], [0., 0., 1.]]
        }
        Hex | Hex20 => &[
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 0., 1.],
            [1., 1., 1.],
            [0., 1., 1.],
        ],
        Hex7 => &[],
    }
}

impl HpRefElement {
    fn from_points(t: ElementType, pnums: &[PointIndex], index: i32) -> Self {
        let mut el = Self { index, np: t.nv(), ..Self::default() };
        for (i, &p) in pnums.iter().take(el.np).enumerate() {
            el.pnums[i] = p;
        }
        for (i, v) in ref_vertices(t).iter().take(el.np).enumerate() {
            el.param[i] = *v;
        }
        el
    }

    /// `PNumMod`: 1-based, cyclic.
    fn pnum_mod(&self, i: usize) -> PointIndex {
        self.pnums[(i - 1) % self.np]
    }

    /// `PNum`: 1-based.
    fn pnum(&self, i: i32) -> PointIndex {
        self.pnums[(i - 1) as usize]
    }
}

fn geom_np(geom: HpType) -> Option<usize> {
    Some(match geom {
        HP_SEGM => 2,
        HP_TRIG => 3,
        HP_QUAD => 4,
        HP_TET => 4,
        HP_PYRAMID => 5,
        HP_PRISM => 6,
        HP_HEX => 8,
        HP_HEX7 => 7,
        _ => return None,
    })
}

fn is_plain(t: HpType) -> bool {
    matches!(t, HP_SEGM | HP_TRIG | HP_QUAD | HP_TET | HP_PRISM | HP_HEX | HP_HEX7 | HP_PYRAMID)
}

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("valid point")
}

fn sort2(a: PointIndex, b: PointIndex) -> (PointIndex, PointIndex) {
    if a <= b {
        (a, b)
    } else {
        (b, a)
    }
}

fn sort3(mut a: [PointIndex; 3]) -> [PointIndex; 3] {
    a.sort();
    a
}

/// The three smallest of four points, sorted (`PointIndices<4>::Sort`, the
/// first three).
fn sort4_3(mut a: [PointIndex; 4]) -> [PointIndex; 3] {
    a.sort();
    [a[0], a[1], a[2]]
}

/// `InitHPElements`
fn init_hp_elements(mesh: &Mesh) -> Vec<HpRefElement> {
    let mut elements = Vec::new();
    for (i, el) in mesh.volume_elements().iter().enumerate() {
        let mut hpel = HpRefElement::from_points(el.typ(), el.pnums(), el.index().nr1());
        hpel.coarse_elnr = i;
        hpel.typ = match el.typ() {
            ElementType::Prism => HP_PRISM,
            ElementType::Hex => HP_HEX,
            ElementType::Tet => HP_TET,
            ElementType::Pyramid => HP_PYRAMID,
            t => panic!("HPRefElement: illegal elementtype (1) {t:?}"),
        };
        elements.push(hpel);
    }
    for (i, el) in mesh.surface_elements().iter().enumerate() {
        let mut hpel = HpRefElement::from_points(el.typ(), el.pnums(), el.index().nr1());
        hpel.coarse_elnr = i;
        hpel.typ = match el.typ() {
            ElementType::Trig => HP_TRIG,
            ElementType::Quad => HP_QUAD,
            t => panic!("HPRefElement: illegal elementtype (1b) {t:?}"),
        };
        elements.push(hpel);
    }
    for (i, seg) in mesh.segments().iter().enumerate() {
        let mut hpel = HpRefElement::from_points(ElementType::Segment, &[seg[0], seg[1]], seg.index().nr1());
        if mesh.has_edge_descriptor(seg) {
            let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
            hpel.domin = ed.domain_in();
            hpel.domout = ed.domain_out();
            hpel.singedge_left = ed.sing_edge_left();
            hpel.singedge_right = ed.sing_edge_right();
            hpel.edgenr = ed.edgenr();
        } else {
            hpel.edgenr = -1;
        }
        hpel.coarse_elnr = i;
        hpel.typ = HP_SEGM;
        elements.push(hpel);
    }
    elements
}

/// `DoRefinement`: splits every element by its rule.
fn do_refinement(mesh: &mut Mesh, elements: &mut Vec<HpRefElement>, fac1: f64) {
    let mut newpts: HashMap<(PointIndex, PointIndex), PointIndex> = HashMap::new();
    let mut newfacepts: HashMap<[PointIndex; 3], PointIndex> = HashMap::new();
    let fac2 = 0.001f64.max((1.0f64 / 3.0).min(fac1));
    let pt = |mesh: &Mesh, pi: PointIndex| *mesh.points()[pidx(pi)].point();
    let oldelsize = elements.len();
    let edge_key = |el: &HpRefElement, a: i32, b: i32| {
        let i2 = (el.pnums[(a - 1) as usize], el.pnums[(b - 1) as usize]);
        if fac1 == 0.5 {
            sort2(i2.0, i2.1)
        } else {
            i2
        }
    };
    let face_key = |el: &HpRefElement, f: &[i32; 4]| {
        let mut i3 = [el.pnum(f[0]), el.pnum(f[1]), el.pnum(f[2])];
        if i3[1] > i3[2] {
            i3.swap(1, 2);
        }
        i3
    };
    for el in elements.iter().take(oldelsize) {
        let Some(hprs) = get_hpref_struct(el.typ) else { continue };
        let mut j = 0;
        while hprs.splitedges[j][0] != 0 {
            let i2 = edge_key(el, hprs.splitedges[j][0], hprs.splitedges[j][1]);
            if let std::collections::hash_map::Entry::Vacant(e) = newpts.entry(i2) {
                let (a, b) = (pt(mesh, i2.0), pt(mesh, i2.1));
                let mut np = Point3::default();
                for l in 0..3 {
                    np[l] = (1.0 - fac1) * a[l] + fac1 * b[l];
                }
                e.insert(mesh.add_point(np));
            }
            j += 1;
        }
        if let Some(sf) = hprs.splitfaces {
            let mut j = 0;
            while sf[j][0] != 0 {
                let i3 = face_key(el, &sf[j]);
                if let std::collections::hash_map::Entry::Vacant(e) = newfacepts.entry(i3) {
                    let (p1, p2, p3) = (pt(mesh, i3[0]), pt(mesh, i3[1]), pt(mesh, i3[2]));
                    let mut np = Point3::default();
                    for l in 0..3 {
                        np[l] = (1.0 - 2.0 * fac2) * p1[l] + fac2 * p2[l] + fac2 * p3[l];
                    }
                    e.insert(mesh.add_point(np));
                }
                j += 1;
            }
        }
    }

    for i in 0..oldelsize {
        let el = elements[i];
        let Some(hprs) = get_hpref_struct(el.typ) else { continue };
        let newlevel = el.levelx;
        let oldnp = geom_np(hprs.geom).unwrap_or_else(|| panic!("HPRefElement: illegal type (3) {}", hprs.geom));
        let mut newpnums = [PointIndex::INVALID; 64];
        let mut newparam = [[0.0f64; 3]; 64];
        newpnums[..oldnp].copy_from_slice(&el.pnums[..oldnp]);
        newparam[..oldnp].copy_from_slice(&el.param[..oldnp]);
        let mut j = 0;
        while hprs.splitedges[j][0] != 0 {
            let [a, b, n] = hprs.splitedges[j];
            let i2 = edge_key(&el, a, b);
            let npi = newpts[&i2];
            newpnums[(n - 1) as usize] = npi;
            for l in 0..3 {
                newparam[(n - 1) as usize][l] =
                    (1.0 - fac1) * el.param[(a - 1) as usize][l] + fac1 * el.param[(b - 1) as usize][l];
            }
            j += 1;
        }
        if let Some(sf) = hprs.splitfaces {
            let mut j = 0;
            while sf[j][0] != 0 {
                let i3 = face_key(&el, &sf[j]);
                let npi = newfacepts[&i3];
                let [a, b, c, n] = sf[j];
                newpnums[(n - 1) as usize] = npi;
                for l in 0..3 {
                    newparam[(n - 1) as usize][l] = (1.0 - 2.0 * fac2) * el.param[(a - 1) as usize][l]
                        + fac2 * el.param[(b - 1) as usize][l]
                        + fac2 * el.param[(c - 1) as usize][l];
                }
                j += 1;
            }
        }
        if let Some(se) = hprs.splitelements {
            let mut j = 0;
            while se[j][0] != 0 {
                let [a, b, c, d, n] = se[j];
                let p = |k: i32| *mesh.points()[pidx(el.pnum(k))].point();
                let (pa, pb, pc, pd) = (p(a), p(b), p(c), p(d));
                let mut np = Point3::default();
                for l in 0..3 {
                    np[l] = (1.0 - 3.0 * fac1) * pa[l] + fac1 * pb[l] + fac1 * pc[l] + fac1 * pd[l];
                }
                let npi = mesh.add_point(np);
                newpnums[(n - 1) as usize] = npi;
                for l in 0..3 {
                    let pr = |k: i32| el.param[(k - 1) as usize][l];
                    newparam[(n - 1) as usize][l] =
                        (1.0 - 3.0 * fac1) * pr(a) + fac1 * pr(b) + fac1 * pr(c) + fac1 * pr(d);
                }
                j += 1;
            }
        }
        let mut j = 0;
        while hprs.neweltypes[j] != HP_NONE {
            let hprsnew = get_hpref_struct(hprs.neweltypes[j]).expect("refinement rule of a new element");
            let mut newel = el;
            newel.typ = hprs.neweltypes[j];
            let lev = if is_plain(newel.typ) { newlevel } else { newlevel + 1 };
            newel.levelx = lev;
            newel.levely = lev;
            newel.levelz = lev;
            newel.np = geom_np(hprsnew.geom).expect("hprefinement.cpp: illegal type");
            // upstream's copy leaves the other slots uninitialized
            newel.pnums = [PointIndex::INVALID; 8];
            newel.param = [[0.0; 3]; 8];
            for k in 0..newel.np {
                let src = (hprs.newels[j][k] - 1) as usize;
                newel.pnums[k] = newpnums[src];
                newel.param[k] = newparam[src];
            }
            if j == 0 {
                elements[i] = newel;
            } else {
                elements.push(newel);
            }
            j += 1;
        }
    }
}

/// `DoRefineDummies`: replaces the dummy types by their sub-elements.
fn do_refine_dummies(elements: &mut Vec<HpRefElement>) {
    let oldelsize = elements.len();
    for i in 0..oldelsize {
        let el = elements[i];
        let Some(hprs) = get_hpref_struct(el.typ) else { continue };
        if !matches!(
            el.typ,
            HP_DUMMY_QUAD_SINGCORNER
                | HP_PYRAMID_EDGES
                | HP_PYRAMID_0E_1V
                | HP_HEX_0E_1V
                | HP_HEX_1E_1V
                | HP_HEX_1E_0V
                | HP_HEX_3E_0V
        ) {
            continue;
        }
        let newlevel = el.levelx;
        let mut j = 0;
        while hprs.neweltypes[j] != HP_NONE {
            let hprsnew = get_hpref_struct(hprs.neweltypes[j]).expect("refinement rule of a new element");
            let mut newel = el;
            newel.np = match hprsnew.geom {
                HP_SEGM => 2,
                HP_QUAD => 4,
                HP_TRIG => 3,
                HP_HEX => 8,
                HP_PRISM => 6,
                HP_TET => 4,
                HP_PYRAMID => 5,
                g => panic!("HPRefElement: illegal type (4) {g}"),
            };
            newel.typ = hprs.neweltypes[j];
            for k in 0..8 {
                // upstream reads before the arrays for the zero entries
                let src = hprs.newels[j][k];
                if src > 0 {
                    newel.pnums[k] = el.pnums[(src - 1) as usize];
                    newel.param[k] = el.param[(src - 1) as usize];
                } else {
                    newel.pnums[k] = PointIndex::INVALID;
                    newel.param[k] = [0.0; 3];
                }
            }
            newel.levelx = newlevel;
            newel.levely = newlevel;
            newel.levelz = newlevel;
            if j == 0 {
                elements[i] = newel;
            } else {
                elements.push(newel);
            }
            j += 1;
        }
    }
}

/// `SubdivideDegeneratedHexes`: hexes with coinciding points become tets
/// and pyramids around their center.
fn subdivide_degenerated_hexes(mesh: &mut Mesh, elements: &mut Vec<HpRefElement>) {
    let oldne = elements.len();
    for i in 0..oldne {
        if !get_hpref_struct(elements[i].typ).is_some_and(|h| h.geom == HP_HEX) {
            continue;
        }
        let el = elements[i];
        let common = (0..8).any(|j| (0..j).any(|k| el.pnums[j] == el.pnums[k]));
        if !common {
            continue;
        }
        let mut newel = el;
        let mut center = Point3::new(0.0, 0.0, 0.0);
        let mut newparam = [0.0f64; 3];
        for j in 0..8 {
            center += 0.125 * mesh.points()[pidx(el.pnums[j])].point().to_vector();
            for l in 0..3 {
                newparam[l] += 0.125 * el.param[j][l];
            }
        }
        let npi = mesh.add_point(center);
        let faces = ElementType::Hex.faces();
        for (j, face) in faces.iter().enumerate() {
            let mut pts: Vec<usize> = Vec::new();
            for &fk in &face[..4] {
                let fk = fk as usize;
                if !pts.iter().any(|&l| el.pnums[l] == el.pnums[fk]) {
                    pts.push(fk);
                }
            }
            if pts.len() == 3 {
                for k in 0..3 {
                    newel.pnums[k] = el.pnums[pts[2 - k]];
                    newel.param[k] = el.param[pts[2 - k]];
                }
                newel.pnums[3] = npi;
                newel.param[3] = newparam;
                newel.typ = HP_TET;
                newel.np = 4;
            } else {
                for k in 0..4 {
                    newel.pnums[k] = el.pnums[pts[3 - k]];
                    newel.param[k] = el.param[pts[3 - k]];
                }
                newel.pnums[4] = npi;
                newel.param[4] = newparam;
                newel.typ = HP_PYRAMID;
                newel.np = 5;
            }
            if j == 0 {
                elements[i] = newel;
            } else {
                elements.push(newel);
            }
        }
    }
}

/// `ReorderPoints`: renumbers points so that prisms' bottom and top have
/// their smallest point in the same place.
fn reorder_points(mesh: &mut Mesh, hpelements: &mut [HpRefElement]) {
    let np = mesh.points().len();
    let mut map: Vec<usize> = (0..np).collect();
    for _ in 0..5 {
        for hpel in hpelements.iter() {
            if !get_hpref_struct(hpel.typ).is_some_and(|h| h.geom == HP_PRISM) {
                continue;
            }
            let m = |j: usize| map[pidx(hpel.pnums[j])];
            let (mut minbot, mut mintop) = (0, 0);
            for j in 0..3 {
                if m(j) < m(minbot) {
                    minbot = j;
                }
                if m(j + 3) < m(mintop + 3) {
                    mintop = j;
                }
            }
            if minbot != mintop {
                let (a, b) = if m(minbot) < m(mintop + 3) {
                    (pidx(hpel.pnums[3 + minbot]), pidx(hpel.pnums[3 + mintop]))
                } else {
                    (pidx(hpel.pnums[minbot]), pidx(hpel.pnums[mintop]))
                };
                map.swap(a, b);
            }
        }
    }
    let old: Vec<MeshPoint> = mesh.points().to_vec();
    let pts = mesh.points_mut();
    for (pi, &mp) in map.iter().enumerate() {
        pts[mp] = old[pi];
    }
    for hpel in hpelements.iter_mut() {
        for j in 0..hpel.np {
            hpel.pnums[j] = PointIndex::from_usize(map[pidx(hpel.pnums[j])]);
        }
    }
}

/// `RefinementLevels`: the largest k with fac1^k >= t.
fn refinement_levels(t: f64, fac1: f64) -> i32 {
    let mut k = 0;
    let mut f = fac1;
    while k < 1000 && f >= t {
        k += 1;
        f *= fac1;
    }
    k
}

/// The result of [`hp_refinement`]: what upstream keeps in the mesh.
#[derive(Debug)]
pub struct HpRefinement {
    /// The mesh before refinement (`coarsemesh`), curved like the mesh.
    pub coarsemesh: Mesh,
    /// The hp elements; the mesh's elements refer to them by their hp
    /// element number (`hpelements`).
    pub hpelements: Vec<HpRefElement>,
}

/// `HPRefinement`: refines `levels` times towards the singular points,
/// edges and faces (by their singularity times `levels` against the
/// refinement step), splitting with factor `fac1`; with `setorders`, the
/// elements get polynomial orders by their level.
///
/// # Panics
///
/// For element types without hp classification (second order elements).
pub fn hp_refinement(
    mesh: &mut Mesh,
    geo: &dyn RefinementGeometry,
    split: SplittingType,
    levels: i32,
    fac1: f64,
    setorders: bool,
    _reflevels: bool,
) -> HpRefinement {
    let mut coarsemesh = mesh.clone();
    let order = mesh.curved.order;
    build_curved_elements(geo, &mut coarsemesh, order, false);

    let mut hpelements = init_hp_elements(mesh);
    let mut act_ref = 1;
    classify_hp_elements(mesh, &mut hpelements, split, act_ref, levels);
    let mut sing = true;
    while sing {
        do_refinement(mesh, &mut hpelements, fac1);
        do_refine_dummies(&mut hpelements);
        subdivide_degenerated_hexes(mesh, &mut hpelements);
        reorder_points(mesh, &mut hpelements);

        mesh.clear_segments();
        mesh.clear_surface_elements();
        mesh.clear_volume_elements();

        for (i, hpel) in hpelements.iter().enumerate() {
            let Some(hprs) = get_hpref_struct(hpel.typ) else { continue };
            match hprs.geom {
                HP_SEGM => {
                    let mut seg = Segment::new(hpel.pnums[0], hpel.pnums[1]);
                    seg.set_index(EdgeRegionIndex::from_nr1(hpel.index));
                    let coarseseg = coarsemesh.segments()[hpel.coarse_elnr];
                    let d1 = coarseseg.epgeominfo(0).dist;
                    let d2 = coarseseg.epgeominfo(1).dist;
                    seg.epgeominfo_mut(0).dist = d1 + hpel.param[0][0] * (d2 - d1);
                    seg.epgeominfo_mut(1).dist = d1 + hpel.param[1][0] * (d2 - d1);
                    let si = mesh.add_segment(seg);
                    let mut h = mesh.hp_info_segment(si);
                    h.hp_elnr = i as i32;
                    mesh.set_hp_info_segment(si, h);
                }
                HP_TRIG | HP_QUAD => {
                    let mut el = Element2d::from_np(hpel.np).expect("surface element");
                    for j in 0..hpel.np {
                        el[j] = hpel.pnums[j];
                    }
                    el.set_index(FaceRegionIndex::from_nr1(hpel.index));
                    if coarsemesh.surface_elements()[hpel.coarse_elnr].is_curved() {
                        el.set_curved(true);
                    }
                    let sei = mesh.add_surface_element(el);
                    let mut h = mesh.hp_info_surface(sei);
                    h.hp_elnr = i as i32;
                    mesh.set_hp_info_surface(sei, h);
                    if setorders {
                        mesh.set_order_surface(sei, act_ref + 1, act_ref + 1);
                    }
                }
                HP_HEX | HP_HEX7 | HP_TET | HP_PRISM | HP_PYRAMID => {
                    let mut el = Element::from_np(hpel.np).expect("volume element");
                    for j in 0..hpel.np {
                        el[j] = hpel.pnums[j];
                    }
                    el.set_index(VolumeRegionIndex::from_nr1(hpel.index));
                    if coarsemesh.volume_elements()[hpel.coarse_elnr].is_curved() {
                        el.set_curved(true);
                    }
                    let ei = mesh.add_volume_element(el);
                    let mut h = mesh.hp_info_volume(ei);
                    h.hp_elnr = i as i32;
                    mesh.set_hp_info_volume(ei, h);
                    if setorders {
                        mesh.set_order_volume(ei, act_ref + 1, act_ref + 1, act_ref + 1);
                    }
                }
                _ => {}
            }
        }
        mesh.update_topology();
        act_ref += 1;
        sing = classify_hp_elements(mesh, &mut hpelements, split, act_ref, levels);
    }
    act_ref -= 1;

    if act_ref >= 1 {
        let dist_of = |hpel: &HpRefElement, edges: &[[i32; 2]], edge_dir: &[usize], ned: usize| {
            let mut dist = [0.0f64; 3];
            for j in 0..ned {
                let (a, b) = (edges[j][0] as usize, edges[j][1] as usize);
                let v = Vec3::new(
                    hpel.param[a][0] - hpel.param[b][0],
                    hpel.param[a][1] - hpel.param[b][1],
                    hpel.param[a][2] - hpel.param[b][2],
                );
                dist[edge_dir[j]] = v.length().max(dist[edge_dir[j]]);
            }
            dist
        };
        for i in 0..mesh.volume_elements().len() {
            let ei = ElementIndex::from_usize(i);
            let el = mesh.volume_elements()[i];
            let hpel = hpelements[mesh.hp_info_volume(ei).hp_elnr as usize];
            let edges = el.typ().edges();
            let mut ord_dir = [0usize; 3];
            let mut edge_dir = [0usize; 12];
            let mut ned = 4;
            match el.typ() {
                ElementType::Tet => {}
                ElementType::Prism => {
                    edge_dir[6..9].fill(2);
                    ord_dir[2] = 2;
                    ned = 9;
                }
                ElementType::Hex7 => {}
                ElementType::Hex => {
                    edge_dir[8..12].fill(2);
                    for l in [2, 3, 6, 7] {
                        edge_dir[l] = 1;
                    }
                    ord_dir[1] = 1;
                    ord_dir[2] = 2;
                    ned = 12;
                }
                ElementType::Pyramid => {
                    edge_dir[4..8].fill(2);
                    edge_dir[2] = 1;
                    edge_dir[3] = 1;
                    ord_dir[1] = 1;
                    ord_dir[2] = 2;
                    ned = 8;
                }
                t => panic!("HPRefElement: illegal elementtype (2) {t:?}"),
            }
            let dist = dist_of(&hpel, edges, &edge_dir, ned);
            let refi: [i32; 3] = std::array::from_fn(|j| refinement_levels(dist[ord_dir[j]] / 2f64.sqrt(), fac1));
            if setorders {
                mesh.set_order_volume(ei, act_ref + 1 - refi[0], act_ref + 1 - refi[1], act_ref + 1 - refi[2]);
            }
        }
        for i in 0..mesh.surface_elements().len() {
            let sei = SurfaceElementIndex::from_usize(i);
            let sel = mesh.surface_elements()[i];
            let hpel = hpelements[mesh.hp_info_surface(sei).hp_elnr as usize];
            let edges = sel.typ().edges();
            let mut ord_dir = [0usize; 3];
            let mut edge_dir = [0usize; 4];
            let mut ned = 3;
            if sel.typ() == ElementType::Quad {
                edge_dir[2] = 1;
                edge_dir[3] = 1;
                ord_dir[1] = 1;
                ned = 4;
            }
            let dist = dist_of(&hpel, edges, &edge_dir, ned);
            let refi: [i32; 3] = std::array::from_fn(|j| refinement_levels(dist[ord_dir[j]] / 2f64.sqrt(), fac1));
            if setorders {
                mesh.set_order_surface(sei, act_ref + 1 - refi[0], act_ref + 1 - refi[1]);
            }
        }
    }
    HpRefinement { coarsemesh, hpelements }
}

/// The singular entities of a refinement step (the hash tables of
/// `ClassifyHPElements`).
#[derive(Default)]
struct Singularities {
    /// singular edges (both orders in 3D, sorted in 2D)
    edges: HashMap<(PointIndex, PointIndex), i32>,
    /// (domain, point) of 2D singular edges' points
    edgepoint_dom: HashMap<(i32, PointIndex), i32>,
    cornerpoint: Vec<bool>,
    edgepoint: Vec<bool>,
    /// singular faces: sorted points, domain (-1: any)
    faces: HashMap<[PointIndex; 3], i32>,
    face_edges: HashMap<(PointIndex, PointIndex), i32>,
    surf_edges: HashMap<(PointIndex, PointIndex), i32>,
    facepoint: Vec<i32>,
}

impl Singularities {
    fn corner(&self, pi: PointIndex) -> bool {
        pi.idx().and_then(|i| self.cornerpoint.get(i)).copied().unwrap_or(false)
    }
    fn edgep(&self, pi: PointIndex) -> bool {
        pi.idx().and_then(|i| self.edgepoint.get(i)).copied().unwrap_or(false)
    }
    fn facep(&self, pi: PointIndex) -> i32 {
        pi.idx().and_then(|i| self.facepoint.get(i)).copied().unwrap_or(0)
    }
    fn is_edge(&self, a: PointIndex, b: PointIndex) -> bool {
        self.edges.contains_key(&(a, b))
    }
    fn is_edge_sorted(&self, a: PointIndex, b: PointIndex) -> bool {
        self.edges.contains_key(&sort2(a, b))
    }
    fn face_edge(&self, a: PointIndex, b: PointIndex) -> Option<i32> {
        self.face_edges.get(&sort2(a, b)).copied()
    }
    fn epdom(&self, d: i32, p: PointIndex) -> bool {
        self.edgepoint_dom.contains_key(&(d, p))
    }
}

/// `CheckSingularities`
fn check_singularities(mesh: &Mesh, s: &mut Singularities, levels: i32, act_ref: i32) -> bool {
    let mut sing = false;
    let lv = f64::from(levels);
    let ar = f64::from(act_ref);
    let set = |v: &mut Vec<bool>, pi: PointIndex| v[pidx(pi)] = true;
    if mesh.dimension() == 3 {
        s.cornerpoint.fill(false);
        for (i, p) in mesh.points().iter().enumerate() {
            if p.singularity() * lv >= ar {
                s.cornerpoint[i] = true;
                sing = true;
            }
        }
        for seg in mesh.segments() {
            let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
            if ed.sing_edge_left() * lv >= ar {
                s.edges.insert((seg[0], seg[1]), 1);
                s.edges.insert((seg[1], seg[0]), 1);
                set(&mut s.edgepoint, seg[0]);
                set(&mut s.edgepoint, seg[1]);
                sing = true;
            }
        }
        // two singular edges of an element make their common point singular
        for el in mesh.volume_elements() {
            let eledges = el.typ().edges();
            let e = |j: usize| sort2(el[eledges[j][0] as usize], el[eledges[j][1] as usize]);
            for j in 0..eledges.len() {
                for k in 0..eledges.len() {
                    if j == k {
                        continue;
                    }
                    let (ej, ek) = (e(j), e(k));
                    if s.edges.contains_key(&ej) && s.edges.contains_key(&ek) {
                        if ej.0 == ek.0 || ej.1 == ek.0 {
                            set(&mut s.cornerpoint, ek.0);
                        }
                        if ej.0 == ek.1 || ej.1 == ek.1 {
                            set(&mut s.cornerpoint, ek.1);
                        }
                    }
                }
            }
        }
        for i in 0..s.edgepoint.len() {
            s.edgepoint[i] |= s.cornerpoint[i];
        }
        s.facepoint.fill(0);
        for el in mesh.surface_elements() {
            let fd: &FaceRegion = mesh.face_descriptor(el.index()).expect("face descriptor");
            let din = fd.domain_in_singular() * lv >= ar;
            let dout = fd.domain_out_singular() * lv >= ar;
            if !din && !dout {
                continue;
            }
            let mut domnr = 0;
            if din {
                domnr = fd.domain_in();
                sing = true;
            }
            if dout {
                domnr = fd.domain_out();
                sing = true;
            }
            if din && dout {
                domnr = -1;
                sing = true;
            }
            let i3 = if el.np() == 3 { sort3([el[0], el[1], el[2]]) } else { sort4_3([el[0], el[1], el[2], el[3]]) };
            s.faces.insert(i3, domnr);
            let np = el.np();
            for j in 0..np {
                let k = sort2(el[j], el[(j + 1) % np]);
                s.face_edges.insert(k, domnr);
                s.surf_edges.insert(k, fd.surfnr() + 1);
                s.facepoint[pidx(el[j])] = domnr;
            }
        }
    } else {
        // 2D
        let mut surfonpoint = vec![[0i32; 3]; mesh.points().len()];
        for seg in mesh.segments() {
            let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
            let ind = ed.edgenr();
            let left = ed.sing_edge_left() * lv >= ar;
            let right = ed.sing_edge_right() * lv >= ar;
            if left {
                let i2 = sort2(seg[0], seg[1]);
                s.edges.insert(i2, 1);
                set(&mut s.edgepoint, i2.0);
                set(&mut s.edgepoint, i2.1);
                s.edgepoint_dom.insert((ed.domain_in(), i2.0), 1);
                s.edgepoint_dom.insert((ed.domain_in(), i2.1), 1);
                sing = true;
            }
            if right {
                let i2 = sort2(seg[1], seg[0]);
                s.edges.insert(i2, 1);
                set(&mut s.edgepoint, i2.0);
                set(&mut s.edgepoint, i2.1);
                s.edgepoint_dom.insert((ed.domain_out(), i2.0), 1);
                s.edgepoint_dom.insert((ed.domain_out(), i2.1), 1);
                sing = true;
            }
            if left || right {
                for pi in [seg[0], seg[1]] {
                    let i3 = &mut surfonpoint[pidx(pi)];
                    if ind != i3[0] && ind != i3[1] {
                        i3[0] = i3[1];
                        i3[1] = ind;
                    }
                }
            }
        }
        for (i, p) in mesh.points().iter().enumerate() {
            if surfonpoint[i][0] != 0 {
                s.edgepoint[i] = true;
            }
            if p.singularity() * lv >= ar {
                s.cornerpoint[i] = true;
                s.edgepoint[i] = true;
                sing = true;
            }
        }
        for i in 0..s.edgepoint.len() {
            s.edgepoint[i] |= s.cornerpoint[i];
        }
        s.facepoint.fill(0);
    }
    sing
}

/// `ClassifyHPElements`: the elements' types for refinement step
/// `act_ref`; `false` if nothing is singular any more.
fn classify_hp_elements(
    mesh: &Mesh,
    elements: &mut [HpRefElement],
    split: SplittingType,
    act_ref: i32,
    levels: i32,
) -> bool {
    let np = mesh.points().len();
    let mut s = Singularities {
        cornerpoint: vec![false; np],
        edgepoint: vec![false; np],
        facepoint: vec![0; np],
        ..Singularities::default()
    };
    let mut sing = check_singularities(mesh, &mut s, levels, act_ref);
    if act_ref == 1 && matches!(split, SplittingType::Alfeld | SplittingType::Powell) {
        sing = true;
    }
    if !sing {
        return sing;
    }
    let dim = mesh.dimension();
    for hpel in elements.iter_mut() {
        let Some(hprs) = get_hpref_struct(hpel.typ) else { continue };
        let old_el = *hpel;
        let mut dd = 3;
        if act_ref != 1 && is_plain(hpel.typ) && hpel.typ != HP_HEX7 {
            continue;
        }
        sing = true;
        match hprs.geom {
            HP_TET => {
                hpel.typ = classify_tet(hpel, &s);
                if split == SplittingType::Alfeld && dim == 3 {
                    hpel.typ = HP_TET_ALFELD;
                }
            }
            HP_PRISM => hpel.typ = classify_prism(hpel, &s),
            HP_HEX7 => hpel.typ = classify_hex7(hpel, &s),
            HP_HEX => hpel.typ = classify_hex(hpel, &s),
            HP_TRIG => {
                let fd = mesh.face_descriptor(FaceRegionIndex::from_nr1(hpel.index)).expect("face descriptor");
                match split {
                    SplittingType::Hp => hpel.typ = classify_trig(hpel, &s, dim, fd),
                    SplittingType::Alfeld if dim == 2 => hpel.typ = HP_TRIG_ALFELD,
                    SplittingType::Powell if dim == 2 => hpel.typ = HP_TRIG_POWELL,
                    _ => {}
                }
                dd = 2;
            }
            HP_QUAD => {
                let fd = mesh.face_descriptor(FaceRegionIndex::from_nr1(hpel.index)).expect("face descriptor");
                hpel.typ = classify_quad(hpel, &s, dim, fd);
                dd = 2;
            }
            HP_SEGM => {
                match split {
                    SplittingType::Hp => hpel.typ = classify_segm(hpel, &s),
                    SplittingType::Powell => hpel.typ = HP_SEGM_SINGCORNERL,
                    SplittingType::Alfeld => {}
                }
                dd = 1;
            }
            HP_PYRAMID => hpel.typ = classify_pyramid(hpel, &s),
            g => panic!("illegal element type for hp-prepare elements {g}"),
        }
        for j in 0..hpel.np {
            for k in 0..hpel.np {
                if hpel.pnums[j] == old_el.pnums[k] {
                    hpel.param[j][..dd].copy_from_slice(&old_el.param[k][..dd]);
                    break;
                }
            }
        }
    }
    sing
}

/// `ClassifyTet`
fn classify_tet(el: &mut HpRefElement, s: &Singularities) -> HpType {
    let mut typ = HP_NONE;
    let idx = el.index;
    'outer: for j in 0..4usize {
        for k in 0..4usize {
            if j == k {
                continue;
            }
            if typ != HP_NONE {
                break 'outer;
            }
            let mut pi3 = 0;
            while pi3 == j || pi3 == k {
                pi3 += 1;
            }
            let mut pi4 = 6 - j - k - pi3;
            // preserve orientation
            let mut sort = [j, k, pi3, pi4];
            let mut cnt = 0;
            for _ in 0..4 {
                for kk in 0..3 {
                    if sort[kk] > sort[kk + 1] {
                        cnt += 1;
                        sort.swap(kk, kk + 1);
                    }
                }
            }
            if cnt % 2 == 1 {
                std::mem::swap(&mut pi3, &mut pi4);
            }
            let p = el.pnums;
            let (pj, pk, p3, p4) = (p[j], p[k], p[pi3], p[pi4]);
            let mut ep1 = s.edgep(pj);
            let mut ep2 = s.edgep(pk);
            let mut ep3 = s.edgep(p3);
            let mut ep4 = s.edgep(p4);
            let cp1 = s.corner(pj);
            let cp2 = s.corner(pk);
            let cp3 = s.corner(p3);
            let cp4 = s.corner(p4);
            let mut isedge1 = s.is_edge_sorted(pj, pk);
            let mut isedge2 = s.is_edge_sorted(pj, p3);
            let mut isedge3 = s.is_edge_sorted(pj, p4);
            let mut isedge4 = s.is_edge_sorted(pk, p3);
            let mut isedge5 = s.is_edge_sorted(pk, p4);
            let mut isedge6 = s.is_edge_sorted(p3, p4);

            let mut isface = [false; 4];
            for (l, f) in [[pk, p3, p4], [pj, p3, p4], [pj, pk, p4], [pj, pk, p3]].iter().enumerate() {
                if let Some(&domnr) = s.faces.get(&sort3(*f)) {
                    if domnr == -1 || domnr == idx {
                        isface[l] = true;
                    }
                }
            }
            let mut isfedge = [false; 6];
            for (l, (a, b)) in [(pj, pk), (pj, p3), (pj, p4), (pk, p3), (pk, p4), (p3, p4)].iter().enumerate() {
                if let Some(domnr) = s.face_edge(*a, *b) {
                    if domnr == -1 || domnr == idx {
                        isfedge[l] = true;
                    }
                }
            }
            let [isfedge1, isfedge2, isfedge3, isfedge4, isfedge5, isfedge6] = isfedge;
            let mut fp = [false; 4];
            for (l, pti) in [pj, pk, p3, p4].iter().enumerate() {
                let domnr = s.facep(*pti);
                if domnr == -1 || domnr == idx {
                    fp[l] = true;
                }
            }
            let [fp1, fp2, fp3, fp4] = fp;

            let sp1 = cp1 || (ep1 && !isedge1 && !isedge2 && !isedge3) || (fp1 && !isfedge1 && !isfedge2 && !isfedge3);
            let sp2 = cp2 || (ep2 && !isedge1 && !isedge4 && !isedge5) || (fp2 && !isfedge1 && !isfedge4 && !isfedge5);
            let sp3 = cp3 || (ep3 && !isedge2 && !isedge4 && !isedge6) || (fp3 && !isfedge2 && !isfedge4 && !isfedge6);
            let sp4 = cp4 || (ep4 && !isedge3 && !isedge5 && !isedge6) || (fp4 && !isfedge3 && !isfedge5 && !isfedge6);

            let se1 = isedge1 || (isfedge1 && !isface[2] && !isface[3]);
            let se2 = isedge2 || (isfedge2 && !isface[1] && !isface[3]);
            let se3 = isedge3 || (isfedge3 && !isface[1] && !isface[2]);
            let se4 = isedge4 || (isfedge4 && !isface[0] && !isface[3]);
            let se5 = isedge5 || (isfedge5 && !isface[0] && !isface[2]);
            let se6 = isedge6 || (isfedge6 && !isface[0] && !isface[1]);

            let n = |b: &[bool]| b.iter().filter(|&&x| x).count();
            match n(&isface) {
                0 => {
                    isedge1 |= isfedge1;
                    isedge2 |= isfedge2;
                    isedge3 |= isfedge3;
                    isedge4 |= isfedge4;
                    isedge5 |= isfedge5;
                    isedge6 |= isfedge6;
                    ep1 |= fp1;
                    ep2 |= fp2;
                    ep3 |= fp3;
                    ep4 |= fp4;
                    let _ = (ep1, ep2, ep3, ep4);
                    match n(&[isedge1, isedge2, isedge3, isedge4, isedge5, isedge6]) {
                        0 => {
                            if !sp1 && !sp2 && !sp3 && !sp4 {
                                typ = HP_TET;
                            }
                            if sp1 && !sp2 && !sp3 && !sp4 {
                                typ = HP_TET_0E_1V;
                            }
                            if sp1 && sp2 && !sp3 && !sp4 {
                                typ = HP_TET_0E_2V;
                            }
                            if sp1 && sp2 && sp3 && !sp4 {
                                typ = HP_TET_0E_3V;
                            }
                            if sp1 && sp2 && sp3 && sp4 {
                                typ = HP_TET_0E_4V;
                            }
                        }
                        1 => {
                            if isedge1 {
                                let t = [
                                    (!sp1 && !sp2 && !sp3 && !sp4, HP_TET_1E_0V),
                                    (sp1 && !sp2 && !sp3 && !sp4, HP_TET_1E_1VA),
                                    (!sp1 && !sp2 && !sp3 && sp4, HP_TET_1E_1VB),
                                    (sp1 && sp2 && !sp3 && !sp4, HP_TET_1E_2VA),
                                    (sp1 && !sp2 && sp3 && !sp4, HP_TET_1E_2VB),
                                    (sp1 && !sp2 && !sp3 && sp4, HP_TET_1E_2VC),
                                    (!sp1 && !sp2 && sp3 && sp4, HP_TET_1E_2VD),
                                    (sp1 && sp2 && sp3 && !sp4, HP_TET_1E_3VA),
                                    (sp1 && !sp2 && sp3 && sp4, HP_TET_1E_3VB),
                                    (sp1 && sp2 && sp3 && sp4, HP_TET_1E_4V),
                                ];
                                for (c, v) in t {
                                    if c {
                                        typ = v;
                                    }
                                }
                            }
                        }
                        2 => {
                            if isedge1 && isedge2 {
                                let t = [
                                    (!sp2 && !sp3 && !sp4, HP_TET_2EA_0V),
                                    (sp2 && !sp3 && !sp4, HP_TET_2EA_1VA),
                                    (!sp2 && sp3 && !sp4, HP_TET_2EA_1VB),
                                    (!sp2 && !sp3 && sp4, HP_TET_2EA_1VC),
                                    (sp2 && sp3 && !sp4, HP_TET_2EA_2VA),
                                    (sp2 && !sp3 && sp4, HP_TET_2EA_2VB),
                                    (!sp2 && sp3 && sp4, HP_TET_2EA_2VC),
                                    (sp2 && sp3 && sp4, HP_TET_2EA_3V),
                                ];
                                for (c, v) in t {
                                    if c {
                                        typ = v;
                                    }
                                }
                            }
                            if isedge1 && isedge6 {
                                let t = [
                                    (!sp1 && !sp2 && !sp3 && !sp4, HP_TET_2EB_0V),
                                    (sp1 && !sp2 && !sp3 && !sp4, HP_TET_2EB_1V),
                                    (sp1 && sp2 && !sp3 && !sp4, HP_TET_2EB_2VA),
                                    (sp1 && !sp2 && sp3 && !sp4, HP_TET_2EB_2VB),
                                    (sp1 && !sp2 && !sp3 && sp4, HP_TET_2EB_2VC),
                                    (sp1 && sp2 && sp3 && !sp4, HP_TET_2EB_3V),
                                    (sp1 && sp2 && sp3 && sp4, HP_TET_2EB_4V),
                                ];
                                for (c, v) in t {
                                    if c {
                                        typ = v;
                                    }
                                }
                            }
                        }
                        3 => {
                            if isedge1 && isedge2 && isedge3 {
                                let t = [
                                    (!sp2 && !sp3 && !sp4, HP_TET_3EA_0V),
                                    (sp2 && !sp3 && !sp4, HP_TET_3EA_1V),
                                    (sp2 && sp3 && !sp4, HP_TET_3EA_2V),
                                    (sp2 && sp3 && sp4, HP_TET_3EA_3V),
                                ];
                                for (c, v) in t {
                                    if c {
                                        typ = v;
                                    }
                                }
                            }
                            if isedge1 && isedge3 && isedge4 {
                                let t = [
                                    (!sp3 && !sp4, HP_TET_3EB_0V),
                                    (sp3 && !sp4, HP_TET_3EB_1V),
                                    (sp3 && sp4, HP_TET_3EB_2V),
                                ];
                                for (c, v) in t {
                                    if c {
                                        typ = v;
                                    }
                                }
                            }
                            if isedge1 && isedge2 && isedge5 {
                                let t = [
                                    (!sp3 && !sp4, HP_TET_3EC_0V),
                                    (sp3 && !sp4, HP_TET_3EC_1V),
                                    (sp3 && sp4, HP_TET_3EC_2V),
                                ];
                                for (c, v) in t {
                                    if c {
                                        typ = v;
                                    }
                                }
                            }
                            if isedge1 && isedge2 && isedge4 && !sp4 {
                                typ = HP_TET_3ED_3V;
                            }
                        }
                        _ => {}
                    }
                }
                1 => {
                    if isface[0] {
                        isedge1 |= isfedge1;
                        isedge2 |= isfedge2;
                        isedge3 |= isfedge3;
                        match n(&[se1, se2, se3, se4, se5, se6]) {
                            0 => {
                                if !fp1 && !ep2 && !ep3 && !ep4 {
                                    typ = HP_TET_1F_0E_0V;
                                }
                                if fp1 && !ep2 && !ep3 && !ep4 {
                                    typ = HP_TET_1F_0E_1VB;
                                }
                                if !fp1 && ep2 && !ep3 && !ep4 {
                                    typ = HP_TET_1F_0E_1VA;
                                }
                                if !fp1 && ep2 && ep3 && !ep4 {
                                    typ = HP_TET_1F_0E_2V;
                                }
                                if !sp1 && sp2 && sp3 && sp4 {
                                    typ = HP_TET_1F_0E_3V;
                                }
                            }
                            1 => {
                                if se1 {
                                    let t = [
                                        (!sp1 && !sp3 && !sp4, HP_TET_1F_1EA_0V),
                                        (!sp1 && sp2 && sp3 && !sp4, HP_TET_1F_1E_2VA),
                                        (!sp1 && sp2 && !sp3 && sp4, HP_TET_1F_1E_2VB),
                                        (!sp1 && !sp2 && sp3 && sp4, HP_TET_1F_1E_2VC),
                                        (!sp1 && sp2 && sp3 && sp4, HP_TET_1F_1EA_3V),
                                    ];
                                    for (c, v) in t {
                                        if c {
                                            typ = v;
                                        }
                                    }
                                }
                                if se4 {
                                    let t = [
                                        (!sp1 && !sp2 && !sp3 && !sp4, HP_TET_1F_1EB_0V),
                                        (!sp1 && sp2 && !sp3 && !sp4, HP_TET_1F_1E_1VA),
                                        (!sp1 && sp2 && sp3 && sp4, HP_TET_1F_1E_3V),
                                    ];
                                    for (c, v) in t {
                                        if c {
                                            typ = v;
                                        }
                                    }
                                }
                                if se5 && !sp1 && sp2 && !sp3 && !sp4 {
                                    typ = HP_TET_1F_1E_1VB;
                                }
                            }
                            2 => {
                                if isedge1 && isedge2 && sp1 && sp2 && sp3 && !sp4 {
                                    typ = HP_TET_1F_2Eoo_3V;
                                }
                                if isedge6 && isedge3 && !cp1 && !cp2 && !cp3 {
                                    typ = HP_TET_1F_2E_0VA;
                                }
                                if isedge6 && isedge2 && !cp1 && !cp2 && !cp4 {
                                    typ = HP_TET_1F_2E_0VB;
                                }
                                if se4 && se5 {
                                    if !sp1 && sp2 && !sp3 && !sp4 {
                                        typ = HP_TET_1F_2E_1V;
                                    }
                                    if !sp1 && sp2 && sp3 && sp4 {
                                        typ = HP_TET_1F_2E_3V;
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                }
                2 => {
                    if isface[0] && isface[1] {
                        match n(&[isfedge1, isedge2, isedge3, isedge4, isedge5]) {
                            0 => {
                                if !ep1 && !ep2 && !cp3 && !cp4 {
                                    typ = HP_TET_2F_0E_0V;
                                } else if !ep1 && !ep2 && !cp3 && cp4 {
                                    typ = HP_TET_2F_0E_1V;
                                }
                            }
                            1 => {
                                let mut done = false;
                                if isedge4 {
                                    if !ep1 && !cp2 && !cp4 {
                                        typ = HP_TET_2F_1E_0VA;
                                        done = true;
                                    } else if !sp1 && sp2 && sp3 && sp4 {
                                        typ = HP_TET_2F_1E_3VA;
                                        done = true;
                                    } else if sp1 && sp2 && sp3 && sp4 {
                                        typ = HP_TET_2F_1E_4VA;
                                        done = true;
                                    }
                                }
                                if !done && isedge5 && !ep1 && !cp2 && !cp3 {
                                    typ = HP_TET_2F_1E_0VB;
                                }
                            }
                            _ => {}
                        }
                    }
                }
                3 if !isface[3] && !cp1 && !cp2 && !cp3 => typ = HP_TET_3F_0E_0V,
                _ => {}
            }

            if typ != HP_NONE {
                el.pnums[0] = pj;
                el.pnums[1] = pk;
                el.pnums[2] = p3;
                el.pnums[3] = p4;
                break 'outer;
            }
        }
    }
    typ
}

/// `ClassifyPrism`
fn classify_prism(el: &mut HpRefElement, s: &Singularities) -> HpType {
    let mut typ = HP_NONE;
    let idx = el.index;
    let mut p = [0i32; 6];
    let eledges = ElementType::Prism.edges();
    let elfaces = ElementType::Prism.faces();
    let mut m = 1;
    while m <= 6 {
        let mut face_sing = [0i32; 5];
        let mut edge_sing = [0i32; 9];
        if m < 4 {
            p[0] = m;
            p[1] = m % 3 + 1;
            p[2] = (m % 3 + 1) % 3 + 1;
            for l in 3..6 {
                p[l] = p[l - 3] + 3;
            }
        } else {
            p[0] = m;
            p[1] = (m % 3 + 1) % 3 + 4;
            p[2] = m % 3 + 4;
            for l in 3..6 {
                p[l] = p[l - 3] - 3;
            }
        }
        let pp = |i: i32| el.pnum(p[i as usize]);
        for k in 0..9 {
            let (a, b) = (pp(eledges[k][0]), pp(eledges[k][1]));
            edge_sing[k] = if s.is_edge_sorted(a, b) { 2 } else { i32::from(s.face_edge(a, b).is_some()) };
        }
        for k in 0..5 {
            let f = elfaces[k];
            let i3 = if k < 2 {
                sort3([pp(f[0]), pp(f[1]), pp(f[2])])
            } else {
                sort4_3([pp(f[0]), pp(f[1]), pp(f[2]), pp(f[3])])
            };
            if let Some(&domnr) = s.faces.get(&i3) {
                if domnr == -1 || domnr == idx {
                    face_sing[k] = 1;
                }
            }
        }
        if face_sing[1] > face_sing[0] {
            m += 2 + 1;
            continue;
        }
        let qfsing = face_sing[2] + face_sing[3] + face_sing[4];
        let tfsing = face_sing[0] + face_sing[1];
        let evsing = edge_sing[6] + edge_sing[7] + edge_sing[8];
        let ehsing = edge_sing[..6].iter().sum::<i32>();
        if qfsing + tfsing + evsing + ehsing == 0 {
            typ = HP_PRISM;
            break;
        }
        let mut types = [HP_NONE; 3];
        let fb = (1 - face_sing[4]) * face_sing[3] * (face_sing[2] + face_sing[3])
            + 3 * face_sing[4] * face_sing[3] * face_sing[2];
        let sve = [edge_sing[7], edge_sing[8], edge_sing[6]];
        if fb != qfsing {
            m += 1;
            continue;
        }
        match fb {
            0 => {
                if evsing == 0 && ehsing == 3 * tfsing {
                    types = [HP_PRISM, HP_PRISM_1FA_0E_0V, HP_PRISM_2FA_0E_0V];
                }
                if evsing > 0 && sve[0] == evsing {
                    types = [HP_PRISM_SINGEDGE, HP_PRISM_1FA_1E_0V, HP_PRISM_2FA_1E_0V];
                }
                if sve[0] > 0 && sve[1] > 0 && sve[2] == 0 {
                    types = [HP_PRISM_SINGEDGE_V12, HP_PRISM_1FA_2E_0V, HP_PRISM_2FA_2E_0V];
                }
                if sve[0] > 0 && sve[1] > 0 && sve[2] > 0 {
                    types = [HP_PRISM_3E_0V, HP_PRISM_1FA_3E_0V, HP_PRISM_2FA_3E_0V];
                    if edge_sing[0] > 1 && edge_sing[2] > 1 && edge_sing[4] > 1 && edge_sing[5] > 1 && tfsing == 0 {
                        types[0] = HP_PRISM_3E_4EH;
                    }
                }
            }
            1 => {
                if sve[0] <= 1 && sve[1] <= 1 {
                    if sve[2] == 0 {
                        types = [HP_PRISM_1FB_0E_0V, HP_PRISM_1FA_1FB_0E_0V, HP_PRISM_2FA_1FB_0E_0V];
                    } else {
                        types = [HP_PRISM_1FB_1EC_0V, HP_PRISM_1FA_1FB_1EC_0V, HP_PRISM_2FA_1FB_1EC_0V];
                    }
                }
                if sve[0] > 1 && sve[2] >= 1 && sve[1] <= 1 {
                    types = [HP_PRISM_1FB_2EB_0V, HP_PRISM_1FA_1FB_2EB_0V, HP_PRISM_2FA_1FB_2EB_0V];
                }
                if sve[0] > 1 && sve[1] <= 1 && sve[2] == 0 {
                    types = [HP_PRISM_1FB_1EA_0V, HP_PRISM_1FA_1FB_1EA_0V, HP_PRISM_2FA_1FB_1EA_0V];
                }
                if sve[0] <= 1 && sve[1] > 1 && sve[2] == 0 {
                    types[1] = HP_PRISM_1FA_1FB_1EB_0V;
                }
                if sve[0] > 1 && sve[1] > 1 && sve[2] == 0 {
                    types = [HP_PRISM_1FB_2EA_0V, HP_PRISM_1FA_1FB_2EA_0V, HP_PRISM_2FA_1FB_2EA_0V];
                }
                if sve[0] <= 1 && sve[1] > 1 && sve[2] > 0 {
                    types[1] = HP_PRISM_1FA_1FB_2EC_0V;
                }
                if sve[0] > 1 && sve[1] > 1 && sve[2] >= 1 {
                    types = [HP_PRISM_1FB_3E_0V, HP_PRISM_1FA_1FB_3E_0V, HP_PRISM_2FA_1FB_3E_0V];
                }
            }
            2 => {
                if sve[1] <= 1 {
                    if sve[2] <= 1 {
                        types = [HP_PRISM_2FB_0E_0V, HP_PRISM_1FA_2FB_0E_0V, HP_PRISM_2FA_2FB_0E_0V];
                    } else {
                        types = [HP_PRISM_2FB_1EC_0V, HP_PRISM_1FA_2FB_1EC_0V, HP_PRISM_2FA_2FB_1EC_0V];
                    }
                } else if sve[2] <= 1 {
                    types[1] = HP_PRISM_1FA_2FB_1EB_0V;
                } else {
                    types = [HP_PRISM_2FB_3E_0V, HP_PRISM_1FA_2FB_3E_0V, HP_PRISM_2FA_2FB_3E_0V];
                }
            }
            3 => types = [HP_PRISM_3FB_0V, HP_PRISM_1FA_3FB_0V, HP_PRISM_2FA_3FB_0V],
            _ => {}
        }
        typ = types[tfsing as usize];
        if typ != HP_NONE {
            break;
        }
        m += 1;
    }
    if typ != HP_NONE {
        let old = el.pnums;
        for j in 0..6 {
            el.pnums[j] = old[(p[j] - 1) as usize];
        }
    }
    typ
}

/// `ClassifyTrig`
fn classify_trig(el: &mut HpRefElement, s: &Singularities, dim: i32, fd: &FaceRegion) -> HpType {
    let mut typ = HP_NONE;
    let mut pnums = [PointIndex::INVALID; 3];
    let mut p = [0i32; 3];
    let sing_face = s.faces.contains_key(&sort3([el.pnums[0], el.pnums[1], el.pnums[2]]));
    let eledges = ElementType::Trig.edges();
    for j in 0..3 {
        let mut point_sing = [0i32; 3];
        let mut edge_sing = [0i32; 3];
        for m in 0..3 {
            p[m] = ((j + m) % 3 + 1) as i32;
            pnums[m] = el.pnum(p[m]);
        }
        if dim == 3 {
            for k in 0..3 {
                if !sing_face {
                    let f = s.facep(pnums[k]);
                    if f != 0 && (f == -1 || f == fd.domain_in() || f == fd.domain_out()) {
                        point_sing[(p[k] - 1) as usize] = 1;
                    }
                }
            }
            for k in 0..3 {
                let ep1 = p[eledges[k][0] as usize];
                let ep2 = p[eledges[k][1] as usize];
                let (a, b) = (el.pnum(ep1), el.pnum(ep2));
                if s.is_edge(a, b) {
                    edge_sing[k] = 2;
                    point_sing[(ep1 - 1) as usize] = 2;
                    point_sing[(ep2 - 1) as usize] = 2;
                } else {
                    let i2 = sort2(a, b);
                    if s.surf_edges.get(&i2).is_some_and(|&v| v != fd.surfnr() + 1) {
                        let fe = s.face_edges.get(&i2).copied().unwrap_or(0);
                        if fe == -1 || fe == fd.domain_in() || fe == fd.domain_out() {
                            edge_sing[k] = 1;
                        } else {
                            point_sing[(ep1 - 1) as usize] = 0;
                            point_sing[(ep2 - 1) as usize] = 0;
                        }
                    }
                }
            }
        }
        if dim == 2 {
            for k in 0..3 {
                let ep1 = p[eledges[k][0] as usize];
                let ep2 = p[eledges[k][1] as usize];
                if s.is_edge_sorted(el.pnum(ep1), el.pnum(ep2)) {
                    let (q1, q2) = (pnums[(ep1 - 1) as usize], pnums[(ep2 - 1) as usize]);
                    if s.epdom(fd.surfnr(), q1) || s.epdom(-1, q1) || s.epdom(fd.surfnr(), q2) || s.epdom(-1, q2) {
                        edge_sing[k] = 2;
                        point_sing[(ep1 - 1) as usize] = 2;
                        point_sing[(ep2 - 1) as usize] = 2;
                    }
                }
            }
        }
        for k in 0..3 {
            if s.edgep(pnums[k]) && (dim == 3 || s.epdom(fd.surfnr(), pnums[k]) || s.epdom(-1, pnums[k])) {
                let a = el.pnum(p[k]);
                if !s.is_edge_sorted(a, el.pnum(p[(k + 1) % 3])) && !s.is_edge_sorted(a, el.pnum(p[(k + 2) % 3])) {
                    point_sing[(p[k] - 1) as usize] = 3;
                }
            }
        }
        for k in 0..3 {
            if s.corner(el.pnum(p[k])) {
                point_sing[(p[k] - 1) as usize] = 3;
            }
        }
        let ps = |k: usize| point_sing[(p[k] - 1) as usize];
        if edge_sing[0] + edge_sing[1] + edge_sing[2] == 0 {
            let sum = point_sing[0] + point_sing[1] + point_sing[2];
            if sum == 0 {
                typ = HP_TRIG;
            } else if ps(0) != 0 && ps(1) == 0 && ps(2) == 0 {
                typ = HP_TRIG_SINGCORNER;
            } else if ps(0) != 0 && ps(1) != 0 && ps(2) == 0 {
                typ = HP_TRIG_SINGCORNER12;
            } else if ps(0) != 0 && ps(1) != 0 && ps(2) != 0 {
                typ = if dim == 2 { HP_TRIG_SINGCORNER123_2D } else { HP_TRIG_SINGCORNER123 };
            }
        } else if edge_sing[2] != 0 && edge_sing[0] == 0 && edge_sing[1] == 0 {
            let mut code = 0;
            if ps(0) > edge_sing[2] {
                code += 1;
            }
            if ps(1) > edge_sing[2] {
                code += 2;
            }
            if ps(2) != 0 {
                code += 4;
            }
            typ = [
                HP_TRIG_SINGEDGE,
                HP_TRIG_SINGEDGECORNER1,
                HP_TRIG_SINGEDGECORNER2,
                HP_TRIG_SINGEDGECORNER12,
                HP_TRIG_SINGEDGECORNER3,
                HP_TRIG_SINGEDGECORNER13,
                HP_TRIG_SINGEDGECORNER23,
                HP_TRIG_SINGEDGECORNER123,
            ][code];
        } else if edge_sing[2] != 0 && edge_sing[1] == 0 && edge_sing[0] != 0 {
            typ = if ps(2) <= edge_sing[0] {
                if ps(1) <= edge_sing[2] {
                    HP_TRIG_SINGEDGES
                } else {
                    HP_TRIG_SINGEDGES2
                }
            } else if ps(1) <= edge_sing[2] {
                HP_TRIG_SINGEDGES3
            } else {
                HP_TRIG_SINGEDGES23
            };
        } else if edge_sing[2] != 0 && edge_sing[1] != 0 && edge_sing[0] != 0 {
            typ = HP_TRIG_3SINGEDGES;
        }
        if typ != HP_NONE {
            break;
        }
    }
    el.pnums[..3].copy_from_slice(&pnums);
    typ
}

/// `ClassifyQuad`
fn classify_quad(el: &mut HpRefElement, s: &Singularities, dim: i32, fd: &FaceRegion) -> HpType {
    let mut typ = HP_NONE;
    let idx = el.index;
    for j in 1..=4usize {
        let q = |o: usize| el.pnum_mod(j + o);
        let mut ep1 = s.edgep(q(0));
        let mut ep2 = s.edgep(q(1));
        let mut ep3 = s.edgep(q(2));
        let mut ep4 = s.edgep(q(3));
        if dim == 2 {
            ep1 = s.epdom(idx, q(0));
            ep2 = s.epdom(idx, q(1));
            ep3 = s.epdom(idx, q(2));
            ep4 = s.epdom(idx, q(3));
        }
        let mut cp1 = s.corner(q(0));
        let mut cp2 = s.corner(q(1));
        let mut cp3 = s.corner(q(2));
        let mut cp4 = s.corner(q(3));
        ep1 |= cp1;
        ep2 |= cp2;
        ep3 |= cp3;
        ep4 |= cp4;
        // upstream's fourth point is PNumMod(j+4), the first
        let p = [q(0), q(1), q(2), q(4)];
        let (isedge1, isedge2, isedge3, isedge4);
        if dim == 3 {
            let marked = |a: PointIndex, b: PointIndex| {
                let i2 = sort2(a, b);
                s.surf_edges.get(&i2).is_some_and(|&v| v != fd.surfnr() + 1) && {
                    let fe = s.face_edges.get(&i2).copied().unwrap_or(0);
                    fe == -1 || fe == fd.domain_in() || fe == fd.domain_out()
                }
            };
            let mut e1 = s.is_edge(q(0), q(1));
            if marked(q(0), q(1)) {
                e1 = true;
                ep1 = true;
                ep2 = true;
            }
            let mut e2 = s.is_edge(q(1), q(2));
            if marked(q(1), q(2)) {
                e2 = true;
                ep2 = true;
                ep3 = true;
            }
            let mut e3 = s.is_edge(q(2), q(3));
            if marked(q(2), q(3)) {
                e3 = true;
                ep3 = true;
                ep4 = true;
            }
            let mut e4 = s.is_edge(q(3), q(4));
            if marked(q(3), q(4)) {
                e4 = true;
                ep4 = true;
                ep1 = true;
            }
            (isedge1, isedge2, isedge3, isedge4) = (e1, e2, e3, e4);
            let no_edges = |a: (PointIndex, PointIndex), b: (PointIndex, PointIndex)| {
                !s.is_edge_sorted(a.0, a.1) && !s.is_edge_sorted(b.0, b.1)
            };
            if ep1 && s.edgep(p[0]) && no_edges((p[0], p[1]), (p[0], p[3])) {
                cp1 = true;
            }
            if ep2 && s.edgep(p[1]) && no_edges((p[0], p[1]), (p[1], p[2])) {
                cp2 = true;
            }
            if ep3 && s.edgep(p[2]) && no_edges((p[2], p[1]), (p[3], p[2])) {
                cp3 = true;
            }
            if ep4 && s.edgep(p[3]) && no_edges((p[0], p[3]), (p[3], p[2])) {
                cp4 = true;
            }
        } else {
            isedge1 = s.is_edge_sorted(q(0), q(1));
            if isedge1 {
                ep1 = true;
                ep2 = true;
            }
            isedge2 = s.is_edge_sorted(q(1), q(2));
            if isedge2 {
                ep2 = true;
                ep3 = true;
            }
            isedge3 = s.is_edge_sorted(q(2), q(3));
            if isedge3 {
                ep3 = true;
                ep4 = true;
            }
            isedge4 = s.is_edge_sorted(q(3), q(4));
            if isedge4 {
                ep4 = true;
                ep1 = true;
            }
        }
        let b = i32::from;
        let sumcp = b(cp1) + b(cp2) + b(cp3) + b(cp4);
        let sumep = b(ep1) + b(ep2) + b(ep3) + b(ep4);
        let sumedge = b(isedge1) + b(isedge2) + b(isedge3) + b(isedge4);
        let set = |typ: &mut HpType, t: &[(bool, HpType)]| {
            for &(c, v) in t {
                if c {
                    *typ = v;
                }
            }
        };
        match sumedge {
            0 => match sumep {
                0 => typ = HP_QUAD,
                1 => {
                    if ep1 {
                        typ = HP_QUAD_SINGCORNER;
                    }
                }
                2 => set(&mut typ, &[(ep1 && ep2, HP_QUAD_0E_2VA), (ep1 && ep3, HP_QUAD_0E_2VB)]),
                3 => {
                    if !ep4 {
                        typ = HP_QUAD_0E_3V;
                    }
                }
                4 => typ = HP_QUAD_0E_4V,
                _ => {}
            },
            1 => {
                if isedge1 {
                    match b(cp1) + b(cp2) + b(ep3) + b(ep4) {
                        0 => typ = HP_QUAD_SINGEDGE,
                        1 => set(
                            &mut typ,
                            &[
                                (cp1, HP_QUAD_1E_1VA),
                                (cp2, HP_QUAD_1E_1VB),
                                (ep3, HP_QUAD_1E_1VC),
                                (ep4, HP_QUAD_1E_1VD),
                            ],
                        ),
                        2 => set(
                            &mut typ,
                            &[
                                (cp1 && cp2, HP_QUAD_1E_2VA),
                                (cp1 && ep3, HP_QUAD_1E_2VB),
                                (cp1 && ep4, HP_QUAD_1E_2VC),
                                (cp2 && ep3, HP_QUAD_1E_2VD),
                                (cp2 && ep4, HP_QUAD_1E_2VE),
                                (ep3 && ep4, HP_QUAD_1E_2VF),
                            ],
                        ),
                        3 => set(
                            &mut typ,
                            &[
                                (cp1 && cp2 && ep3, HP_QUAD_1E_3VA),
                                (cp1 && cp2 && ep4, HP_QUAD_1E_3VB),
                                (cp1 && ep3 && ep4, HP_QUAD_1E_3VC),
                                (cp2 && ep3 && ep4, HP_QUAD_1E_3VD),
                            ],
                        ),
                        4 => typ = HP_QUAD_1E_4V,
                        _ => {}
                    }
                }
            }
            2 => {
                if isedge1 && isedge4 {
                    set(
                        &mut typ,
                        &[
                            (!cp2 && !ep3 && !cp4, HP_QUAD_2E),
                            (cp2 && !ep3 && !cp4, HP_QUAD_2E_1VA),
                            (!cp2 && ep3 && !cp4, HP_QUAD_2E_1VB),
                            (!cp2 && !ep3 && cp4, HP_QUAD_2E_1VC),
                            (cp2 && ep3 && !cp4, HP_QUAD_2E_2VA),
                            (cp2 && !ep3 && cp4, HP_QUAD_2E_2VB),
                            (!cp2 && ep3 && cp4, HP_QUAD_2E_2VC),
                            (cp2 && ep3 && cp4, HP_QUAD_2E_3V),
                        ],
                    );
                }
                if isedge1 && isedge3 {
                    match sumcp {
                        0 => typ = HP_QUAD_2EB_0V,
                        1 => set(&mut typ, &[(cp1, HP_QUAD_2EB_1VA), (cp2, HP_QUAD_2EB_1VB)]),
                        2 => set(
                            &mut typ,
                            &[
                                (cp1 && cp2, HP_QUAD_2EB_2VA),
                                (cp1 && cp3, HP_QUAD_2EB_2VB),
                                (cp1 && cp4, HP_QUAD_2EB_2VC),
                                (cp2 && cp4, HP_QUAD_2EB_2VD),
                            ],
                        ),
                        3 => {
                            set(&mut typ, &[(cp1 && cp2 && cp3, HP_QUAD_2EB_3VA), (cp1 && cp2 && cp4, HP_QUAD_2EB_3VB)])
                        }
                        4 => typ = HP_QUAD_2EB_4V,
                        _ => {}
                    }
                }
            }
            3 => {
                if isedge1 && isedge2 && isedge4 {
                    set(
                        &mut typ,
                        &[
                            (!cp3 && !cp4, HP_QUAD_3E),
                            (cp3 && !cp4, HP_QUAD_3E_3VA),
                            (!cp3 && cp4, HP_QUAD_3E_3VB),
                            (cp3 && cp4, HP_QUAD_3E_4V),
                        ],
                    );
                }
            }
            4 => typ = HP_QUAD_4E,
            _ => {}
        }
        if typ != HP_NONE {
            let pn = [q(0), q(1), q(2), q(3)];
            el.pnums[..4].copy_from_slice(&pn);
            break;
        }
    }
    typ
}

/// `ClassifyHex`: only the plain hex and singular faces; other cases are
/// refinement dummies upstream.
fn classify_hex(el: &mut HpRefElement, s: &Singularities) -> HpType {
    let mut typ = HP_NONE;
    let idx = el.index;
    let index = [[0, 1], [1, 0], [2, 4], [4, 2], [3, 5], [5, 3]];
    let elfaces = ElementType::Hex.faces();
    let eledges = ElementType::Hex.edges();
    let mut p = [0i32; 8];
    'outer: for m in 0..6 {
        for j in 0..4i32 {
            if typ != HP_NONE {
                break 'outer;
            }
            let mut face_sing = [0i32; 6];
            let (mut spoint, mut sface, mut sedge) = (0, 0, 0);
            for l in 0..4i32 {
                // upstream indexes the face with (4-j-l)%4, negative for
                // j >= 2: the entries of the face before it
                let flat = index[m][0] as i32 * 4 + (4 - j - l) % 4;
                let flat = if flat >= 0 { flat } else { flat.rem_euclid(4) };
                p[l as usize] = elfaces[(flat / 4) as usize][(flat % 4) as usize] + 1;
                p[(l + 4) as usize] = elfaces[index[m][1]][((j + l) % 4) as usize] + 1;
            }
            for l in 0..8 {
                if s.corner(el.pnum(p[l])) {
                    spoint += 1;
                }
            }
            for k in 0..12 {
                let (a, b) = (el.pnum(p[eledges[k][0] as usize]), el.pnum(p[eledges[k][1] as usize]));
                if s.is_edge_sorted(a, b) {
                    sedge += 1;
                }
            }
            for k in 0..6 {
                let f = elfaces[k];
                let q = |i: usize| el.pnums[(p[f[i] as usize] - 1) as usize];
                let i3 = sort4_3([q(0), q(1), q(2), q(3)]);
                if let Some(&domnr) = s.faces.get(&i3) {
                    if domnr == -1 || domnr == idx {
                        face_sing[k] = 1;
                        sface += 1;
                    }
                }
            }
            if sface == 0 && sedge == 0 && spoint == 0 {
                typ = HP_HEX;
            }
            if sedge == 0 && spoint == 0 {
                if face_sing[0] != 0 && face_sing[2] != 0 && sface == 2 {
                    typ = HP_HEX_1FA_1FB_0E_0V;
                }
                if face_sing[0] != 0 && sface == 1 {
                    typ = HP_HEX_1F_0E_0V;
                }
            }
            el.typ = typ;
            if typ != HP_NONE {
                let old = el.pnums;
                for l in 0..8 {
                    el.pnums[l] = old[(p[l] - 1) as usize];
                }
                break 'outer;
            }
        }
    }
    typ
}

/// `ClassifyHex7`: by its singular bottom or top face.
fn classify_hex7(el: &mut HpRefElement, s: &Singularities) -> HpType {
    let p = el.pnums;
    let fbot = sort4_3([p[0], p[1], p[2], p[3]]);
    let ftop = sort3([p[4], p[5], p[6]]);
    el.typ = if s.faces.contains_key(&fbot) {
        HP_HEX7_1FA
    } else if s.faces.contains_key(&ftop) {
        HP_HEX7_1FB
    } else {
        HP_HEX7
    };
    el.typ
}

/// `ClassifySegm`
fn classify_segm(hpel: &mut HpRefElement, s: &Singularities) -> HpType {
    let (a, b) = (hpel.pnums[0], hpel.pnums[1]);
    let mut cp1 = s.corner(a);
    let mut cp2 = s.corner(b);
    let used = s.is_edge_sorted(a, b);
    let fused = s.face_edge(a, b).is_some();
    if !used {
        cp1 = s.edgep(a);
        cp2 = s.edgep(b);
    }
    if !used && !fused {
        if s.facep(a) != 0 {
            cp1 = true;
        }
        if s.facep(b) != 0 {
            cp2 = true;
        }
    }
    if used && !fused {
        if s.facep(a) != 0 {
            cp1 = true;
        }
        if s.facep(b) != 0 {
            cp2 = true;
        }
    }
    hpel.typ = match (cp1, cp2) {
        (false, false) => HP_SEGM,
        (true, false) => HP_SEGM_SINGCORNERL,
        (false, true) => HP_SEGM_SINGCORNERR,
        (true, true) => HP_SEGM_SINGCORNERS,
    };
    hpel.typ
}

/// `ClassifyPyramid`: the counts accumulate over the rotations, like
/// upstream.
fn classify_pyramid(el: &mut HpRefElement, s: &Singularities) -> HpType {
    let mut typ = HP_NONE;
    let idx = el.index;
    let elfaces = ElementType::Pyramid.faces();
    let eledges = ElementType::Pyramid.edges();
    let mut point_sing = [0i32; 5];
    let mut face_sing = [0i32; 5];
    let mut edge_sing = [0i32; 8];
    let (mut spoint, mut sedge, mut sface) = (0, 0, 0);
    for m in 0..4usize {
        if typ != HP_NONE {
            break;
        }
        let p = [m % 4, m % 4 + 1, m % 4 + 2, m % 4 + 3, 4];
        let pn = |i: usize| el.pnums[i];
        for l in 0..5 {
            let q = pn(p[l]);
            if s.corner(q) {
                point_sing[l] = 3;
            } else if s.edgep(q) {
                point_sing[l] = 2;
            } else if q.is_valid() && (s.facep(q) == -1 || s.facep(q) == idx) {
                point_sing[l] = 1;
            }
            spoint += point_sing[l];
        }
        for k in 0..8 {
            let (a, b) = (pn(p[eledges[k][0] as usize]), pn(p[eledges[k][1] as usize]));
            edge_sing[k] = if s.is_edge_sorted(a, b) { 2 } else { i32::from(s.face_edge(a, b).is_some()) };
            sedge += edge_sing[k];
        }
        for k in 0..5 {
            let f = elfaces[k];
            let q = |i: usize| pn(p[f[i] as usize]);
            let i3 = if k < 4 { sort3([q(0), q(1), q(2)]) } else { sort4_3([q(0), q(1), q(2), q(3)]) };
            if let Some(&domnr) = s.faces.get(&i3) {
                if domnr == -1 || domnr == idx {
                    face_sing[k] = 1;
                }
            }
            sface += face_sing[k];
        }
        if sface == 0 && spoint == 0 && sedge == 0 {
            return HP_PYRAMID;
        }
        if sface == 0 && sedge == 0 && point_sing[p[0]] == spoint {
            typ = HP_PYRAMID_0E_1V;
        }
        if sface == 0 && edge_sing[0] + edge_sing[2] == sedge && spoint == point_sing[0] + point_sing[1] + point_sing[3]
        {
            typ = HP_PYRAMID_EDGES;
        }
        if sface != 0 && sface == face_sing[0] && spoint == point_sing[4] + 2 {
            typ = if point_sing[4] == 1 { HP_PYRAMID_1FB_0E_0V } else { HP_PYRAMID_1FB_0E_1VA };
        }
        if typ != HP_NONE {
            let old = el.pnums;
            for l in 0..5 {
                el.pnums[l] = old[p[l]];
            }
            el.typ = typ;
            break;
        }
    }
    typ
}
