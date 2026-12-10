//! Mesh-wide analysis and editing from `meshclass.cpp` that the meshing
//! pipeline itself does not use: quality statistics, orientation checks,
//! splitting into tetrahedra, connected parts, sub-meshes, periodic and
//! consistent identification, and the incidence of regions.

use std::collections::{BTreeSet, HashSet};

use netgen_gprim::math::acos;
use netgen_gprim::{dist, Point3, Transformation, Vec3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::{ElementIndex, FaceRegionIndex, PointIndex, VolumeRegionIndex};
use netgen_mesh::meshtopology::TopologyOptions;
use netgen_mesh::region::FaceRegion;
use netgen_mesh::{Element, Element2d, ElementType, Mesh, PointType};

use crate::meshtool::{calc_bad, calc_tet_badness};
use crate::params::MeshingParameters;
use crate::refine::identification_representatives;
use netgen_gprim::math::libm;

fn point(mesh: &Mesh, pi: PointIndex) -> Point3 {
    *mesh.points()[pi.idx().expect("invalid point")].point()
}

/// The mean length of the sides of the surface elements on face `surfnr`,
/// or on all faces for 0 (`AverageH`). Upstream takes three sides of each
/// element (all of a triangle's, the first three of a quadrilateral's).
pub fn average_h(mesh: &Mesh, surfnr: i32) -> f64 {
    let mut hsum = 0.0;
    let mut n = 0;
    for el in mesh.surface_elements() {
        if surfnr == 0 || el.index().nr1() == surfnr {
            let p = el.pnums();
            for j in 0..3 {
                hsum += dist(&point(mesh, p[j]), &point(mesh, p[(j + 1) % p.len()]));
                n += 1;
            }
        }
    }
    hsum / f64::from(n)
}

/// Flags the volume elements with a negative Jacobian determinant at one
/// of their integration points as bad (`CheckVolumeMesh`); returns their
/// numbers.
pub fn check_volume_mesh(mesh: &mut Mesh) -> Vec<ElementIndex> {
    let mut bad = Vec::new();
    for i in 0..mesh.volume_elements().len() {
        let dets = mesh.volume_elements()[i].transformation_dets(mesh.points());
        let badel = dets.iter().any(|&d| d < 0.0);
        mesh.volume_elements_raw_mut()[i].flags.badel = badel;
        if badel {
            bad.push(ElementIndex::from_usize(i));
        }
    }
    bad
}

/// The number of quality classes of [`calc_total_bad`].
pub const N_QUALITY_CLASSES: usize = 20;

/// The summed badness of the volume elements, each to the power
/// `1/opterrpow`, and how many fall into each of the 20 quality classes
/// (`CalcTotalBad`, `tets_in_qualclass`).
pub fn calc_total_bad(mesh: &Mesh, mp: &MeshingParameters) -> (f64, [i32; N_QUALITY_CLASSES]) {
    let mut sum = 0.0;
    let mut classes = [0; N_QUALITY_CLASSES];
    let teterrpow = mp.opterrpow;
    for el in mesh.volume_elements() {
        let bad = calc_bad(mesh.points(), el, 0.0, mp).max(1e-10);
        let elbad = if teterrpow == 1.0 {
            bad
        } else if teterrpow == 2.0 {
            bad.sqrt()
        } else {
            libm::pow(bad, 1.0 / teterrpow)
        };
        let qualclass = ((N_QUALITY_CLASSES as f64 / elbad + 1.0) as i32).clamp(1, N_QUALITY_CLASSES as i32);
        classes[qualclass as usize - 1] += 1;
        sum += elbad;
    }
    (sum, classes)
}

/// The badness of tetrahedron `eli` (1-based) without mesh size
/// (`ElementError`).
pub fn element_error(mesh: &Mesh, eli: i32, mp: &MeshingParameters) -> f64 {
    let el = &mesh.volume_elements()[eli as usize - 1];
    let p = |i: usize| point(mesh, el.pnums()[i]);
    calc_tet_badness(&p(0), &p(1), &p(2), &p(3), -1.0, mp)
}

/// The extreme angles of the tetrahedra, in degrees: between the faces at
/// each edge and inside the faces (`CalcMinMaxAngle`). Flags tetrahedra
/// that are inverted, illegal or have an angle above `badellimit` as bad.
/// Returns `[face min, face max, dihedral min, dihedral max]`.
///
/// Upstream measures the "face" angles on the first three points of the
/// element for each of its four faces, so they are the angles of face 4
/// only; this is reproduced.
pub fn calc_min_max_angle(mesh: &mut Mesh, badellimit: f64) -> [f64; 4] {
    let (mut phimax, mut phimin) = (0.0f64, 10.0f64);
    let (mut facephimax, mut facephimin) = (0.0f64, 10.0f64);
    let deg = 180.0 / std::f64::consts::PI;
    for i in 0..mesh.volume_elements().len() {
        let ei = ElementIndex::from_usize(i);
        if mesh.volume_elements()[i].typ() != ElementType::Tet {
            mesh.volume_elements_raw_mut()[i].flags.badel = false;
            continue;
        }
        let mut badel = mesh.volume_elements()[i].volume(mesh.points()) < 0.0;
        if !mesh.legal_tet_at(ei) {
            badel = true;
        }
        let el = mesh.volume_elements()[i];
        let p = |k: usize| point(mesh, el.pnums()[k - 1]);
        for lpi1 in 1..=3 {
            for lpi2 in lpi1 + 1..=4 {
                let mut lpi3 = 1;
                while lpi3 == lpi1 || lpi3 == lpi2 {
                    lpi3 += 1;
                }
                let lpi4 = 10 - lpi1 - lpi2 - lpi3;
                let (p1, p2, p3, p4) = (p(lpi1), p(lpi2), p(lpi3), p(lpi4));
                let mut n: Vec3 = p2 - p1;
                let len = n.length();
                for c in 0..3 {
                    n[c] /= len;
                }
                let mut v1: Vec3 = p3 - p1;
                let mut v2: Vec3 = p4 - p1;
                let (d1, d2) = (n * v1, n * v2);
                for c in 0..3 {
                    v1[c] -= d1 * n[c];
                    v2[c] -= d2 * n[c];
                }
                let phi = acos((v1 * v2) / (v1.length() * v2.length()));
                phimax = phimax.max(phi);
                if phi < phimin {
                    phimin = phi;
                }
                if deg * phi > badellimit {
                    badel = true;
                }
            }
        }
        for _ in 1..=4 {
            for lpi1 in 1..=3 {
                let lpi2 = lpi1 % 3 + 1;
                let lpi3 = lpi2 % 3 + 1;
                let (p1, p2, p3) = (p(lpi1), p(lpi2), p(lpi3));
                let v1: Vec3 = p2 - p1;
                let v2: Vec3 = p3 - p1;
                let phi = acos((v1 * v2) / (v1.length() * v2.length()));
                if phi > facephimax {
                    facephimax = phi;
                }
                if phi < facephimin {
                    facephimin = phi;
                }
                if deg * phi > badellimit {
                    badel = true;
                }
            }
        }
        mesh.volume_elements_raw_mut()[i].flags.badel = badel;
    }
    if mesh.volume_elements().is_empty() {
        phimin = 0.0;
        phimax = 0.0;
        facephimin = 0.0;
        facephimax = 0.0;
    }
    [deg * facephimin, deg * facephimax, deg * phimin, deg * phimax]
}

/// Are all surface elements (of face `faceindex`, or all for 0) triangles?
/// (`PureTrigMesh`)
pub fn pure_trig_mesh(mesh: &Mesh, faceindex: i32) -> bool {
    mesh.surface_elements().iter().all(|el| (faceindex != 0 && el.index().nr1() != faceindex) || el.np() == 3)
}

/// Are all volume elements tetrahedra? (`PureTetMesh`)
pub fn pure_tet_mesh(mesh: &Mesh) -> bool {
    mesh.volume_elements().iter().all(|el| el.np() == 4)
}

/// Marks the points as fixed (`FixPoints`); does nothing if `fixpoints`
/// does not have one entry per point.
pub fn fix_points(mesh: &mut Mesh, fixpoints: &[bool]) {
    if fixpoints.len() != mesh.points().len() {
        return;
    }
    for (p, &fix) in mesh.points_mut().iter_mut().zip(fixpoints) {
        if fix {
            p.set_typ(PointType::Fixed);
        }
    }
}

/// Orients the triangles of each connected part of the surface like the
/// first one of that part, flipping those whose edges run the same way as
/// a neighbour's (`SurfaceMeshOrientation`).
pub fn surface_mesh_orientation(mesh: &mut Mesh) {
    let nse = mesh.surface_elements().len();
    if nse == 0 {
        return;
    }
    let mut used = vec![false; nse];
    let mut edges: HashSet<(PointIndex, PointIndex)> = HashSet::new();
    let add_edges = |edges: &mut HashSet<_>, p: &[PointIndex]| {
        for j in 0..3 {
            edges.insert((p[j], p[(j + 1) % 3]));
        }
    };
    add_edges(&mut edges, mesh.surface_elements()[0].pnums());
    used[0] = true;
    loop {
        loop {
            let mut changed = false;
            for i in 0..nse {
                if used[i] {
                    continue;
                }
                let el = mesh.surface_elements_raw_mut()[i].pnums_mut();
                let (mut found, mut foundrev) = (false, false);
                for j in 0..3 {
                    let (a, b) = (el[j], el[(j + 1) % 3]);
                    if edges.contains(&(a, b)) {
                        foundrev = true;
                    }
                    if edges.contains(&(b, a)) {
                        found = true;
                    }
                }
                if found || foundrev {
                    if foundrev {
                        el.swap(1, 2);
                    }
                    changed = true;
                    add_edges(&mut edges, el);
                    used[i] = true;
                }
            }
            if !changed {
                break;
            }
        }
        match used.iter().position(|&u| !u) {
            Some(i) => {
                add_edges(&mut edges, mesh.surface_elements()[i].pnums());
                used[i] = true;
            }
            None => break,
        }
    }
}

fn min2(a: PointIndex, b: PointIndex) -> PointIndex {
    a.min(b)
}

fn has_duplicates(p: &[PointIndex]) -> bool {
    (0..p.len()).any(|k| (k + 1..p.len()).any(|l| p[k] == p[l]))
}

fn new_element(typ: ElementType, pnums: impl IntoIterator<Item = PointIndex>, index: VolumeRegionIndex) -> Element {
    let mut nel = Element::new(typ).expect("element type");
    for (d, s) in nel.pnums_mut().iter_mut().zip(pnums) {
        *d = s;
    }
    nel.set_index(index);
    nel
}

/// Splits prisms, hexahedra and pyramids into tetrahedra and quadrilateral
/// surface elements into triangles along the diagonals at their smallest
/// point numbers, then orients the tetrahedra (`Split2Tets`). Hexahedra
/// become prisms first where they can.
///
/// Replaced elements are assigned directly, as upstream, so the per-face
/// surface element lists are not updated.
pub fn split2tets(mesh: &mut Mesh) {
    let mut has_prisms = false;
    let oldne = mesh.volume_elements().len();
    let np = mesh.points().len();
    for i in 0..oldne {
        let mut el = mesh.volume_elements()[i];
        let index = el.index();
        let put = |mesh: &mut Mesh, first: &mut bool, nel: Element| {
            if *first {
                mesh.volume_elements_raw_mut()[i] = nel;
                *first = false;
            } else {
                mesh.add_volume_element(nel);
            }
        };
        match el.typ() {
            ElementType::Prism => {
                let p = el.pnums_mut();
                let mut minpi = 0;
                let mut minpnum = PointIndex::from_usize(np);
                for j in 0..6 {
                    if p[j] < minpnum {
                        minpnum = p[j];
                        minpi = j + 1;
                    }
                }
                if minpi >= 4 {
                    for j in 0..3 {
                        p.swap(j, j + 3);
                    }
                    minpi -= 3;
                }
                while minpi > 1 {
                    for j in [0, 3] {
                        p[j..j + 3].rotate_left(1);
                    }
                    minpi -= 1;
                }
                const NTETS: [[usize; 12]; 2] =
                    [[1, 4, 5, 6, 1, 2, 3, 6, 1, 2, 5, 6], [1, 4, 5, 6, 1, 2, 3, 5, 3, 1, 5, 6]];
                let t = if min2(p[1], p[5]) < min2(p[2], p[4]) { &NTETS[0] } else { &NTETS[1] };
                let mut first = true;
                for j in 0..3 {
                    let nel = new_element(ElementType::Tet, (0..4).map(|k| p[t[4 * j + k] - 1]), index);
                    if !has_duplicates(nel.pnums()) {
                        put(mesh, &mut first, nel);
                    }
                }
            }
            ElementType::Hex => {
                let p = el.pnums_mut();
                let mut minpi = 0;
                let mut minpnum = PointIndex::from_usize(np);
                for j in 0..8 {
                    if p[j] < minpnum {
                        minpnum = p[j];
                        minpi = j + 1;
                    }
                }
                if minpi >= 5 {
                    for j in 0..4 {
                        p.swap(j, j + 4);
                    }
                    minpi -= 4;
                }
                while minpi > 1 {
                    for j in [0, 4] {
                        p[j..j + 4].rotate_left(1);
                    }
                    minpi -= 1;
                }
                const TO_PRISMS: [[usize; 12]; 3] = [
                    [0, 1, 2, 4, 5, 6, 0, 2, 3, 4, 6, 7],
                    [0, 1, 5, 3, 2, 6, 0, 5, 4, 3, 6, 7],
                    [0, 7, 4, 1, 6, 5, 0, 3, 7, 1, 2, 6],
                ];
                let t = if min2(p[4], p[6]) < min2(p[5], p[7]) {
                    Some(&TO_PRISMS[0])
                } else if min2(p[3], p[6]) < min2(p[2], p[7]) {
                    Some(&TO_PRISMS[1])
                } else if min2(p[1], p[6]) < min2(p[2], p[5]) {
                    Some(&TO_PRISMS[2])
                } else {
                    None
                };
                let mut first = true;
                if let Some(t) = t {
                    has_prisms = true;
                    for j in 0..2 {
                        put(mesh, &mut first, new_element(ElementType::Prism, (0..6).map(|k| p[t[6 * j + k]]), index));
                    }
                } else {
                    const TO_TETS: [usize; 20] = [1, 2, 0, 5, 3, 0, 2, 7, 4, 5, 7, 0, 6, 7, 5, 2, 0, 2, 7, 5];
                    for j in 0..5 {
                        put(
                            mesh,
                            &mut first,
                            new_element(ElementType::Tet, (0..4).map(|k| p[TO_TETS[4 * j + k]]), index),
                        );
                    }
                }
            }
            ElementType::Pyramid => {
                let p = el.pnums();
                const NTETS: [[usize; 8]; 2] = [[1, 2, 3, 5, 1, 3, 4, 5], [1, 2, 4, 5, 4, 2, 3, 5]];
                let t = if min2(p[0], p[2]) < min2(p[1], p[3]) { &NTETS[0] } else { &NTETS[1] };
                let mut first = true;
                for j in 0..2 {
                    let nel = new_element(ElementType::Tet, (0..4).map(|k| p[t[4 * j + k] - 1]), index);
                    if !has_duplicates(nel.pnums()) {
                        put(mesh, &mut first, nel);
                    }
                }
            }
            _ => {}
        }
    }
    for i in 0..mesh.surface_elements().len() {
        let el = mesh.surface_elements()[i];
        if el.np() != 4 {
            continue;
        }
        let p = el.pnums();
        const NTRIS: [[usize; 6]; 2] = [[1, 2, 3, 1, 3, 4], [1, 2, 4, 4, 2, 3]];
        let t = if min2(p[0], p[2]) < min2(p[1], p[3]) { &NTRIS[0] } else { &NTRIS[1] };
        let mut first = true;
        for j in 0..2 {
            let mut nel = Element2d::from_np(3).expect("triangle");
            for k in 0..3 {
                let s = t[3 * j + k] - 1;
                nel.pnums_mut()[k] = p[s];
                nel.geominfo_mut()[k] = el.geominfo()[s];
            }
            nel.set_index(el.index());
            if !has_duplicates(nel.pnums()) {
                if first {
                    mesh.surface_elements_raw_mut()[i] = nel;
                    first = false;
                } else {
                    mesh.add_surface_element(nel);
                }
            }
        }
    }
    if has_prisms {
        split2tets(mesh);
    } else {
        for i in 0..mesh.volume_elements().len() {
            let p = mesh.volume_elements()[i].pnums();
            let (p1, p2, p3, p4) = (point(mesh, p[0]), point(mesh, p[1]), point(mesh, p[2]), point(mesh, p[3]));
            let vol = (p2 - p1) * (p3 - p1).cross(&(p4 - p1));
            if vol > 0.0 {
                mesh.volume_elements_raw_mut()[i].pnums_mut().swap(2, 3);
            }
        }
    }
}

/// Numbers the connected parts of the mesh: each part's surface and volume
/// elements get the part number as face and domain index
/// (`SplitIntoParts`), and the face descriptors are replaced by one per
/// part, plus one more as upstream. Elements are treated as triangles and
/// tetrahedra (their first three or four points), as upstream.
pub fn split_into_parts(mesh: &mut Mesh) {
    let nse = mesh.surface_elements().len();
    let ne = mesh.volume_elements().len();
    let mut surfused = vec![false; nse];
    let mut dom = 0;
    loop {
        dom += 1;
        let mut pused = vec![false; mesh.points().len()];
        let Some(start) = surfused.iter().position(|&u| !u) else { break };
        mesh.surface_elements_raw_mut()[start].set_index(FaceRegionIndex::from_nr1(dom));
        for &p in &mesh.surface_elements()[start].pnums()[..3] {
            pused[p.idx().expect("point")] = true;
        }
        surfused[start] = true;
        loop {
            let mut change = false;
            for i in 0..nse {
                let p: Vec<usize> =
                    mesh.surface_elements()[i].pnums()[..3].iter().map(|p| p.idx().expect("point")).collect();
                let is = p.iter().any(|&q| pused[q]);
                let isnot = p.iter().any(|&q| !pused[q]);
                if is && isnot {
                    change = true;
                    for &q in &p {
                        pused[q] = true;
                    }
                }
                if is && !surfused[i] {
                    surfused[i] = true;
                    mesh.surface_elements_raw_mut()[i].set_index(FaceRegionIndex::from_nr1(dom));
                }
            }
            for i in 0..ne {
                let p: Vec<usize> =
                    mesh.volume_elements()[i].pnums()[..4].iter().map(|p| p.idx().expect("point")).collect();
                let is = p.iter().any(|&q| pused[q]);
                let isnot = p.iter().any(|&q| !pused[q]);
                if is && isnot {
                    change = true;
                    for &q in &p {
                        pused[q] = true;
                    }
                }
                if is {
                    mesh.volume_elements_raw_mut()[i].set_index(VolumeRegionIndex::from_nr1(dom));
                }
            }
            if !change {
                break;
            }
        }
    }
    mesh.clear_face_descriptors();
    for i in 1..=dom {
        mesh.add_face_descriptor(FaceRegion::new(0, i, 0, 0));
    }
    mesh.calc_surfaces_of_node();
}

/// Identifies each point of the boundary named `s1` periodically with the
/// first point within `point_tolerance` of its image under `mapping`
/// (`IdentifyPeriodicBoundaries`); a negative tolerance means `1e-8` times
/// the diagonal of the bounding box. Returns the identification number.
///
/// Upstream's loop over the boundary elements shadows the identification
/// number, so each pair is added under the (0-based) number of the surface
/// element (segment in 2D) it was found on, and only the returned number
/// gets the periodic type; this is reproduced.
///
/// # Errors
///
/// If a mapped point has no partner.
pub fn identify_periodic_boundaries(
    mesh: &mut Mesh,
    id_name: &str,
    s1: &str,
    mapping: &Transformation<3>,
    mut point_tolerance: f64,
) -> Result<i32, String> {
    let nr = mesh.identifications_mut().nr_of_name(id_name);
    mesh.identifications_mut().set_type(nr, IdType::PERIODIC);
    if point_tolerance < 0.0 {
        let (pmin, pmax) = mesh.get_box(-1);
        point_tolerance = 1e-8 * (pmax - pmin).length();
    }
    let mut identified = HashSet::new();
    let dim3 = mesh.dimension() == 3;
    let nse = if dim3 { mesh.surface_elements().len() } else { mesh.segments().len() };
    for i in 0..nse {
        let (name, pnums): (&str, Vec<PointIndex>) = if dim3 {
            let el = &mesh.surface_elements()[i];
            (mesh.region_name(2, el.index().nr1()), el.pnums().to_vec())
        } else {
            let seg = &mesh.segments()[i];
            (mesh.region_name(1, seg.index().nr1()), seg.pnums().to_vec())
        };
        if name != s1 {
            continue;
        }
        for pi in pnums {
            if identified.contains(&pi) {
                continue;
            }
            let mapped = mapping.apply(&point(mesh, pi));
            let other =
                (0..mesh.points().len()).find(|&o| (mapped - *mesh.points()[o].point()).length() < point_tolerance);
            match other {
                Some(o) => {
                    identified.insert(pi);
                    mesh.identifications_mut().add(pi, PointIndex::from_usize(o), i as i32);
                }
                None => {
                    return Err(format!(
                        "Did not find mapped point with nr {}, are you sure your mesh is periodic?",
                        pi.nr1()
                    ))
                }
            }
        }
    }
    Ok(nr)
}

/// Renumbers the points so that identified points follow each other
/// (sorted by periodic class, then by class with layers, then by number)
/// (`ConsistentIdentificationOrdering`). Upstream refuses refined, curved
/// and distributed meshes; this is the caller's responsibility here.
pub fn consistent_identification_ordering(mesh: &mut Mesh) {
    let rep = identification_representatives(mesh, false);
    let repc = identification_representatives(mesh, true);
    let np = mesh.points().len();
    let mut order: Vec<usize> = (0..np).collect();
    order.sort_by_key(|&a| (repc[a], rep[a], a));
    if order.iter().enumerate().all(|(i, &o)| i == o) {
        return;
    }
    let mut op2np = vec![PointIndex::INVALID; np];
    for (i, &o) in order.iter().enumerate() {
        op2np[o] = PointIndex::from_usize(i);
    }
    let map = |p: &mut PointIndex| *p = op2np[p.idx().expect("point")];
    let hpoints = mesh.points().to_vec();
    for (pi, p) in hpoints.into_iter().enumerate() {
        mesh.points_mut()[op2np[pi].idx().expect("point")] = p;
    }
    for el in mesh.volume_elements_raw_mut() {
        el.pnums_mut().iter_mut().for_each(map);
    }
    for el in mesh.surface_elements_raw_mut() {
        el.pnums_mut().iter_mut().for_each(map);
    }
    for seg in mesh.segments_mut() {
        for j in 0..seg.np() {
            map(&mut seg[j]);
        }
    }
    for pe in &mut mesh.pointelements {
        map(&mut pe.pnum);
    }
    mesh.identifications_mut().map_points(&op2np);
    mesh.calc_surfaces_of_node();
    mesh.compute_nvertices();
    mesh.clear_topology();
}

/// For each pair of dimensions `(i, j)`, `i != j`, the sorted regions of
/// dimension `j` incident to each region of dimension `i`: shared vertices
/// (point elements), edges (segments) and faces (surface elements)
/// (`GetRegionIncidence`). Builds the mesh topology it needs.
pub fn region_incidence(mesh: &mut Mesh) -> [[Vec<Vec<i32>>; 4]; 4] {
    let dim = mesh.dimension();
    let top = mesh.build_topology(TopologyOptions::default());
    let mut nreg: [usize; 4] = [0, 1, 2, 3].map(|d| mesh.n_regions(d));
    let mut count = |d: usize, idx: Option<usize>| {
        if let Some(i) = idx {
            nreg[d] = nreg[d].max(i + 1);
        }
    };
    for el in &mesh.pointelements {
        count(0, el.index.idx());
    }
    for seg in mesh.segments() {
        count(1, seg.index().idx());
    }
    for el in mesh.surface_elements() {
        count(2, el.index().idx());
    }
    for el in mesh.volume_elements() {
        count(3, el.index().idx());
    }
    let mut vert2reg = vec![Vec::new(); mesh.points().len()];
    for el in &mesh.pointelements {
        if let Some(r) = el.index.idx() {
            vert2reg[el.pnum.idx().expect("point")].push(r as i32);
        }
    }
    let nedges = if dim >= 2 { top.n_edges() } else { 0 };
    let mut edge2reg = vec![Vec::new(); nedges];
    if nedges > 0 {
        for (si, seg) in mesh.segments().iter().enumerate() {
            if let (Some(r), Some(e)) = (seg.index().idx(), top.segment_edge(si)) {
                edge2reg[e].push(r as i32);
            }
        }
    }
    let nfaces = if dim == 3 { top.n_faces() } else { 0 };
    let mut face2reg = vec![Vec::new(); nfaces];
    if nfaces > 0 {
        for (sei, el) in mesh.surface_elements().iter().enumerate() {
            if let (Some(r), Some(f)) = (el.index().idx(), top.surface_element_face(sei)) {
                face2reg[f].push(r as i32);
            }
        }
    }
    let mut inc: Vec<Vec<Vec<BTreeSet<i32>>>> =
        (0..4).map(|i| (0..4).map(|_| vec![BTreeSet::new(); nreg[i]]).collect()).collect();
    let mut add = |dh: usize, rh: i32, dl: usize, rls: &[i32]| {
        for &rl in rls {
            inc[dh][dl][rh as usize].insert(rl);
            inc[dl][dh][rl as usize].insert(rh);
        }
    };
    for seg in mesh.segments() {
        let Some(r) = seg.index().idx() else { continue };
        for v in seg.vertices() {
            add(1, r as i32, 0, &vert2reg[v.idx().expect("point")]);
        }
    }
    for (sei, el) in mesh.surface_elements().iter().enumerate() {
        let Some(r) = el.index().idx() else { continue };
        for v in el.vertices() {
            add(2, r as i32, 0, &vert2reg[v.idx().expect("point")]);
        }
        if nedges > 0 {
            for e in top.surface_element_edges(sei).iter().flatten() {
                add(2, r as i32, 1, &edge2reg[*e]);
            }
        }
    }
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        let Some(r) = el.index().idx() else { continue };
        for v in el.vertices() {
            add(3, r as i32, 0, &vert2reg[v.idx().expect("point")]);
        }
        if nedges > 0 {
            for e in top.element_edges(ei).iter().flatten() {
                add(3, r as i32, 1, &edge2reg[*e]);
            }
        }
        if nfaces > 0 {
            for f in top.element_faces(ei).iter().flatten() {
                add(3, r as i32, 2, &face2reg[*f]);
            }
        }
    }
    std::array::from_fn(|i| std::array::from_fn(|j| inc[i][j].iter().map(|s| s.iter().copied().collect()).collect()))
}

/// The part of the mesh in the domains whose names match `domains` and on
/// the boundaries whose names match `faces` (whole-string regular
/// expressions), with the faces of the kept domains (`GetSubMesh`). In 2D
/// `faces` selects the domains (face descriptors) by material.
///
/// Upstream keeps the surface elements whose face descriptor number is the
/// boundary condition number of a selected face descriptor; this is
/// reproduced.
///
/// # Errors
///
/// If a pattern is not a valid regular expression.
pub fn get_sub_mesh(mesh: &Mesh, domains: &str, faces: &str) -> Result<Mesh, regex::Error> {
    let mut sub = mesh.clone();
    let regex_faces = regex::Regex::new(&format!("^(?:{faces})$"))?;
    let regex_domains = regex::Regex::new(&format!("^(?:{domains})$"))?;
    let ndomains = mesh.n_domains();
    let nfaces = mesh.nfd();
    let mut keep_point = vec![false; mesh.points().len()];
    let mut keep_face = vec![false; nfaces + 1];
    let mut keep_domain = vec![false; ndomains as usize + 1];
    let fd_list = mesh.face_descriptors();
    let set_face = |keep_face: &mut Vec<bool>, k: i32| {
        let k = k as usize;
        if k >= keep_face.len() {
            keep_face.resize(k + 1, false);
        }
        keep_face[k] = true;
    };
    if mesh.dimension() == 3 {
        for dom in 0..ndomains {
            if regex_domains.is_match(mesh.material(dom + 1)) {
                keep_domain[dom as usize + 1] = true;
            }
        }
        for fd in fd_list {
            let kd = |d: i32| usize::try_from(d).ok().and_then(|d| keep_domain.get(d).copied()).unwrap_or(false);
            if regex_faces.is_match(fd.name.get()) || kd(fd.domain_in()) || kd(fd.domain_out()) {
                set_face(&mut keep_face, fd.bcproperty());
            }
        }
    } else {
        for fd in fd_list {
            if regex_faces.is_match(mesh.material(fd.bcproperty())) {
                set_face(&mut keep_face, fd.bcproperty());
            }
        }
    }
    let keep = |v: &[bool], r: i32| usize::try_from(r).ok().and_then(|r| v.get(r).copied()).unwrap_or(false);
    for el in sub.volume_elements_raw_mut() {
        if keep(&keep_domain, el.index().nr1()) {
            for p in el.pnums() {
                keep_point[p.idx().expect("point")] = true;
            }
        } else {
            el.delete();
        }
    }
    for el in sub.surface_elements_raw_mut() {
        if keep(&keep_face, el.index().nr1()) {
            for p in el.pnums() {
                keep_point[p.idx().expect("point")] = true;
            }
        } else {
            el.delete();
        }
    }
    let nseg = sub.segments().len();
    for i in (0..nseg).rev() {
        if !sub.segments()[i].pnums().iter().all(|p| keep_point[p.idx().expect("point")]) {
            sub.segments_mut().swap_remove(i);
        }
    }
    for i in (0..sub.pointelements.len()).rev() {
        if !keep_point[sub.pointelements[i].pnum.idx().expect("point")] {
            sub.pointelements.swap_remove(i);
        }
    }
    sub.compress();
    Ok(sub)
}
