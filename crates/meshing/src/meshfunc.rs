//! Volume meshing drivers (`meshfunc.cpp`, and `RemoveProblem` of
//! `meshtool.cpp`).
//!
//! Upstream meshes the domains in parallel when a task manager is active;
//! the port meshes them one after the other, like upstream without one.
//! Without a geometry kernel, the geometry-dependent steps (solid names,
//! boundary layers, `FillCloseSurface` for OCC, `ConformToFreeSegments`) do
//! nothing, as upstream for meshes without geometry.

use netgen_gprim::fxhash::FxHashMap as HashMap;
use std::fmt;

use netgen_gprim::geomtest3d::intersect_triangle_triangle;
use netgen_gprim::{BBox, BoxTree};
use netgen_mesh::identifications::IdType;
use netgen_mesh::{Element, Element2d, ElementIndex, Mesh, PointIndex, SurfaceElementIndex, VolumeRegionIndex};

use crate::improve3::{MeshOptimize3d, OptimizeGoal};
use crate::meshing3::{Meshing3, Meshing3Result};
use crate::params::MeshingParameters;
use crate::rule3::builtin;

/// Why meshing a domain stopped (the exceptions upstream throws).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MeshingError(pub String);

impl fmt::Display for MeshingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for MeshingError {}

/// One domain to mesh (`MeshingData`): its own mesh with the adjacent
/// surface elements, and the global number of each of its first points.
struct MeshingData {
    domain: i32,
    mesh: Mesh,
    pmap: Vec<PointIndex>,
    mp: MeshingParameters,
}

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

fn set_new_element_indices(mesh: &mut Mesh, oldne: usize, domain: i32) {
    for i in oldne..mesh.volume_elements().len() {
        let el = mesh.volume_element_mut(ElementIndex::from_usize(i)).unwrap_or_else(|| unreachable!());
        el.set_index(VolumeRegionIndex::from_nr1(domain));
    }
}

/// Splits a mesh with several domains into one mesh per domain
/// (`DivideMesh`; only called for more than one domain).
fn divide_mesh(mesh: &mut Mesh, mp: &MeshingParameters) -> Vec<MeshingData> {
    let num_domains = mesh.n_domains() as usize;
    let num_points = mesh.points().len();
    // states of a point per domain: unused, used, locked; then its new number
    const STATE0: PointIndex = PointIndex::INVALID;
    let state1 = PointIndex::from_nr0(0);
    let state2 = PointIndex::from_nr0(1);
    let mut ipmap = vec![vec![STATE0; num_points]; num_domains];

    let mut ret: Vec<MeshingData> = Vec::with_capacity(num_domains);
    for i in 0..num_domains {
        let domain = i as i32 + 1;
        let mut dmp = mp.clone();
        let mhd = mesh.max_h_domain(domain);
        dmp.maxh = if mp.maxh < mhd { mp.maxh } else { mhd };
        let mut m = Mesh::new();
        if let Some(lh) = mesh.local_h(1) {
            m.set_local_h(lh.clone(), 1);
        }
        m.set_dimension(mesh.dimension());
        ret.push(MeshingData { domain, mesh: m, pmap: Vec::new(), mp: dmp });
    }

    // interior edge points
    for seg in mesh.segments() {
        if let Some(ed) = mesh.edge_descriptor(seg.index()) {
            if ed.domain_in() > 0 && ed.domain_in() == ed.domain_out() {
                let d = (ed.domain_in() - 1) as usize;
                ipmap[d][pidx(seg[0])] = state1;
                ipmap[d][pidx(seg[1])] = state1;
            }
        }
    }

    for sel in mesh.surface_elements() {
        let fd = mesh.face_descriptor(sel.index()).expect("surface element without face descriptor");
        for dom in [fd.domain_in(), fd.domain_out()] {
            if dom <= 0 {
                continue;
            }
            let d = (dom - 1) as usize;
            for &pi in sel.pnums() {
                ipmap[d][pidx(pi)] = state1;
            }
            ret[d].mesh.push_surface_element_raw(*sel);
        }
    }

    for el in mesh.volume_elements() {
        let d = (el.index().nr1() - 1) as usize;
        for &pi in el.pnums() {
            ipmap[d][pidx(pi)] = state1;
        }
        ret[d].mesh.push_volume_element_raw(*el);
    }

    let locked: Vec<PointIndex> = mesh.locked_points().to_vec();
    for pi in locked {
        for row in &mut ipmap {
            row[pidx(pi)] = state2;
        }
    }

    for i in 0..num_domains {
        for p in 0..num_points {
            if ipmap[i][p] != STATE0 {
                let mpt = mesh.points()[p];
                let pi_new = ret[i].mesh.add_point_with(*mpt.point(), mpt.layer(), mpt.typ());
                if ipmap[i][p] == state2 {
                    // Quirk kept from upstream: the domain's point number is
                    // locked in the global mesh.
                    mesh.add_locked_point(pi_new);
                }
                ipmap[i][p] = pi_new;
                ret[i].pmap.push(PointIndex::from_usize(p));
            }
        }
    }

    for md in &mut ret {
        for ed in mesh.edge_descriptors() {
            md.mesh.add_edge_descriptor(ed.clone());
        }
    }

    for (i, md) in ret.iter_mut().enumerate() {
        let imap = &ipmap[i];
        for seg in mesh.segments() {
            let (a, b) = (imap[pidx(seg[0])], imap[pidx(seg[1])]);
            if a.is_valid() && b.is_valid() {
                let mut s = *seg;
                s[0] = a;
                s[1] = b;
                md.mesh.add_segment(s);
            }
        }
    }

    let nmax = mesh.identifications().max_nr();
    for (i, md) in ret.iter_mut().enumerate() {
        let imap = &ipmap[i];
        let m = &mut md.mesh;
        for k in 0..m.surface_elements().len() {
            let sel = m.surface_element_mut(SurfaceElementIndex::from_usize(k)).unwrap_or_else(|| unreachable!());
            for pi in sel.pnums_mut() {
                *pi = imap[pidx(*pi)];
            }
        }
        for k in 0..m.volume_elements().len() {
            let el = m.volume_element_mut(ElementIndex::from_usize(k)).unwrap_or_else(|| unreachable!());
            for pi in el.pnums_mut() {
                *pi = imap[pidx(*pi)];
            }
        }
        for n in 1..=nmax {
            for pair in mesh.identifications().pairs(n) {
                let (pi0, pi1) = (imap[pidx(pair[0])], imap[pidx(pair[1])]);
                if !pi0.is_valid() || !pi1.is_valid() {
                    continue;
                }
                m.identifications_mut().add(pi0, pi1, n);
            }
            m.identifications_mut().set_type(n, mesh.identifications().typ(n));
        }
    }
    ret
}

/// Merges the domain meshes back (`MergeMeshes`): the volume elements of
/// every domain, in domain order, with the new points appended.
fn merge_meshes(mesh: &mut Mesh, md: &[MeshingData]) {
    mesh.clear_volume_elements();
    mesh.delete_inner_point_identifications();
    for d in md {
        let m = &d.mesh;
        let first_new = d.pmap.len();
        let mut pmap: Vec<PointIndex> = d.pmap.clone();
        for p in first_new..m.points().len() {
            pmap.push(mesh.add_point(*m.points()[p].point()));
        }
        for el in m.volume_elements() {
            let mut el = *el;
            for i in 0..el.np() {
                el[i] = pmap[pidx(el[i])];
            }
            el.set_index(VolumeRegionIndex::from_nr1(d.domain));
            mesh.add_volume_element(el);
        }
        for (p, nr) in m.identifications().all_pairs() {
            mesh.identifications_mut().add(pmap[pidx(p[0])], pmap[pidx(p[1])], nr);
        }
        for i in 0..m.identifications().max_nr() {
            mesh.identifications_mut().set_type(i + 1, m.identifications().typ(i + 1));
            let name = m.identifications().name(i + 1);
            if !name.is_empty() {
                let name = name.to_owned();
                mesh.identifications_mut().set_name(i + 1, &name);
            }
        }
    }
}

/// Do two surface elements of the same layer intersect?
/// (`Mesh::CheckOverlappingBoundary`). Marks both as bad. As upstream,
/// inconsistent layers within a triangle disable the check.
pub fn check_overlapping_boundary(mesh: &mut Mesh) -> bool {
    let (pmin, pmax) = mesh.get_box(-1);
    // upstream's BoxTree query tolerance
    let tol = BoxTree::<3, usize>::new(&pmin, &pmax).tolerance();
    for k in 0..mesh.surface_elements().len() {
        mesh.surface_element_mut(SurfaceElementIndex::from_usize(k)).unwrap_or_else(|| unreachable!()).flags.badel =
            false;
    }
    let pt = |m: &Mesh, pi: PointIndex| *m.points()[pidx(pi)].point();
    let tri_box = |m: &Mesh, k: usize| {
        let mut b = BBox::<3>::empty();
        for &pi in m.surface_elements()[k].pnums() {
            b.add(&pt(m, pi));
        }
        b
    };
    let ne = mesh.surface_elements().len();
    let boxes: Vec<BBox<3>> = (0..ne)
        .map(|k| {
            let mut b = tri_box(mesh, k);
            b.increase(1e-3 * b.diam());
            b
        })
        .collect();
    // The pairs whose boxes meet, as upstream's BoxTree finds them (stored
    // box against query box enlarged by the tolerance); every pair is
    // looked at, so their order does not matter. A uniform grid finds the
    // candidates: the tree's half-open 6D queries visit thousands of boxes
    // each.
    let grid = BoxGrid::new(&boxes, &pmin, &pmax);
    let mut seen = vec![usize::MAX; ne];
    let mut overlap = false;
    let mut incons_layers = false;
    let mut bad = Vec::new();
    let layer = |pi: PointIndex| mesh.points()[pidx(pi)].layer();
    for k in 0..ne {
        let b = tri_box(mesh, k);
        let qmin: [f64; 3] = std::array::from_fn(|i| b.pmin()[i] - tol);
        let qmax: [f64; 3] = std::array::from_fn(|i| b.pmax()[i] + tol);
        let tri = &mesh.surface_elements()[k];
        grid.for_each_candidate(&qmin, &qmax, |j| {
            if seen[j] == k {
                return;
            }
            seen[j] = k;
            let bj = &boxes[j];
            if (0..3).any(|d| bj.pmin()[d] > qmax[d] || bj.pmax()[d] < qmin[d]) {
                return;
            }
            let tri2 = &mesh.surface_elements()[j];
            if layer(tri[0]) != layer(tri2[0]) {
                return;
            }
            if layer(tri[0]) != layer(tri[1]) || layer(tri[0]) != layer(tri[2]) {
                incons_layers = true;
            }
            let t1 = [pt(mesh, tri[0]), pt(mesh, tri[1]), pt(mesh, tri[2])];
            let t2 = [pt(mesh, tri2[0]), pt(mesh, tri2[1]), pt(mesh, tri2[2])];
            if intersect_triangle_triangle([&t1[0], &t1[1], &t1[2]], [&t2[0], &t2[1], &t2[2]]) {
                overlap = true;
                bad.push(k);
                bad.push(j);
            }
        });
    }
    for k in bad {
        mesh.surface_element_mut(SurfaceElementIndex::from_usize(k)).unwrap_or_else(|| unreachable!()).flags.badel =
            true;
    }
    if incons_layers {
        overlap = false;
    }
    overlap
}

/// Boxes binned into a uniform grid of cells about their mean size: a
/// superset of the boxes meeting a query box, each possibly more than once.
struct BoxGrid {
    origin: [f64; 3],
    inv_h: f64,
    n: [usize; 3],
    start: Vec<usize>,
    items: Vec<usize>,
}

impl BoxGrid {
    fn new(boxes: &[BBox<3>], pmin: &netgen_gprim::point::Point3, pmax: &netgen_gprim::point::Point3) -> Self {
        let ext: [f64; 3] = std::array::from_fn(|i| (pmax[i] - pmin[i]).max(0.0));
        let mean = if boxes.is_empty() {
            1.0
        } else {
            boxes.iter().map(|b| (0..3).map(|i| b.pmax()[i] - b.pmin()[i]).fold(0.0, f64::max)).sum::<f64>()
                / boxes.len() as f64
        };
        // cells of twice the mean box, at most about 4 per box overall
        let mut h = 2.0 * mean;
        let budget = (4 * boxes.len()).max(1) as f64;
        let cells = |h: f64| (0..3).map(|i| (ext[i] / h).floor() + 1.0).product::<f64>();
        if h.is_nan() || h <= 0.0 || !h.is_finite() {
            h = ext.iter().copied().fold(0.0, f64::max).max(1.0);
        }
        while cells(h) > budget {
            h *= 1.5;
        }
        let n: [usize; 3] = std::array::from_fn(|i| (ext[i] / h) as usize + 1);
        let origin = [pmin[0], pmin[1], pmin[2]];
        let mut grid = Self { origin, inv_h: 1.0 / h, n, start: vec![0; n[0] * n[1] * n[2] + 1], items: Vec::new() };
        let range = |g: &Self, b: &BBox<3>| {
            (g.cell(&[b.pmin()[0], b.pmin()[1], b.pmin()[2]]), g.cell(&[b.pmax()[0], b.pmax()[1], b.pmax()[2]]))
        };
        for b in boxes {
            let (lo, hi) = range(&grid, b);
            for x in lo[0]..=hi[0] {
                for y in lo[1]..=hi[1] {
                    for z in lo[2]..=hi[2] {
                        let c = grid.index(x, y, z);
                        grid.start[c + 1] += 1;
                    }
                }
            }
        }
        for i in 1..grid.start.len() {
            grid.start[i] += grid.start[i - 1];
        }
        let mut fill = grid.start.clone();
        grid.items = vec![0; grid.start[grid.start.len() - 1]];
        for (k, b) in boxes.iter().enumerate() {
            let (lo, hi) = range(&grid, b);
            for x in lo[0]..=hi[0] {
                for y in lo[1]..=hi[1] {
                    for z in lo[2]..=hi[2] {
                        let c = grid.index(x, y, z);
                        grid.items[fill[c]] = k;
                        fill[c] += 1;
                    }
                }
            }
        }
        grid
    }

    /// The cell of `p`, clamped into the grid (monotone in each coordinate).
    fn cell(&self, p: &[f64; 3]) -> [usize; 3] {
        std::array::from_fn(|i| {
            let c = ((p[i] - self.origin[i]) * self.inv_h).floor();
            if c > 0.0 {
                (c as usize).min(self.n[i] - 1)
            } else {
                0
            }
        })
    }

    fn index(&self, x: usize, y: usize, z: usize) -> usize {
        (z * self.n[1] + y) * self.n[0] + x
    }

    fn for_each_candidate(&self, qmin: &[f64; 3], qmax: &[f64; 3], mut f: impl FnMut(usize)) {
        let (lo, hi) = (self.cell(qmin), self.cell(qmax));
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    let c = self.index(x, y, z);
                    for &k in &self.items[self.start[c]..self.start[c + 1]] {
                        f(k);
                    }
                }
            }
        }
    }
}

/// Is every edge of the open elements used once in each direction?
/// Returns 0 if so, else 2 (`Mesh::CheckConsistentBoundary`).
pub fn check_consistent_boundary(mesh: &Mesh) -> i32 {
    let mut edges: HashMap<[PointIndex; 2], i32> = HashMap::default();
    for sel in mesh.open_elements() {
        let np = sel.np();
        for j in 0..np {
            let e = [sel[j], sel[(j + 1) % np]];
            let sign = if e[1] > e[0] { 1 } else { -1 };
            let key = if e[0] < e[1] { e } else { [e[1], e[0]] };
            *edges.entry(key).or_insert(0) += sign;
        }
    }
    if edges.values().any(|&c| c != 0) {
        2
    } else {
        0
    }
}

/// Deletes the tets of domain `domainnr` touching its open faces, then
/// compresses (`RemoveProblem`).
pub fn remove_problem(mesh: &mut Mesh, domainnr: i32) {
    mesh.find_open_elements(domainnr);
    let mut ppoints = vec![false; mesh.points().len()];
    for sel in mesh.open_elements() {
        if sel.index().nr1() == domainnr {
            for &pi in sel.pnums() {
                ppoints[pidx(pi)] = true;
            }
        }
    }
    for i in 0..mesh.volume_elements().len() {
        let el = mesh.volume_element_mut(ElementIndex::from_usize(i)).unwrap_or_else(|| unreachable!());
        if el.index().nr1() == domainnr {
            let todel = el.np() == 4 && el.pnums().iter().any(|&pi| ppoints[pidx(pi)]);
            if todel {
                el.delete();
            }
        }
    }
    mesh.compress();
}

/// Repairs illegal tets of `domain` with legality-driven splitting and
/// swapping (`RemoveIllegalElements`).
pub fn remove_illegal_elements(mesh: &mut Mesh, domain: i32) {
    mesh.calc_surfaces_of_node();
    let mut nillegal = mesh.mark_illegal_elements(domain);
    let mut nillegal_min = nillegal;
    let dummymp = MeshingParameters::default();
    let mut optmesh = MeshOptimize3d::new(mesh, &dummymp, OptimizeGoal::Legal);
    let mut it = 10;
    let mut before = volume_fingerprint(optmesh.mesh());
    while nillegal != 0 && {
        let c = it > 0;
        it -= 1;
        c
    } {
        optmesh.split_improve();
        optmesh.mesh().mark_illegal_elements(0);
        optmesh.swap_improve(None);
        optmesh.mesh().mark_illegal_elements(0);
        optmesh.swap_improve2(false);
        let oldn = nillegal;
        nillegal = optmesh.mesh().mark_illegal_elements(0);
        nillegal_min = nillegal_min.min(nillegal);
        if nillegal > nillegal_min {
            break;
        }
        if oldn != nillegal {
            it = 10;
        }
        // a round that changed nothing repeats exactly in every round
        // upstream still runs (up to 10): stop with the same mesh
        let after = volume_fingerprint(optmesh.mesh());
        if after == before {
            break;
        }
        before = after;
    }
}

/// A hash of the volume elements (points, domain, in order) and the point
/// coordinates: what the next optimization round starts from.
fn volume_fingerprint(mesh: &Mesh) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    mesh.volume_elements().len().hash(&mut h);
    for el in mesh.volume_elements() {
        el.is_deleted().hash(&mut h);
        el.index().nr1().hash(&mut h);
        for &pi in el.pnums() {
            pi.idx().hash(&mut h);
        }
    }
    mesh.points().len().hash(&mut h);
    for p in mesh.points() {
        let q = p.point();
        for i in 0..3 {
            q[i].to_bits().hash(&mut h);
        }
    }
    h.finish()
}

/// Closes open quads with hex, prism and pyramid rules (`CloseOpenQuads`).
fn close_open_quads(mesh: &mut Mesh, domain: i32, mp: &MeshingParameters) -> Result<(), MeshingError> {
    mesh.calc_surfaces_of_node();
    mesh.find_open_elements(domain);
    if mesh.n_open_elements() == 0 {
        return Ok(());
    }
    for qstep in 0..=3 {
        if qstep == 0 && !mp.try_hexes {
            continue;
        }
        if !mesh.has_open_quads() {
            continue;
        }
        let rules = [builtin::HEXRULES, builtin::PRISMRULES2, builtin::PYRAMIDRULES2, builtin::PYRAMIDRULES][qstep];
        let mut meshing = Meshing3::new(rules).expect("built-in rules");
        let mut mpquad = mp.clone();
        mpquad.giveuptol = mp.giveuptolopenquads;
        mpquad.baseelnp = 4;
        mpquad.starshapeclass = 1000;
        mpquad.check_impossible = qstep == 1;
        for (i, p) in mesh.points().iter().enumerate() {
            meshing.add_point(*p.point(), PointIndex::from_usize(i));
        }
        for nr in 1..=mesh.identifications().max_nr() {
            if mesh.identifications().typ(nr) != IdType::PERIODIC {
                for pair in mesh.identifications().pairs(nr) {
                    meshing.add_connected_pair(pair);
                    meshing.add_connected_pair([pair[1], pair[0]]);
                }
            }
        }
        for sel in mesh.open_elements() {
            meshing.add_boundary_element(sel);
        }
        let oldne = mesh.volume_elements().len();
        meshing.generate_mesh(mesh, &mpquad);
        set_new_element_indices(mesh, oldne, domain);
        mesh.find_open_elements(domain);
    }
    if mesh.has_open_quads() {
        return Err(MeshingError("Stop meshing since too many attempts".into()));
    }
    Ok(())
}

/// Meshes one domain (`MeshDomain`): Delaunay, then advancing front passes
/// (with repair of the remaining open faces in between) until it is
/// closed, then the consistency check and the removal of illegal tets.
fn mesh_domain(mesh: &mut Mesh, domain: i32, mp: &mut MeshingParameters) -> Result<(), MeshingError> {
    mesh.calc_surfaces_of_node();
    mesh.find_open_elements(domain);

    let mut meshing = Meshing3::new(builtin::TETRULES).expect("built-in rules");
    for (i, p) in mesh.points().iter().enumerate() {
        meshing.add_point(*p.point(), PointIndex::from_usize(i));
    }
    for sel in mesh.open_elements() {
        meshing.add_boundary_element(sel);
    }
    if mp.delaunay && mesh.n_open_elements() != 0 {
        let oldne = mesh.volume_elements().len();
        // no clock on wasm32-unknown-unknown: timed only when asked for
        let t = delaunay_stats().then(std::time::Instant::now);
        meshing.delaunay(mesh, domain, mp);
        set_new_element_indices(mesh, oldne, domain);
        mesh.find_open_elements(domain);
        if let Some(t) = t {
            eprintln!("delaunay stage {:.2?}: {} open faces left", t.elapsed(), mesh.n_open_elements());
        }
    }
    let t_front = delaunay_stats().then(std::time::Instant::now);

    let mut domain_bbox = BBox::<3>::empty();
    for sel in mesh.surface_elements() {
        if sel.is_deleted() {
            continue;
        }
        for &pi in sel.pnums() {
            domain_bbox.add(mesh.points()[pidx(pi)].point());
        }
    }
    domain_bbox.increase(0.01 * domain_bbox.diam());

    let mut cntsteps = 0;
    if mesh.n_open_elements() != 0 {
        loop {
            mesh.find_open_elements(domain);
            cntsteps += 1;
            if cntsteps > mp.maxoutersteps {
                return Err(MeshingError(format!("Stop meshing since too many attempts in domain {domain}")));
            }
            let mut meshing = Meshing3::new(builtin::TETRULES).expect("built-in rules");
            for (i, p) in mesh.points().iter().enumerate() {
                if domain_bbox.contains(p.point()) {
                    meshing.add_point(*p.point(), PointIndex::from_usize(i));
                }
            }
            for sel in mesh.open_elements() {
                meshing.add_boundary_element(sel);
            }
            let oldne = mesh.volume_elements().len();
            mp.giveuptol = 15 + 10 * cntsteps;
            mp.sloppy = 5;
            meshing.generate_mesh(mesh, mp);
            set_new_element_indices(mesh, oldne, domain);
            mesh.calc_surfaces_of_node();
            mesh.find_open_elements(domain);

            if mesh.n_open_elements() == 0 {
                break;
            }
            let mut optmesh = MeshOptimize3d::new(mesh, mp, OptimizeGoal::Rest);
            for step in "mcmstmcmstmcmstmcm".chars() {
                let m = optmesh.mesh();
                m.find_open_elements(0);
                m.calc_surfaces_of_node();
                m.free_open_elements_environment(2);
                m.calc_surfaces_of_node();
                match step {
                    'c' => optmesh.combine_improve(),
                    'd' => optmesh.split_improve(),
                    's' => optmesh.swap_improve(None),
                    't' => optmesh.swap_improve2(false),
                    _ => optmesh.improve_mesh(),
                }
            }
            mesh.find_open_elements(domain);
            remove_problem(mesh, domain);
            mesh.find_open_elements(domain);
        }
    }

    if let Some(t_front) = t_front {
        eprintln!("front stage {:.2?}: {cntsteps} outer steps", t_front.elapsed());
    }
    mesh.find_open_elements(domain);
    if check_consistent_boundary(mesh) != 0 {
        return Err(MeshingError("Stop meshing since surface mesh not consistent".into()));
    }
    remove_illegal_elements(mesh, domain);
    Ok(())
}

/// The per-domain part of `MeshVolume`.
fn mesh_one_domain(mesh: &mut Mesh, domain: i32, mp: &mut MeshingParameters, occ: bool) -> Result<(), MeshingError> {
    if mp.checkoverlappingboundary && check_overlapping_boundary(mesh) {
        return Err(MeshingError("Stop meshing since boundary mesh is overlapping".into()));
    }
    if occ {
        fill_close_surface(mesh, domain);
    }
    close_open_quads(mesh, domain, mp)?;
    mesh_domain(mesh, domain, mp)
}

/// Fills the gap between close surfaces with prisms (hexes for quads)
/// (`FillCloseSurface`): every open element of the domain whose points are
/// all identified as close surfaces gets the element spanned with its
/// image, if that is not degenerate and lies inside the domain.
fn fill_close_surface(mesh: &mut Mesh, domain: i32) {
    let nmax = mesh.identifications().max_nr();
    if !(1..=nmax).any(|i| mesh.identifications().typ(i) == IdType::CLOSESURFACES) {
        return;
    }
    let mut hex_faces: std::collections::BTreeSet<[PointIndex; 3]> = std::collections::BTreeSet::new();
    for identnr in 1..=nmax {
        if mesh.identifications().typ(identnr) != IdType::CLOSESURFACES {
            continue;
        }
        let map = mesh.identifications().map(identnr, mesh.points().len(), false);
        mesh.find_open_elements(domain);
        let open: Vec<Element2d> = mesh.open_elements().to_vec();
        for sel in &open {
            // a quad already closed by a hex (identifications in two
            // directions)
            if sel.np() == 4 {
                let mut face = *sel;
                face.normalize_numbering();
                if hex_faces.contains(&[face[0], face[1], face[2]]) {
                    continue;
                }
            }
            if !sel.pnums().iter().all(|pi| map[pidx(*pi)].is_valid()) {
                continue;
            }
            let np = sel.np();
            let mut el = Element::from_np(2 * np).expect("prism or hex");
            let mut pis = std::collections::BTreeSet::new();
            for i in 0..np {
                el[i] = sel[i];
                el[i + np] = map[pidx(sel[i])];
                pis.insert(sel[i]);
                pis.insert(map[pidx(sel[i])]);
            }
            // degenerate: the element mapped onto itself
            if pis.len() < 2 * np {
                continue;
            }
            // inside the current domain?
            let pt = |pi: PointIndex| *mesh.points()[pidx(pi)].point();
            let p0 = pt(sel[0]);
            let n = -(pt(sel[1]) - p0).cross(&(pt(sel[2]) - p0));
            if n * (pt(el[np]) - p0) < 0.0 {
                continue;
            }
            el.set_index(VolumeRegionIndex::from_nr1(domain));
            mesh.add_volume_element(el);
            if el.np() == 8 {
                for facei in 1..=6 {
                    let mut face = Element2d::default();
                    el.get_face(facei, &mut face);
                    face.normalize_numbering();
                    hex_faces.insert([face[0], face[1], face[2]]);
                }
            }
        }
    }
}

/// Fills the domains of a surface mesh with volume elements
/// (`MeshVolume`): `GiveUp` if a domain failed (its elements so far are
/// kept).
pub fn mesh_volume(mp: &MeshingParameters, mesh3d: &mut Mesh) -> Meshing3Result {
    // upstream asks the mesh's geometry; the port takes the mesh's type
    let occ = mesh3d.geomtype == netgen_mesh::GeomType::OCC;
    mesh3d.compress();
    if mesh3d.n_domains() == 0 {
        return Meshing3Result::Ok;
    }
    if !mesh3d.has_local_h(1) {
        mesh3d.calc_local_h(mp.grading, 1);
    }

    if mesh3d.n_domains() == 1 || mp.only3d_domain_nr != 0 {
        let domain = if mp.only3d_domain_nr != 0 { mp.only3d_domain_nr } else { 1 };
        let mut dmp = mp.clone();
        return match mesh_one_domain(mesh3d, domain, &mut dmp, occ) {
            Ok(()) => Meshing3Result::Ok,
            Err(e) => {
                // upstream throws the message to the caller
                eprintln!("{}", e.0);
                Meshing3Result::GiveUp
            }
        };
    }

    let mut md = divide_mesh(mesh3d, mp);
    let mut failed = false;
    for d in &mut md {
        d.mesh.clear_face_descriptors();
        for fd in mesh3d.face_descriptors() {
            d.mesh.add_face_descriptor(fd.clone());
        }
        let res = mesh_one_domain(&mut d.mesh, d.domain, &mut d.mp, occ);
        d.mesh.clear_face_descriptors();
        if res.is_err() {
            failed = true;
            break;
        }
    }
    merge_meshes(mesh3d, &md);
    if failed {
        Meshing3Result::GiveUp
    } else {
        Meshing3Result::Ok
    }
}

/// Optimizes a volume mesh (`OptimizeVolume`): first only elements worse
/// than 1000 with the split and swap steps of `mp.optimize3d`, then all
/// elements with every step of `mp.optimize3d` (`c` combine, `d` split,
/// `D` split2, `s` swap, `t` swap2, `m`/`M` smoothing, `j` Jacobian
/// smoothing), `mp.optsteps3d` times each.
pub fn optimize_volume(mp: &MeshingParameters, mesh: &mut Mesh) {
    if !mp.cpp_compat {
        // upstream keeps the `fixed` flags the open-face repair in
        // `mesh_domain` set (a single domain is meshed in place, so no merge
        // clears them), and every step below skips fixed tets
        for i in 0..mesh.volume_elements().len() {
            if let Some(el) = mesh.volume_element_mut(ElementIndex::from_usize(i)) {
                el.flags.fixed = false;
            }
        }
    }
    if mp.modern {
        crate::improve3_modern::sort_points_hilbert(mesh);
    }
    mesh.calc_surfaces_of_node();
    if mp.modern {
        crate::improve3_modern::improve_worst(mesh, mp, false);
        crate::improve3_modern::sort_tets_hilbert(mesh);
    }
    let mut optmesh = MeshOptimize3d::new(mesh, mp, OptimizeGoal::Quality);

    optmesh.set_min_badness(1000.0);
    let do_split = mp.optimize3d.contains('d');
    let do_swap = mp.optimize3d.contains('s');
    let do_swap2 = mp.optimize3d.contains('t');
    for _ in 0..mp.optsteps3d {
        let (_, _, bad_els) = optmesh.update_badness();
        if bad_els == 0 {
            break;
        }
        if do_split {
            optmesh.split_improve();
        }
        if do_swap {
            optmesh.swap_improve(None);
        }
        if do_swap2 {
            optmesh.swap_improve2(false);
        }
    }

    optmesh.set_min_badness(0.0);
    for _ in 0..mp.optsteps3d {
        for step in mp.optimize3d.chars() {
            match step {
                'c' => {
                    optmesh.set_goal(OptimizeGoal::Rest);
                    optmesh.combine_improve();
                    optmesh.set_goal(OptimizeGoal::Quality);
                }
                'd' => optmesh.split_improve(),
                'D' => optmesh.split_improve2(),
                's' => optmesh.swap_improve(None),
                't' => optmesh.swap_improve2(false),
                // `mesh3d.ImproveMesh(mp)`: default goal, badness cache kept
                'm' | 'M' => crate::smoothing3::improve_mesh(optmesh.mesh(), mp, OptimizeGoal::Quality),
                'j' => crate::smoothing3::improve_mesh_jacobian(optmesh.mesh(), mp, OptimizeGoal::Quality),
                _ => {}
            }
        }
    }
    if mp.modern {
        crate::improve3_modern::improve_worst(mesh, mp, true);
        crate::improve3_modern::sort_tets_hilbert(mesh);
    }
}

/// Timings and counts of the volume stages on stderr (`NG_DELAUNAY_STATS`).
fn delaunay_stats() -> bool {
    std::env::var_os("NG_DELAUNAY_STATS").is_some()
}
