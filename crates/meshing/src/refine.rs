//! Uniform refinement (`Refinement::Refine` of `refine.cpp`): every
//! segment is halved, every triangle and quad split into four, every tet,
//! prism and hex into eight; new points on edges and faces come from the
//! geometry (`PointBetween`).
//!
//! The new points are numbered by their parent edges, ordered by the
//! identification classes of the parents so that identified new points
//! get consecutive numbers. A second-order mesh is reduced to first order
//! first. The parents go to `Mesh::mlbetweennodes`; upstream's level
//! table (`level_nv`) is not kept.

use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::identifications::IdType;
use netgen_mesh::{
    EdgePointGeomInfo, Element, Element2d, ElementIndex, ElementType, Mesh, MeshPoint, PointGeomInfo, PointIndex,
    PointType, SegmentIndex, SurfaceElementIndex,
};

use crate::basegeom::NetgenGeometry;
use crate::geometry::SurfaceGeometry;

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

fn sorted(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
    if b < a {
        [b, a]
    } else {
        [a, b]
    }
}

/// Each point's identification class: the smallest point identified with
/// it, through periodic identifications, with `layers` also close surfaces,
/// close edges and offset points (`IdentificationRepresentatives`).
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
    for (pair, nr) in idents.all_pairs() {
        let t = idents.typ(nr);
        if t == IdType::PERIODIC
            || (layers && (t == IdType::CLOSESURFACES || t == IdType::CLOSEEDGES || t == IdType::OFFSET_POINT))
        {
            let r0 = find(&mut rep, pidx(pair[0]));
            let r1 = find(&mut rep, pidx(pair[1]));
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

/// The quad's centre is keyed by the diagonal with the smaller first point.
fn quad_diagonal(el: &Element2d) -> [PointIndex; 2] {
    let a = sorted(el[0], el[2]);
    let b = sorted(el[1], el[3]);
    if a[0] < b[0] {
        a
    } else {
        b
    }
}

impl NetgenGeometry {
    /// Refines the mesh uniformly (`Refinement::Refine` with this geometry).
    ///
    /// # Panics
    ///
    /// On surface elements other than triangles and quads, and on volume
    /// elements other than tets in the parent collection (upstream throws
    /// "currently refinement for non-tet elements is not supported"; its
    /// prism and hex branches are unreachable then, and not ported).
    pub fn refine(&self, mesh: &mut Mesh) {
        // reduce second order
        let nv = mesh.compute_nvertices();
        mesh.set_np(nv);

        let mut between: ClosedHashTable<[PointIndex; 2], PointIndex> = ClosedHashTable::new(2 * nv + 8);
        let mut parents: Vec<[PointIndex; 2]> = Vec::new();
        let mut add = |between: &mut ClosedHashTable<[PointIndex; 2], PointIndex>, i2: [PointIndex; 2]| {
            if !between.contains(&i2) {
                between.set(i2, PointIndex::INVALID);
                parents.push(i2);
            }
        };
        for seg in mesh.segments() {
            add(&mut between, sorted(seg[0], seg[1]));
        }
        for el in mesh.surface_elements() {
            match el.typ() {
                ElementType::Trig | ElementType::Trig6 => {
                    for b in [[1, 2], [0, 2], [0, 1]] {
                        add(&mut between, sorted(el[b[0]], el[b[1]]));
                    }
                }
                ElementType::Quad => {
                    for b in [[0, 1], [1, 2], [2, 3], [0, 3]] {
                        add(&mut between, sorted(el[b[0]], el[b[1]]));
                    }
                    add(&mut between, quad_diagonal(el));
                }
                _ => panic!("currently refinement for quad-elements is not supported"),
            }
        }
        for el in mesh.volume_elements() {
            match el.typ() {
                ElementType::Tet | ElementType::Tet10 => {
                    for b in [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]] {
                        add(&mut between, sorted(el[b[0]], el[b[1]]));
                    }
                }
                _ => panic!("currently refinement for non-tet elements is not supported"),
            }
        }

        // number the new points by the identification classes of their
        // parents
        let rep = identification_representatives(mesh, false);
        let repc = identification_representatives(mesh, true);
        let key = |p: &[PointIndex; 2]| {
            let (a, b) = (pidx(p[0]), pidx(p[1]));
            (repc[a].min(repc[b]), repc[a].max(repc[b]), rep[a].min(rep[b]), rep[a].max(rep[b]), p[0], p[1])
        };
        parents.sort_by_key(key);
        mesh.mlbetweennodes.resize(nv + parents.len(), [PointIndex::INVALID; 2]);
        for (i, p) in parents.iter().enumerate() {
            between.set(*p, PointIndex::from_usize(nv + i));
            mesh.mlbetweennodes[nv + i] = *p;
        }
        mesh.set_np(nv + parents.len());
        let mut pointset = vec![false; mesh.points().len()];
        let set_point =
            |mesh: &mut Mesh, pi: PointIndex, p| mesh.points_mut()[pidx(pi)] = MeshPoint::new(p, 1, PointType::Inner);

        // segments
        let mut epgi = vec![EdgePointGeomInfo::default(); mesh.points().len()];
        for si in 0..mesh.segments().len() {
            let el = mesh.segments()[si];
            let pinew = between.get(&sorted(el[0], el[1])).expect("parent edge");
            let ngi = if pointset[pidx(pinew)] {
                epgi[pidx(pinew)]
            } else {
                pointset[pidx(pinew)] = true;
                let edgenr = mesh.edge_descriptor(el.index()).expect("edge descriptor").edgenr();
                let (p0, p1) = (*mesh.points()[pidx(el[0])].point(), *mesh.points()[pidx(el[1])].point());
                let (pnew, ngi) = if edgenr > 0 && ((edgenr - 1) as usize) < self.edges.len() {
                    self.edges[(edgenr - 1) as usize].point_between_edge(
                        &p0,
                        &p1,
                        0.5,
                        el.epgeominfo(0),
                        el.epgeominfo(1),
                    )
                } else {
                    (p0 + 0.5 * (p1 - p0), EdgePointGeomInfo::default())
                };
                set_point(mesh, pinew, pnew);
                epgi[pidx(pinew)] = ngi;
                ngi
            };
            let (mut ns1, mut ns2) = (el, el);
            ns1[1] = pinew;
            *ns1.epgeominfo_mut(1) = ngi;
            ns2[0] = pinew;
            *ns2.epgeominfo_mut(0) = ngi;
            *mesh.segment_mut(SegmentIndex::from_usize(si)).unwrap_or_else(|| unreachable!()) = ns1;
            mesh.add_segment(ns2);
        }

        // surface elements
        for sei in 0..mesh.surface_elements().len() {
            let el = mesh.surface_elements()[sei];
            let surfnr = mesh.face_descriptor(el.index()).map_or(0, |fd| fd.surfnr());
            // a midpoint: on the face, or (set by a segment) its parameters
            let mut midpoint =
                |mesh: &mut Mesh, a: usize, b: usize, i2: [PointIndex; 2]| -> (PointIndex, PointGeomInfo) {
                    let (p1, p2) = (*mesh.points()[pidx(el[a])].point(), *mesh.points()[pidx(el[b])].point());
                    let (pb, mut pgi) = self.point_between(&p1, &p2, 0.5, surfnr, &el.geominfo()[a], &el.geominfo()[b]);
                    let pinew = between.get(&i2).expect("parent edge");
                    if !pointset[pidx(pinew)] {
                        pointset[pidx(pinew)] = true;
                        set_point(mesh, pinew, pb);
                    } else if surfnr > 0 && surfnr as usize <= self.faces.len() {
                        let face = &self.faces[surfnr as usize - 1];
                        let p = *mesh.points()[pidx(pinew)].point();
                        let mut pp = p;
                        if !face.project_point_gi(&mut pp, &mut pgi) {
                            pp = p;
                            pgi = face.project(&mut pp);
                        }
                    }
                    (pinew, pgi)
                };
            let ind = el.index();
            match el.typ() {
                ElementType::Trig | ElementType::Trig6 => {
                    let mut pnums = [PointIndex::INVALID; 6];
                    let mut pgis = [PointGeomInfo::default(); 6];
                    for j in 0..3 {
                        pnums[j] = el[j];
                        pgis[j] = el.geominfo()[j];
                    }
                    for (j, b) in [[1, 2], [0, 2], [0, 1]].into_iter().enumerate() {
                        let (pinew, pgi) = midpoint(mesh, b[0], b[1], sorted(el[b[0]], el[b[1]]));
                        pnums[j + 3] = pinew;
                        pgis[j + 3] = pgi;
                    }
                    const REFTAB: [[usize; 3]; 4] = [[0, 5, 4], [1, 3, 5], [2, 4, 3], [5, 3, 4]];
                    for (j, r) in REFTAB.iter().enumerate() {
                        let mut nel = Element2d::new(ElementType::Trig).expect("trig");
                        for k in 0..3 {
                            nel[k] = pnums[r[k]];
                            nel.geominfo_mut()[k] = pgis[r[k]];
                        }
                        nel.set_index(ind);
                        if j == 0 {
                            *mesh
                                .surface_element_mut(SurfaceElementIndex::from_usize(sei))
                                .unwrap_or_else(|| unreachable!()) = nel;
                        } else {
                            mesh.add_surface_element(nel);
                        }
                    }
                }
                ElementType::Quad | ElementType::Quad6 | ElementType::Quad8 => {
                    let mut pnums = [PointIndex::INVALID; 9];
                    let mut pgis = [PointGeomInfo::default(); 9];
                    for j in 0..4 {
                        pnums[j] = el[j];
                        pgis[j] = el.geominfo()[j];
                    }
                    for (j, b) in [[0, 1], [1, 2], [2, 3], [0, 3], [0, 2]].into_iter().enumerate() {
                        let i2 = if j == 4 { quad_diagonal(&el) } else { sorted(el[b[0]], el[b[1]]) };
                        let (pinew, pgi) = midpoint(mesh, b[0], b[1], i2);
                        pnums[4 + j] = pinew;
                        pgis[4 + j] = pgi;
                    }
                    const REFTAB: [[usize; 4]; 4] = [[0, 4, 8, 7], [4, 1, 5, 8], [7, 8, 6, 3], [8, 5, 2, 6]];
                    for (j, r) in REFTAB.iter().enumerate() {
                        let mut nel = Element2d::new(ElementType::Quad).expect("quad");
                        for k in 0..4 {
                            nel[k] = pnums[r[k]];
                            nel.geominfo_mut()[k] = pgis[r[k]];
                        }
                        nel.set_index(ind);
                        if j == 0 {
                            *mesh
                                .surface_element_mut(SurfaceElementIndex::from_usize(sei))
                                .unwrap_or_else(|| unreachable!()) = nel;
                        } else {
                            mesh.add_surface_element(nel);
                        }
                    }
                }
                t => panic!("Refine: undefined surface element type {t:?}"),
            }
        }

        // volume elements (tets: the others were refused above)
        for ei in 0..mesh.volume_elements().len() {
            let el = mesh.volume_elements()[ei];
            let mut pnums = [PointIndex::INVALID; 10];
            let elrev = el.flags.reverse;
            pnums[..4].copy_from_slice(&el.pnums()[..4]);
            if elrev {
                pnums.swap(2, 3);
            }
            for (j, b) in [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]].into_iter().enumerate() {
                let (pi1, pi2) = (pnums[b[0]], pnums[b[1]]);
                let pinew = between.get(&sorted(pi1, pi2)).expect("parent edge");
                pnums[j + 4] = pinew;
                if !pointset[pidx(pinew)] {
                    pointset[pidx(pinew)] = true;
                    let (p1, p2) = (*mesh.points()[pidx(pi1)].point(), *mesh.points()[pidx(pi2)].point());
                    set_point(mesh, pinew, netgen_gprim::point::center2(&p1, &p2));
                }
            }
            const REFTAB: [[usize; 4]; 8] = [
                [0, 4, 5, 6],
                [4, 1, 7, 8],
                [5, 7, 2, 9],
                [6, 8, 9, 3],
                [4, 5, 6, 8],
                [4, 5, 8, 7],
                [5, 6, 8, 9],
                [5, 7, 9, 8],
            ];
            const REVERSE: [bool; 8] = [false, false, false, false, false, true, false, true];
            let ind = el.index();
            for (j, r) in REFTAB.iter().enumerate() {
                let mut nel = Element::new(ElementType::Tet).expect("tet");
                for k in 0..4 {
                    nel[k] = pnums[r[k]];
                }
                nel.set_index(ind);
                nel.flags.reverse = REVERSE[j];
                if elrev {
                    nel.flags.reverse = !nel.flags.reverse;
                    let (a, b) = (nel[2], nel[3]);
                    nel[2] = b;
                    nel[3] = a;
                }
                if j == 0 {
                    *mesh.volume_element_mut(ElementIndex::from_usize(ei)).unwrap_or_else(|| unreachable!()) = nel;
                } else {
                    mesh.add_volume_element(nel);
                }
            }
        }

        // identified edges get identified midpoints
        for i in 1..=mesh.identifications().max_nr() {
            let identmap = mesh.identifications().map(i, mesh.points().len(), false);
            let pairs: Vec<([PointIndex; 2], PointIndex)> = between.iter().collect();
            for (i2, newpi) in pairs {
                let (a, b) = (identmap[pidx(i2[0])], identmap[pidx(i2[1])]);
                if !a.is_valid() || !b.is_valid() {
                    continue;
                }
                if let Some(onewpi) = between.get(&sorted(a, b)) {
                    mesh.identifications_mut().add(newpi, onewpi, i);
                }
            }
        }
        mesh.rebuild_surface_element_lists();
    }
}
