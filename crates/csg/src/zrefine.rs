//! Z-refinement of prism layers between close surfaces (`zrefine.cpp`):
//! tets and pyramids at identified points become (degenerate) prisms, the
//! layers are split by the close surface identifications' levels or slices,
//! and prisms collapsed at one edge become pyramids or tets again.
//! Upstream's `SelectSingularEdges` has no effect on the result and is
//! not ported.

use netgen_gprim::point::center2;
use netgen_mesh::element::{Element, Element2d, ElementType, Segment};
use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::index::{ElementIndex, PointIndex, SegmentIndex, SurfaceElementIndex};
use netgen_mesh::{EdgePointGeomInfo, Mesh};

use crate::csgeom::CsGeometry;
use crate::identify::IdentKind;

fn sorted2(a: PointIndex, b: PointIndex) -> [PointIndex; 2] {
    if a <= b {
        [a, b]
    } else {
        [b, a]
    }
}

fn pt(mesh: &Mesh, pi: PointIndex) -> netgen_gprim::Point3 {
    *mesh.points()[pi.idx().expect("valid point")].point()
}

/// `ZRefinement`: refines the prism layers of `mesh` made by `geom`'s close
/// surface identifications.
pub fn z_refinement(mesh: &mut Mesh, geom: &CsGeometry) {
    make_prisms_close_points(mesh);
    refine_prisms(mesh, geom);
    combine_singular_prisms(mesh);
}

/// `MakePrismsClosePoints`: elements with an edge between identified
/// points become prisms, triangles quads (changing in place as upstream
/// does while it scans the edges).
fn make_prisms_close_points(mesh: &mut Mesh) {
    for i in 0..mesh.volume_elements().len() {
        let mut el = mesh.volume_elements()[i];
        let ident = mesh.identifications();
        if el.typ() == ElementType::Tet {
            for j in 1..=3usize {
                for k in j + 1..=4usize {
                    let edge = sorted2(el[j - 1], el[k - 1]);
                    if ident.used_symmetric(el[j - 1], el[k - 1]) {
                        let mut pi3 = 1;
                        while pi3 == j || pi3 == k {
                            pi3 += 1;
                        }
                        let pi4 = 10 - j - k - pi3;
                        let (p3, p4) = (el[pi3 - 1], el[pi4 - 1]);
                        el.set_typ(ElementType::Prism).unwrap_or_else(|_| unreachable!());
                        el[0] = edge[0];
                        el[1] = p3;
                        el[2] = p4;
                        el[3] = edge[1];
                        el[4] = p3;
                        el[5] = p4;
                    }
                }
            }
        }
        if el.typ() == ElementType::Pyramid {
            for j in 0..=1usize {
                let (pi1, pi2, pi3, pi4) = (el[j % 4], el[(j + 1) % 4], el[(j + 2) % 4], el[(j + 3) % 4]);
                let pi5 = el[4];
                if ident.used_symmetric(pi1, pi4) && ident.used_symmetric(pi2, pi3) {
                    el.set_typ(ElementType::Prism).unwrap_or_else(|_| unreachable!());
                    el[0] = pi1;
                    el[1] = pi2;
                    el[2] = pi5;
                    el[3] = pi4;
                    el[4] = pi3;
                    el[5] = pi5;
                }
            }
        }
        *mesh.volume_element_mut(ElementIndex::from_usize(i)).expect("element") = el;
    }
    for i in 0..mesh.surface_elements().len() {
        let mut el = mesh.surface_elements()[i];
        if el.typ() != ElementType::Trig {
            continue;
        }
        let ident = mesh.identifications();
        for j in 1..=3usize {
            let k = (j % 3) + 1;
            if ident.used_symmetric(el[j - 1], el[k - 1]) {
                let pi3 = 6 - j - k;
                let (p3, p1, p2) = (el[pi3 - 1], el[j - 1], el[k - 1]);
                el.set_typ(ElementType::Quad).unwrap_or_else(|_| unreachable!());
                el[0] = p2;
                el[1] = p3;
                el[2] = p3;
                el[3] = p1;
            }
        }
        *mesh.surface_element_mut(SurfaceElementIndex::from_usize(i)).expect("element") = el;
    }
}

#[derive(Clone, Copy)]
struct RefEdge {
    pts: [PointIndex; 2],
    levels: i32,
}

#[derive(Clone, Copy)]
struct RefSliceEdge {
    pts: [PointIndex; 2],
    idnr: i32,
    slicenr: i32,
}

/// `RefinePrisms`
fn refine_prisms(mesh: &mut Mesh, geom: &CsGeometry) {
    let close = |idnr: i32| match geom.identifications.get((idnr - 1) as usize).map(|id| &id.kind) {
        Some(IdentKind::CloseSurfaces(cs)) => Some(cs),
        _ => None,
    };
    let mut ref_uniform: Vec<RefEdge> = Vec::new();
    let mut ref_singular: Vec<RefEdge> = Vec::new();
    let mut ref_slices: Vec<RefSliceEdge> = Vec::new();
    // upstream's bit array is one too short and read 1-based; Set() fills
    // whole bytes, so the extra bit reads as set
    let mut first_id = vec![true; geom.identifications.len() + 1];
    for ([pi1, pi2], idnr) in mesh.identifications().all_pairs() {
        if let Some(csid) = close(idnr) {
            if csid.slices.is_empty() {
                if first_id[idnr as usize] {
                    first_id[idnr as usize] = false;
                    ref_uniform.push(RefEdge { pts: [pi1, pi2], levels: csid.ref_levels });
                    ref_singular.push(RefEdge { pts: [pi1, pi2], levels: csid.ref_levels_s1 });
                    ref_singular.push(RefEdge { pts: [pi2, pi1], levels: csid.ref_levels_s2 });
                }
            } else {
                ref_slices.push(RefSliceEdge { pts: [pi1, pi2], idnr, slicenr: csid.slices.len() as i32 });
            }
        }
    }

    loop {
        let mut refedges: ClosedHashTable<[PointIndex; 2], PointIndex> =
            ClosedHashTable::new(mesh.surface_elements().len() + 1);
        let mut found = false;
        let oldsize = ref_uniform.len();
        for i in 0..oldsize {
            let RefEdge { pts: [pi1, pi2], levels } = ref_uniform[i];
            if levels > 0 {
                let edge = sorted2(pi1, pi2);
                // upstream leaves the new point invalid if the edge was
                // already cut; the existing point is used here
                let npi = match refedges.get(&edge) {
                    Some(p) => p,
                    None => {
                        let np = center2(&pt(mesh, pi1), &pt(mesh, pi2));
                        let p = mesh.add_point(np);
                        refedges.set(edge, p);
                        found = true;
                        p
                    }
                };
                ref_uniform[i] = RefEdge { pts: [pi1, npi], levels: levels - 1 };
                ref_uniform.push(RefEdge { pts: [pi2, npi], levels: levels - 1 });
            }
        }
        for r in &mut ref_singular {
            let RefEdge { pts: [pi1, pi2], levels } = *r;
            if levels > 0 {
                let edge = sorted2(pi1, pi2);
                let npi = match refedges.get(&edge) {
                    Some(p) => p,
                    None => {
                        let np = center2(&pt(mesh, pi1), &pt(mesh, pi2));
                        let p = mesh.add_point(np);
                        refedges.set(edge, p);
                        found = true;
                        p
                    }
                };
                *r = RefEdge { pts: [pi1, npi], levels: levels - 1 };
            }
        }
        for r in &mut ref_slices {
            let [pi1, pi2] = r.pts;
            if r.slicenr > 0 {
                let csid = close(r.idnr).expect("close surface identification");
                let edge = sorted2(pi1, pi2);
                let npi = match refedges.get(&edge) {
                    Some(p) => p,
                    None => {
                        let slices = &csid.slices;
                        let slicefac = slices[(r.slicenr - 1) as usize];
                        let slicefaclast =
                            if r.slicenr as usize == slices.len() { 1.0 } else { slices[r.slicenr as usize] };
                        let (p1, p2) = (pt(mesh, pi1), pt(mesh, pi2));
                        let np = p1 + (slicefac / slicefaclast) * (p2 - p1);
                        let p = mesh.add_point(np);
                        refedges.set(edge, p);
                        found = true;
                        p
                    }
                };
                r.pts[1] = npi;
                r.slicenr -= 1;
            }
        }
        if !found {
            break;
        }

        // closure: prisms with refined and unrefined edges get all refined
        loop {
            let mut change = false;
            for el in mesh.volume_elements().to_vec() {
                if el.typ() != ElementType::Prism {
                    continue;
                }
                let (mut hasref, mut hasnonref) = (false, false);
                for j in 0..3 {
                    let (pi1, pi2) = (el[j], el[j + 3]);
                    if pi1 != pi2 {
                        if refedges.contains(&sorted2(pi1, pi2)) {
                            hasref = true;
                        } else {
                            hasnonref = true;
                        }
                    }
                }
                if hasref && hasnonref {
                    change = true;
                    for j in 0..3 {
                        let (pi1, pi2) = (el[j], el[j + 3]);
                        let edge = sorted2(pi1, pi2);
                        if !refedges.contains(&edge) {
                            let np = center2(&pt(mesh, pi1), &pt(mesh, pi2));
                            let npi = mesh.add_point(np);
                            refedges.set(edge, npi);
                        }
                    }
                }
            }
            if !change {
                break;
            }
        }

        // segments
        for i in 0..mesh.segments().len() {
            let el = mesh.segments()[i];
            let Some(pnew) = refedges.get(&sorted2(el[0], el[1])) else { continue };
            let ngi = EdgePointGeomInfo::default();
            let mut ns1: Segment = el;
            let mut ns2: Segment = el;
            ns1[1] = pnew;
            *ns1.epgeominfo_mut(1) = ngi;
            ns2[0] = pnew;
            *ns2.epgeominfo_mut(0) = ngi;
            *mesh.segment_mut(SegmentIndex::from_usize(i)).expect("segment") = ns1;
            mesh.add_segment(ns2);
        }

        // prisms
        for i in 0..mesh.volume_elements().len() {
            let el = mesh.volume_elements()[i];
            if el.np() != 6 {
                continue;
            }
            let mut npi = [PointIndex::INVALID; 3];
            for j in 0..3 {
                let (pi1, pi2) = (el[j], el[j + 3]);
                npi[j] = if pi1 == pi2 { pi1 } else { refedges.get(&sorted2(pi1, pi2)).unwrap_or(PointIndex::INVALID) };
            }
            if npi[0].is_valid() {
                let mut nel1 = Element::from_np(6).unwrap_or_else(|_| unreachable!());
                let mut nel2 = nel1;
                for j in 0..3 {
                    nel1[j] = el[j];
                    nel1[j + 3] = npi[j];
                    nel2[j] = npi[j];
                    nel2[j + 3] = el[j + 3];
                }
                nel1.set_index(el.index());
                nel2.set_index(el.index());
                *mesh.volume_element_mut(ElementIndex::from_usize(i)).expect("element") = nel1;
                mesh.add_volume_element(nel2);
            }
        }

        // quads
        let oldnse = mesh.surface_elements().len();
        for i in 0..oldnse {
            let el = mesh.surface_elements()[i];
            if el.typ() != ElementType::Quad {
                continue;
            }
            let index = el.index();
            let mut npi = [PointIndex::INVALID; 2];
            for (j, (pi1, pi2)) in [(el[0], el[3]), (el[1], el[2])].into_iter().enumerate() {
                npi[j] = if pi1 == pi2 { pi1 } else { refedges.get(&sorted2(pi1, pi2)).unwrap_or(PointIndex::INVALID) };
            }
            if npi[0].is_valid() {
                let mut nel1 = Element2d::new(ElementType::Quad).unwrap_or_else(|_| unreachable!());
                let mut nel2 = nel1;
                for j in 0..4 {
                    nel1[j] = el[j];
                    nel2[j] = el[j];
                }
                nel1[2] = npi[1];
                nel1[3] = npi[0];
                nel2[0] = npi[0];
                nel2[1] = npi[1];
                nel1.set_index(index);
                nel2.set_index(index);
                *mesh.surface_element_mut(SurfaceElementIndex::from_usize(i)).expect("element") = nel1;
                mesh.add_surface_element(nel2);
                let si = mesh.face_descriptor(index).expect("face descriptor").surfnr();
                for p in npi {
                    let mut hp = pt(mesh, p);
                    geom.surface(si as usize).project(&mut hp);
                    mesh.points_mut()[p.idx().expect("valid point")].set_point(hp);
                }
            }
        }
        mesh.rebuild_surface_element_lists();
    }
}

/// `CombineSingularPrisms`: prisms collapsed at their third (and second)
/// vertical edge become pyramids (tets).
fn combine_singular_prisms(mesh: &mut Mesh) {
    for i in 0..mesh.volume_elements().len() {
        let mut el = mesh.volume_elements()[i];
        if el.typ() != ElementType::Prism {
            continue;
        }
        if el[2] == el[5] {
            if el[1] == el[4] {
                el.set_typ(ElementType::Tet).unwrap_or_else(|_| unreachable!());
            } else {
                el.set_typ(ElementType::Pyramid).unwrap_or_else(|_| unreachable!());
                let pnr5 = el[2];
                el[2] = el[4];
                el[4] = pnr5;
            }
            *mesh.volume_element_mut(ElementIndex::from_usize(i)).expect("element") = el;
        }
    }
}
