//! Second-order meshes (`Refinement::MakeSecondOrder` of `secondorder.cpp`):
//! every element gets the midpoints of its edges, on the geometry for
//! segments (the edge's `PointBetween`) and surface elements (the face's),
//! straight for volume elements; identified edges get identified midpoints.
//!
//! The midpoints' parents go to `Mesh::mlbetweennodes`, as upstream.
//!
//! `ValidateSecondOrder` / `ValidateRefinedMesh` repair inverted elements
//! by the homotopy from straight midpoints to the curved ones.

use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::{
    Element, Element2d, ElementIndex, ElementType, Mesh, PointGeomInfo, PointIndex, PointType, SegmentIndex,
    SurfaceElementIndex,
};

use crate::basegeom::NetgenGeometry;
use crate::geometry::RefinementGeometry;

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

const BETW_TRIG: [[usize; 3]; 3] = [[1, 2, 3], [0, 2, 4], [0, 1, 5]];
const BETW_QUAD6: [[usize; 3]; 2] = [[0, 1, 4], [3, 2, 5]];
const BETW_QUAD8: [[usize; 3]; 4] = [[0, 1, 4], [3, 2, 5], [0, 3, 6], [1, 2, 7]];
const BETW_TET: [[usize; 3]; 6] = [[0, 1, 4], [0, 2, 5], [0, 3, 6], [1, 2, 7], [1, 3, 8], [2, 3, 9]];
const BETW_PRISM: [[usize; 3]; 6] = [[0, 2, 6], [0, 1, 7], [1, 2, 8], [3, 5, 9], [3, 4, 10], [4, 5, 11]];
const BETW_PRISM15: [[usize; 3]; 9] =
    [[0, 1, 6], [0, 2, 7], [1, 2, 8], [0, 3, 9], [1, 4, 10], [2, 5, 11], [3, 4, 12], [3, 5, 13], [4, 5, 14]];
const BETW_PYRAMID: [[usize; 3]; 8] =
    [[0, 1, 5], [3, 2, 6], [3, 0, 7], [1, 2, 8], [0, 4, 9], [1, 4, 10], [2, 4, 11], [3, 4, 12]];
const BETW_HEX: [[usize; 3]; 12] = [
    [0, 1, 8],
    [2, 3, 9],
    [3, 0, 10],
    [1, 2, 11],
    [4, 5, 12],
    [6, 7, 13],
    [7, 4, 14],
    [5, 6, 15],
    [0, 4, 16],
    [1, 5, 17],
    [2, 6, 18],
    [3, 7, 19],
];

impl NetgenGeometry {
    /// Makes the mesh second order on this geometry, see
    /// [`make_second_order`].
    pub fn make_second_order(&self, mesh: &mut Mesh) {
        make_second_order(self, mesh);
    }
}

/// Makes the mesh second order (`Refinement::MakeSecondOrder` with
/// geometry `geo`): segments become 3-point, triangles 6-point, quads 8-point
/// (6-point with prisms in the mesh), tets 10-point, and so on;
/// existing midpoints of curved surface elements are kept.
pub fn make_second_order(geo: &dyn RefinementGeometry, mesh: &mut Mesh) {
    // SetNP (GetNP): size the multilevel table
    let np = mesh.points().len();
    mesh.set_np(np);
    let mut between: ClosedHashTable<[PointIndex; 2], PointIndex> = ClosedHashTable::new(2 * np + 8);

    for seg in mesh.segments() {
        if seg[2].is_valid() {
            between.set(sorted(seg[0], seg[1]), seg[2]);
        }
    }
    for el in mesh.surface_elements() {
        let (betw, onp): (&[[usize; 3]], usize) = match el.typ() {
            ElementType::Trig6 => (&BETW_TRIG, 3),
            ElementType::Quad6 => (&BETW_QUAD6, 4),
            ElementType::Quad8 => (&BETW_QUAD8, 4),
            _ => (&[], 0),
        };
        if !betw.is_empty() {
            for j in 0..el.np() - onp {
                between.set(sorted(el[betw[j][0]], el[betw[j][1]]), el[onp + j]);
            }
        }
    }

    let thinlayers =
        mesh.volume_elements().iter().any(|e| matches!(e.typ(), ElementType::Prism | ElementType::Prism12));

    for si in 0..mesh.segments().len() {
        let el = mesh.segments()[si];
        let i2 = sorted(el[0], el[1]);
        let mid = match between.get(&i2) {
            Some(m) => m,
            None => {
                let ed = mesh.edge_descriptor(el.index()).expect("edge descriptor");
                let edgenr = ed.edgenr();
                let (p0, p1) = (*mesh.points()[pidx(el[0])].point(), *mesh.points()[pidx(el[1])].point());
                let pb = geo
                    .point_between_edge(
                        &p0,
                        &p1,
                        0.5,
                        ed.surfnr(0),
                        ed.surfnr(1),
                        edgenr,
                        el.epgeominfo(0),
                        el.epgeominfo(1),
                    )
                    .0;
                let layer = mesh.points()[pidx(el[0])].layer();
                let m = mesh.add_point_with(pb, layer, PointType::Edge);
                between.set(i2, m);
                m
            }
        };
        mesh.segment_mut(SegmentIndex::from_usize(si)).unwrap_or_else(|| unreachable!())[2] = mid;
    }

    // surface elements
    for sei in 0..mesh.surface_elements().len() {
        let el = mesh.surface_elements()[sei];
        let (betw, typ, onp): (&[[usize; 3]], ElementType, usize) = match el.typ() {
            ElementType::Trig | ElementType::Trig6 => (&BETW_TRIG, ElementType::Trig6, 3),
            ElementType::Quad | ElementType::Quad6 | ElementType::Quad8 => {
                if thinlayers {
                    (&BETW_QUAD6, ElementType::Quad6, 4)
                } else {
                    (&BETW_QUAD8, ElementType::Quad8, 4)
                }
            }
            t => panic!("Unhandled element in secondorder: {t:?}"),
        };
        let mut newel = Element2d::new(typ).expect("second-order surface element");
        newel.set_index(el.index());
        for j in 0..onp {
            newel[j] = el[j];
            newel.geominfo_mut()[j] = el.geominfo()[j];
        }
        let surfnr = mesh.face_descriptor(el.index()).map_or(0, |fd| fd.surfnr());
        for j in 0..newel.np() - onp {
            let (a, b) = (betw[j][0], betw[j][1]);
            let (pi1, pi2) = (newel[a], newel[b]);
            let i2 = sorted(pi1, pi2);
            if let Some(m) = between.get(&i2) {
                newel[onp + j] = m;
                let (ga, gb) = (el.geominfo()[a], el.geominfo()[b]);
                let mut gi = PointGeomInfo { trignum: ga.trignum, u: 0.5 * (ga.u + gb.u), v: 0.5 * (ga.v + gb.v) };
                // the point may be set by a segment, on the edge curve
                let p = *mesh.points()[pidx(m)].point();
                geo.update_geom_info(surfnr, &p, &mut gi);
                newel.geominfo_mut()[onp + j] = gi;
            } else {
                let (p1, p2) = (*mesh.points()[pidx(pi1)].point(), *mesh.points()[pidx(pi2)].point());
                let (pb, newgi) = geo.point_between(&p1, &p2, 0.5, surfnr, &el.geominfo()[a], &el.geominfo()[b]);
                let layer = mesh.points()[pidx(pi1)].layer();
                let m = mesh.add_point_with(pb, layer, PointType::Surface);
                newel[onp + j] = m;
                newel.geominfo_mut()[onp + j] = newgi;
                between.set(i2, m);
            }
        }
        mesh.set_surface_element(SurfaceElementIndex::from_usize(sei), newel);
    }

    // volume elements
    for ei in 0..mesh.volume_elements().len() {
        let el = mesh.volume_elements()[ei];
        let (betw, typ, onp): (&[[usize; 3]], ElementType, usize) = match el.typ() {
            ElementType::Tet | ElementType::Tet10 => (&BETW_TET, ElementType::Tet10, 4),
            ElementType::Prism | ElementType::Prism12 => (&BETW_PRISM, ElementType::Prism12, 6),
            ElementType::Prism15 => (&BETW_PRISM15, ElementType::Prism15, 6),
            ElementType::Pyramid | ElementType::Pyramid13 => (&BETW_PYRAMID, ElementType::Pyramid13, 5),
            ElementType::Hex | ElementType::Hex20 => (&BETW_HEX, ElementType::Hex20, 8),
            t => panic!("MakeSecondOrder, illegal vol type {t:?}"),
        };
        let mut newel = Element::new(typ).expect("second-order volume element");
        newel.set_index(el.index());
        for j in 0..onp {
            newel[j] = el[j];
        }
        for j in 0..newel.np() - onp {
            let i2 = sorted(newel[betw[j][0]], newel[betw[j][1]]);
            let m = match between.get(&i2) {
                Some(m) => m,
                None => {
                    let (p1, p2) = (*mesh.points()[pidx(i2[0])].point(), *mesh.points()[pidx(i2[1])].point());
                    let layer = mesh.points()[pidx(i2[0])].layer();
                    let m = mesh.add_point_with(netgen_gprim::point::center2(&p1, &p2), layer, PointType::Inner);
                    between.set(i2, m);
                    m
                }
            };
            newel[onp + j] = m;
        }
        mesh.set_volume_element(ElementIndex::from_usize(ei), newel);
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
    let np = mesh.points().len();
    mesh.mlbetweennodes.resize(np, [PointIndex::INVALID; 2]);
    for (i2, newpi) in between.iter() {
        mesh.mlbetweennodes[pidx(newpi)] = i2;
    }
    mesh.rebuild_surface_element_lists();
}

/// Repairs the quadratic tetrahedra of a second-order mesh whose Jacobian
/// is inverted (`Refinement::ValidateSecondOrder`): the parents of each
/// midpoint are taken from the tets, then [`validate_refined_mesh`] runs.
pub fn validate_second_order(mesh: &mut Mesh) {
    const BETWEENTAB: [[usize; 3]; 6] = [[1, 2, 5], [1, 3, 6], [1, 4, 7], [2, 3, 8], [2, 4, 9], [3, 4, 10]];
    let mut parents = vec![[PointIndex::INVALID; 2]; mesh.points().len()];
    for el in mesh.volume_elements() {
        if el.typ() == ElementType::Tet10 {
            for b in BETWEENTAB {
                let p = el.pnums();
                parents[pidx(p[b[2] - 1])] = [p[b[0] - 1], p[b[1] - 1]];
            }
        }
    }
    validate_refined_mesh(mesh, &parents);
}

/// Repairs inverted elements of a refined mesh (`ValidateRefinedMesh`):
/// if some element's Jacobian badness exceeds `1e10`, the points move from
/// the midpoints of their `parents` (straight) towards their positions
/// (boundary points) by the largest homotopy step that leaves no inverted
/// element, with Jacobian smoothing after each step, for up to 100 trials.
/// Interior points are reset to inner points of layer 1, as upstream's
/// assignment from a plain point does. Elements still inverted at steps
/// below `1e-4` are flagged bad.
pub fn validate_refined_mesh(mesh: &mut Mesh, parents: &[[PointIndex; 2]]) {
    use crate::improve3::OptimizeGoal;
    use crate::params::MeshingParameters;
    use netgen_gprim::point::center2;
    use netgen_mesh::MeshPoint;
    let ne = mesh.volume_elements().len();
    let mut cnttrials = 100;
    let mut wrongels = 0;
    for i in 0..ne {
        let bad = mesh.volume_elements()[i].calc_jacobian_badness(mesh.points()) > 1e10;
        mesh.volume_elements_raw_mut()[i].flags.badel = bad;
        if bad {
            wrongels += 1;
        }
    }
    let mut facok = 0.0;
    let mut illegalels = vec![false; ne];
    if wrongels > 0 {
        let np = mesh.points().len();
        let should: Vec<_> = mesh.points().iter().map(|p| *p.point()).collect();
        let mut can = should.clone();
        for (pi, par) in parents.iter().enumerate() {
            if par[0].is_valid() {
                can[pi] = center2(&can[pidx(par[0])], &can[pidx(par[1])]);
            }
        }
        let mut boundp = vec![false; np];
        for sel in mesh.surface_elements() {
            for &p in sel.pnums() {
                boundp[pidx(p)] = true;
            }
        }
        let mut lam: f64 = 0.5;
        while facok < 1. - 1e-8 && cnttrials > 0 {
            lam *= 4.;
            if lam > 2. {
                lam = 2.;
            }
            let mut factry;
            loop {
                lam *= 0.5;
                cnttrials -= 1;
                factry = lam + (1. - lam) * facok;
                for pi in 0..np {
                    if boundp[pi] {
                        let c = mesh.points_mut()[pi].coords_mut();
                        for j in 0..3 {
                            c[j] = lam * should[pi][j] + (1. - lam) * can[pi][j];
                        }
                    } else {
                        mesh.points_mut()[pi] = MeshPoint::new(can[pi], 1, PointType::Inner);
                    }
                }
                wrongels = 0;
                for i in 0..ne {
                    if !illegalels[i] && mesh.volume_elements()[i].calc_jacobian_badness(mesh.points()) > 1e10 {
                        wrongels += 1;
                        mesh.volume_elements_raw_mut()[i].flags.badel = true;
                        if lam < 1e-4 {
                            illegalels[i] = true;
                        }
                    } else {
                        mesh.volume_elements_raw_mut()[i].flags.badel = false;
                    }
                }
                if !(wrongels > 0 && cnttrials > 0) {
                    break;
                }
            }
            mesh.calc_surfaces_of_node();
            crate::smoothing3::improve_mesh_jacobian(mesh, &MeshingParameters::default(), OptimizeGoal::WorstCase);
            facok = factry;
            for pi in 0..np {
                can[pi] = *mesh.points()[pi].point();
            }
        }
    }
    for (i, &illegal) in illegalels.iter().enumerate() {
        mesh.volume_elements_raw_mut()[i].flags.badel = illegal;
    }
}
