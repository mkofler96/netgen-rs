//! Element quality checks after refinement (`validate.cpp`): the badness
//! the elements would have with new points at their parents' midpoints,
//! elements that got worse, and the region around them.
//!
//! Upstream's `RepairBisection` is not ported: `Bisect` never calls it
//! (its `do_repair` is forced off), and it needs the surface variants of
//! the Jacobian smoother and swapper.

use netgen_gprim::point::center2;
use netgen_mesh::index::PointIndex;
use netgen_mesh::Mesh;

/// `GetPureBadness`: the worst Jacobian badness of the elements at each
/// point with the new points (by `isnewpoint`) moved to their parents'
/// midpoint (`mlbetweennodes`); the last entry is the overall worst.
/// Unused points have -1. The mesh is left unchanged.
pub fn get_pure_badness(mesh: &mut Mesh, isnewpoint: &[bool]) -> Vec<f64> {
    let np = mesh.points().len();
    let mut pure_badness = vec![-1.0f64; np + 1];
    let backup: Vec<_> = mesh.points().iter().map(|p| *p.point()).collect();
    for i in 0..np {
        let [a, b] = mesh.mlbetweennodes.get(i).copied().unwrap_or([PointIndex::INVALID; 2]);
        if isnewpoint.get(i).copied().unwrap_or(false) && a.is_valid() {
            let c = center2(
                mesh.points()[a.idx().expect("parent")].point(),
                mesh.points()[b.idx().expect("parent")].point(),
            );
            mesh.points_mut()[i].set_point(c);
        }
    }
    for el in mesh.volume_elements() {
        let bad = el.calc_jacobian_badness(mesh.points());
        for &p in el.pnums() {
            let k = p.idx().expect("valid point");
            if bad > pure_badness[k] {
                pure_badness[k] = bad;
            }
        }
        if bad > pure_badness[np] {
            pure_badness[np] = bad;
        }
    }
    for (i, p) in backup.into_iter().enumerate() {
        mesh.points_mut()[i].set_point(p);
    }
    pure_badness
}

/// The result of [`validate`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Validation {
    /// The elements with badness above 1e10 or worse than allowed (0-based).
    pub bad_elements: Vec<usize>,
    /// The largest worsening, -1 if not computed (`max_worsening <= 0`).
    pub worsening: f64,
    /// Per element, its badness over the pure badness (`quality_loss`);
    /// zero where not computed.
    pub quality_loss: Vec<f64>,
}

/// `Validate`: the elements whose Jacobian badness exceeds 1e10 or
/// `max_worsening` times the pure badness (of their points with
/// `uselocalworsening`, else the overall), and the worst ratio.
pub fn validate(mesh: &Mesh, pure_badness: &[f64], max_worsening: f64, uselocalworsening: bool) -> Validation {
    let ne = mesh.volume_elements().len();
    let mut res = Validation { bad_elements: Vec::new(), worsening: -1.0, quality_loss: vec![0.0; ne] };
    let mut loc_pure_badness = -1.0f64;
    if !uselocalworsening {
        loc_pure_badness = *pure_badness.last().expect("pure badness");
    }
    for (i, el) in mesh.volume_elements().iter().enumerate() {
        if uselocalworsening {
            loc_pure_badness = -1.0;
            for &p in el.pnums() {
                let pb = pure_badness[p.idx().expect("valid point")];
                if pb > loc_pure_badness {
                    loc_pure_badness = pb;
                }
            }
        }
        let bad = el.calc_jacobian_badness(mesh.points());
        if bad > 1e10 || (max_worsening > 0.0 && bad > loc_pure_badness * max_worsening) {
            res.bad_elements.push(i);
        }
        if max_worsening > 0.0 {
            let actw = bad / loc_pure_badness;
            res.quality_loss[i] = actw;
            if actw > res.worsening {
                res.worsening = actw;
            }
        }
    }
    res
}

/// `GetWorkingArea`: the bad elements grown by `width` layers of elements
/// through shared points, and their points.
pub fn get_working_area(mesh: &Mesh, bad_elements: &[usize], width: usize) -> (Vec<bool>, Vec<bool>) {
    let ne = mesh.volume_elements().len();
    let mut working_elements = vec![false; ne];
    let mut working_points = vec![false; mesh.points().len()];
    let pk = |p: PointIndex| p.idx().expect("valid point");
    for &b in bad_elements {
        working_elements[b] = true;
        for &p in mesh.volume_elements()[b].pnums() {
            working_points[pk(p)] = true;
        }
    }
    for _ in 0..width {
        for (j, el) in mesh.volume_elements().iter().enumerate() {
            if !working_elements[j] && el.pnums().iter().any(|&p| working_points[pk(p)]) {
                working_elements[j] = true;
            }
        }
        for (j, el) in mesh.volume_elements().iter().enumerate() {
            if working_elements[j] {
                for &p in el.pnums() {
                    working_points[pk(p)] = true;
                }
            }
        }
    }
    (working_elements, working_points)
}
