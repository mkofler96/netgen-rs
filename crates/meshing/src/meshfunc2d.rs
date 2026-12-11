//! Optimization of 2D meshes (`Optimize2d` of `meshfunc2d.cpp`).

use netgen_mesh::{FaceRegionIndex, Mesh};

use crate::geometry::SurfaceGeometry;
use crate::improve2::MeshOptimize2d;
use crate::params::MeshingParameters;

/// Optimizes a planar mesh (`Optimize2d`): `mp.optsteps2d` times the steps
/// of `mp.optimize2d` (`s`/`S` topological/metric edge swapping, `m`
/// smoothing, `c` combining) on face `faceindex`, or on all faces at once
/// if it is invalid; with mixed elements and no quad meshing, swapping goes
/// face by face. Then `Compress`.
///
/// # Panics
///
/// For second-order meshes (upstream makes them linear and second order
/// again afterwards; not ported).
pub fn optimize_2d(mesh: &mut Mesh, geo: &dyn SurfaceGeometry, mp: &MeshingParameters, faceindex: FaceRegionIndex) {
    mesh.calc_surfaces_of_node();
    let nv = mesh.compute_nvertices();
    assert!(mesh.points().len() <= nv, "Optimize2d of second-order meshes is not ported");
    mesh.compress();

    let mut optimize_swap_separate_faces = false;
    if !mp.quad && mesh.surface_elements().iter().any(|el| el.np() != 3) {
        optimize_swap_separate_faces = true;
    }
    if faceindex.is_valid() {
        optimize_swap_separate_faces = false;
    }

    for _ in 0..mp.optsteps2d {
        for step in mp.optimize2d.chars() {
            let nfd = mesh.nfd();
            let mut meshopt = MeshOptimize2d::new(mesh, geo);
            meshopt.set_metric_weight(mp.elsizeweight);
            meshopt.set_face_index(faceindex);
            match step {
                's' | 'S' => {
                    let usemetric = step == 'S';
                    if optimize_swap_separate_faces {
                        for fi in 0..nfd {
                            meshopt.set_face_index(FaceRegionIndex::from_usize(fi));
                            meshopt.edge_swapping(usemetric);
                        }
                    } else {
                        meshopt.edge_swapping(usemetric);
                    }
                }
                'm' => meshopt.improve_mesh(mp),
                'c' => meshopt.combine_improve(),
                // upstream prints "Optimization code ... not defined"
                _ => {}
            }
        }
    }
    mesh.compress();
}
