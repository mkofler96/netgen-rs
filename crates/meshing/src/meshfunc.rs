//! Volume meshing drivers (`meshfunc.cpp`).

use netgen_mesh::Mesh;

use crate::improve3::{MeshOptimize3d, OptimizeGoal};
use crate::params::MeshingParameters;

/// Optimizes a volume mesh (`OptimizeVolume`): first only elements worse
/// than 1000 with the split and swap steps of `mp.optimize3d`, then all
/// elements with every step of `mp.optimize3d` (`c` combine, `d` split,
/// `D` split2, `s` swap, `t` swap2, `m`/`M` smoothing), `mp.optsteps3d`
/// times each.
///
/// # Panics
///
/// On the step `j` (`ImproveMeshJacobian`), which is not ported yet.
pub fn optimize_volume(mp: &MeshingParameters, mesh: &mut Mesh) {
    mesh.calc_surfaces_of_node();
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
                'j' => panic!("ImproveMeshJacobian is not ported"),
                _ => {}
            }
        }
    }
}
