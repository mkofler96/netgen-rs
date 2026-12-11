//! Anisotropic clusters (`clusters.cpp`): vertices, edges, faces and
//! elements of degenerate prism, pyramid, hex and flat tet stacks joined
//! into clusters, each represented by one node number.
//!
//! Node numbers are 1-based over vertices, then edges, faces and elements
//! of the mesh's topology numbering ([`Mesh::topology_numbering`]).

use std::collections::HashMap;

use crate::element::ElementType;
use crate::index::PointIndex;
use crate::mesh::Mesh;

/// The clusters of a mesh (`AnisotropicClusters`).
#[derive(Clone, Debug, Default)]
pub struct AnisotropicClusters {
    nv: usize,
    ned: usize,
    nfa: usize,
    cluster_reps: Vec<i32>,
}

fn sorted_key(v: &[PointIndex]) -> Vec<PointIndex> {
    let mut k = v.to_vec();
    k.sort();
    k
}

const HEX_CLUSTER: [usize; 27] = [1, 2, 3, 4, 1, 2, 3, 4, 5, 6, 7, 8, 5, 6, 7, 8, 1, 2, 3, 4, 9, 9, 5, 8, 6, 7, 9];
const PRISM_CLUSTER: [usize; 21] = [1, 2, 3, 1, 2, 3, 4, 5, 6, 4, 5, 6, 3, 1, 2, 7, 7, 4, 5, 6, 7];
const PYRAMID_CLUSTER: [usize; 19] = [1, 2, 2, 1, 3, 4, 2, 1, 4, 6, 5, 5, 6, 7, 5, 7, 6, 4, 7];
const TET_CLUSTER14: [usize; 15] = [1, 2, 3, 1, 1, 4, 5, 4, 5, 6, 7, 5, 4, 7, 7];
const TET_CLUSTER12: [usize; 15] = [1, 1, 2, 3, 4, 4, 5, 1, 6, 6, 7, 7, 4, 6, 7];
const TET_CLUSTER13: [usize; 15] = [1, 2, 1, 3, 4, 6, 4, 5, 1, 5, 7, 4, 7, 5, 7];
const TET_CLUSTER23: [usize; 15] = [2, 1, 1, 3, 6, 5, 5, 4, 4, 1, 5, 7, 7, 4, 7];
const TET_CLUSTER24: [usize; 15] = [2, 1, 3, 1, 4, 1, 5, 4, 6, 5, 5, 7, 4, 7, 7];
const TET_CLUSTER34: [usize; 15] = [2, 3, 1, 1, 4, 5, 1, 6, 4, 5, 5, 4, 7, 7, 7];

impl AnisotropicClusters {
    /// `Update`: the clusters of `mesh` with its current topology
    /// numbering.
    pub fn new(mesh: &Mesh) -> Self {
        let t = mesh.topology_numbering();
        let nv = mesh.compute_nvertices();
        let ned = t.edges.len();
        let nfa = t.faces.len();
        let ne = mesh.volume_elements().len();
        let mut edge_of: HashMap<[PointIndex; 2], usize> = HashMap::new();
        for (i, e) in t.edges.iter().enumerate() {
            edge_of.insert(if e[0] <= e[1] { [e[0], e[1]] } else { [e[1], e[0]] }, i);
        }
        let mut face_of: HashMap<Vec<PointIndex>, usize> = HashMap::new();
        for (i, f) in t.faces.iter().enumerate() {
            face_of.insert(sorted_key(&f[..if f[3].is_valid() { 4 } else { 3 }]), i);
        }
        let edge_nr = |a: PointIndex, b: PointIndex| edge_of[&if a <= b { [a, b] } else { [b, a] }] + 1;
        let mut cluster_reps = vec![-1i32; nv + ned + nfa + ne];
        let mut llist = vec![0i32; nv + ned + nfa + ne];

        // the node numbers of a volume element: vertices, edges, faces, itself
        let volume_nodes = |i: usize| -> Vec<i32> {
            let el = &mesh.volume_elements()[i];
            let typ = el.typ();
            let mut nnums: Vec<i32> = el.vertices().iter().map(|p| p.nr0() + 1).collect();
            for e in typ.edges() {
                nnums.push((nv + edge_nr(el[e[0] as usize], el[e[1] as usize])) as i32);
            }
            for f in typ.faces() {
                let vs: Vec<PointIndex> = f.iter().filter(|&&v| v >= 0).map(|&v| el[v as usize]).collect();
                nnums.push((nv + ned + face_of[&sorted_key(&vs)] + 1) as i32);
            }
            nnums.push((nv + ned + nfa + i + 1) as i32);
            nnums
        };
        for i in 0..ne {
            for n in volume_nodes(i) {
                cluster_reps[(n - 1) as usize] = n;
            }
        }
        for el in mesh.surface_elements() {
            let typ = el.typ();
            let mut nnums: Vec<i32> = el.vertices().iter().map(|p| p.nr0() + 1).collect();
            for e in typ.edges() {
                nnums.push((nv + edge_nr(el[e[0] as usize], el[e[1] as usize])) as i32);
            }
            // upstream adds the face number without the vertex and edge offset
            nnums.push((face_of[&sorted_key(el.vertices())] + 1) as i32);
            for n in nnums {
                cluster_reps[(n - 1) as usize] = n;
            }
        }

        loop {
            let mut changed = false;
            for i in 0..ne {
                let el = &mesh.volume_elements()[i];
                let rep = |k: usize| cluster_reps[el[k].nr0() as usize];
                let clustertab: Option<&[usize]> = match el.typ() {
                    ElementType::Prism | ElementType::Prism12 => Some(&PRISM_CLUSTER),
                    ElementType::Hex => Some(&HEX_CLUSTER),
                    ElementType::Pyramid => Some(&PYRAMID_CLUSTER),
                    ElementType::Tet | ElementType::Tet10 => {
                        if rep(0) == rep(1) {
                            Some(&TET_CLUSTER12)
                        } else if rep(0) == rep(2) {
                            Some(&TET_CLUSTER13)
                        } else if rep(0) == rep(3) {
                            Some(&TET_CLUSTER14)
                        } else if rep(1) == rep(2) {
                            Some(&TET_CLUSTER23)
                        } else if rep(1) == rep(3) {
                            Some(&TET_CLUSTER24)
                        } else if rep(2) == rep(3) {
                            Some(&TET_CLUSTER34)
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                let Some(clustertab) = clustertab else { continue };
                let nnums = volume_nodes(i);
                for j in 0..nnums.len() {
                    for k in 0..j {
                        if clustertab[j] != clustertab[k] {
                            continue;
                        }
                        let (mut jj, mut kk) = (nnums[j], nnums[k]);
                        if cluster_reps[(kk - 1) as usize] < cluster_reps[(jj - 1) as usize] {
                            std::mem::swap(&mut jj, &mut kk);
                        }
                        if cluster_reps[(jj - 1) as usize] < cluster_reps[(kk - 1) as usize] {
                            let rep = cluster_reps[(jj - 1) as usize];
                            let mut next = cluster_reps[(kk - 1) as usize];
                            loop {
                                let cur = next;
                                next = llist[(next - 1) as usize];
                                cluster_reps[(cur - 1) as usize] = rep;
                                llist[(cur - 1) as usize] = llist[(rep - 1) as usize];
                                llist[(rep - 1) as usize] = cur;
                                if next == 0 {
                                    break;
                                }
                            }
                            changed = true;
                        }
                    }
                }
            }
            if !changed {
                break;
            }
        }
        Self { nv, ned, nfa, cluster_reps }
    }

    /// `GetVertexRepresentant` (1-based).
    pub fn vertex_representant(&self, vnr: usize) -> i32 {
        self.cluster_reps[vnr - 1]
    }

    /// `GetEdgeRepresentant` (1-based).
    pub fn edge_representant(&self, ednr: usize) -> i32 {
        self.cluster_reps[self.nv + ednr - 1]
    }

    /// `GetFaceRepresentant` (1-based).
    pub fn face_representant(&self, fnr: usize) -> i32 {
        self.cluster_reps[self.nv + self.ned + fnr - 1]
    }

    /// `GetElementRepresentant` (1-based).
    pub fn element_representant(&self, enr: usize) -> i32 {
        self.cluster_reps[self.nv + self.ned + self.nfa + enr - 1]
    }

    /// Numbers of vertices, edges, faces and elements.
    pub fn sizes(&self) -> [usize; 4] {
        [self.nv, self.ned, self.nfa, self.cluster_reps.len() - self.nv - self.ned - self.nfa]
    }
}
