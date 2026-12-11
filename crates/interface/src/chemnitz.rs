//! The Chemnitz format (`wuchemnitz.cpp`): vertices, edges, faces and
//! tetrahedra numbered by first appearance.

use std::collections::HashMap;
use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::index::PointIndex;
use netgen_mesh::Mesh;

use crate::{save, FormatError, WriteOptions};

/// `WriteUserChemnitz`; volume elements count as tetrahedra (their first
/// four points), like upstream.
pub fn write_chemnitz_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let vol: Vec<[PointIndex; 4]> = mesh.volume_elements().iter().map(|e| [e[0], e[1], e[2], e[3]]).collect();
    let mut faceindex: HashMap<[PointIndex; 3], usize> = HashMap::new();
    let mut faces: Vec<[PointIndex; 3]> = Vec::new();
    let mut volfaces: Vec<[usize; 4]> = Vec::new();
    const FACEPOINTS: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];
    for vp in &vol {
        let mut vf = [0; 4];
        for (j, fp) in FACEPOINTS.iter().enumerate() {
            let mut i3 = [vp[fp[0]], vp[fp[1]], vp[fp[2]]];
            i3.sort();
            let n = faces.len();
            vf[j] = *faceindex.entry(i3).or_insert_with(|| {
                faces.push(i3);
                n + 1
            });
        }
        volfaces.push(vf);
    }
    let mut edgeindex: HashMap<[PointIndex; 2], usize> = HashMap::new();
    let mut edges: Vec<[PointIndex; 2]> = Vec::new();
    let mut faceedges: Vec<[usize; 3]> = Vec::new();
    const EDGEPOINTS: [[usize; 2]; 3] = [[1, 2], [0, 2], [0, 1]];
    for fp in &faces {
        let mut fe = [0; 3];
        for (j, ep) in EDGEPOINTS.iter().enumerate() {
            let mut i2 = [fp[ep[0]], fp[ep[1]]];
            i2.sort();
            let n = edges.len();
            fe[j] = *edgeindex.entry(i2).or_insert_with(|| {
                edges.push(i2);
                n + 1
            });
        }
        faceedges.push(fe);
    }
    let mut o = Ostream::default();
    for l in [
        "#VERSION: 1.0",
        "#PROGRAM: NETGEN",
        "#EQN_TYPE: POISSON",
        "#DIMENSION: 3D",
        "#DEG_OF_FREE: 1",
        "#DESCRIPTION: I don't know",
        "##RENUM: not done",
        "#USER: Kleinzen",
        "DATE: 10.06.1996",
    ] {
        o.s(l).endl();
    }
    let np = mesh.points().len();
    o.s("#HEADER:   8").endl();
    o.i(np as i64).s("  ").i(edges.len() as i64).s("  ").i(faces.len() as i64).s("  ").i(vol.len() as i64);
    o.s("  0  0  0  0").endl();
    o.s("#VERTEX:   ").i(np as i64).endl();
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.s("  ").i(i as i64 + 1).s("  ").f(p[0]).s("  ").f(p[1]).s("  ").f(p[2]).endl();
    }
    o.s("#EDGE:  ").i(edges.len() as i64).endl();
    for (i, e) in edges.iter().enumerate() {
        o.s("  ").i(i as i64 + 1).s("  1  ").i(e[0].nr1()).s("  ").i(e[1].nr1()).s("  0").endl();
    }
    o.s("#FACE:  ").i(faces.len() as i64).endl();
    for (i, fe) in faceedges.iter().enumerate() {
        o.s("  ").i(i as i64 + 1).s("  1  3  ");
        o.i(fe[0] as i64).s("  ").i(fe[1] as i64).s("  ").i(fe[2] as i64).endl();
    }
    o.s("#SOLID:  ").i(vol.len() as i64).endl();
    for (i, vf) in volfaces.iter().enumerate() {
        o.s("  ").i(i as i64 + 1).s("  1  4  ");
        o.i(vf[0] as i64).s("  ").i(vf[1] as i64).s("  ").i(vf[2] as i64).s("  ").i(vf[3] as i64).endl();
    }
    o.s("#END_OF_DATA").endl();
    save(path, o)
}
