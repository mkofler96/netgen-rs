//! The CST TET format (`writetet.cpp`): pure tetrahedral meshes with
//! numbered edges and faces and periodic master/minion tables.
//!
//! The user data a mesh read from a TET file carries upstream is not
//! kept, so meshes are written with the defaults (version 2.0, or 1.1
//! when boundary conditions and domains overlap).

use std::collections::HashMap;
use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::PointIndex;
use netgen_mesh::region::EdgeRegion;
use netgen_mesh::Mesh;

use crate::writeuser::bcprop;
use crate::{save, FormatError, WriteOptions};

fn rotate_min_first(mut i3: [PointIndex; 3]) -> [PointIndex; 3] {
    let mut minpos = 0;
    for j in 1..3 {
        if i3[j] < i3[minpos] {
            minpos = j;
        }
    }
    if minpos == 1 {
        i3 = [i3[1], i3[2], i3[0]];
    } else if minpos == 2 {
        i3 = [i3[2], i3[0], i3[1]];
    }
    i3
}

struct Numbering {
    edgenumbers: HashMap<[PointIndex; 2], i32>,
    edge2node: Vec<[PointIndex; 2]>,
    edge_ids: Vec<i32>,
}

impl Numbering {
    /// The signed number of edge `a b`, adding it with id `id` if new.
    fn edge(&mut self, a: PointIndex, b: PointIndex, id: i32) -> i32 {
        if let Some(&n) = self.edgenumbers.get(&[a, b]) {
            return n;
        }
        if let Some(&n) = self.edgenumbers.get(&[b, a]) {
            return -n;
        }
        let n = self.edge2node.len() as i32 + 1;
        self.edgenumbers.insert([a, b], n);
        self.edge2node.push([a, b]);
        self.edge_ids.push(id);
        n
    }
}

/// Groups of identified entities (`group`, `id_num` of upstream's passes):
/// entity `i` (1-based) and its images under the maps.
fn group_of(start: i32, maps: &[Vec<i32>], id_num: &mut [i32]) -> Vec<i32> {
    let mut group = vec![start];
    for (j, map) in maps.iter().enumerate() {
        let startsize = group.len();
        for k in 0..startsize {
            let id = map[group[k] as usize];
            if id != 0 && !group.contains(&id) {
                group.push(id);
                id_num[id as usize] = j as i32 + 1 + id_num[group[k] as usize];
            }
        }
    }
    group
}

/// `WriteTETFormat`
pub fn write_tet_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    if mesh.volume_elements().iter().any(|el| el.np() != 4) {
        return Err(FormatError::Unsupported("Can only export pure tet mesh in this format".into()));
    }
    let np = mesh.points().len();
    let pidx = |p: PointIndex| p.idx().expect("point");
    let (mut version, mut subversion) = (2, 0);
    {
        let mut maxbc = -1;
        let mut mindomain = -1;
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            if i == 0 || el.index().nr1() < mindomain {
                mindomain = el.index().nr1();
            }
        }
        for (i, fd) in mesh.face_descriptors().iter().enumerate() {
            if i == 0 || fd.bcproperty() > maxbc {
                maxbc = fd.bcproperty();
            }
        }
        if maxbc >= mindomain {
            version = 1;
            subversion = 1;
        }
    }
    let mut point_ids = vec![-1i32; np];
    let mut num = Numbering { edgenumbers: HashMap::new(), edge2node: Vec::new(), edge_ids: Vec::new() };
    for seg in mesh.segments() {
        let mut i2 = [seg[0], seg[1]];
        i2.sort();
        if num.edgenumbers.contains_key(&i2) {
            continue;
        }
        let n = num.edge2node.len() as i32 + 1;
        num.edgenumbers.insert(i2, n);
        num.edge2node.push(i2);
        let edgenr = mesh.edge_descriptor(seg.index()).map_or(-1, EdgeRegion::edgenr);
        num.edge_ids.push(edgenr);
        for p in [seg[0], seg[1]] {
            if point_ids[pidx(p)] == -1 {
                point_ids[pidx(p)] = if version >= 2 { edgenr } else { 0 };
            }
        }
    }
    let mut facenumbers: HashMap<[PointIndex; 3], i32> = HashMap::new();
    let mut face2edge: Vec<[i32; 3]> = Vec::new();
    let mut face_ids: Vec<i32> = Vec::new();
    for el in mesh.surface_elements() {
        if el.is_deleted() {
            continue;
        }
        let i3 = rotate_min_first([el[0], el[1], el[2]]);
        facenumbers.insert(i3, face2edge.len() as i32 + 1);
        let bc = bcprop(mesh, el.index());
        face_ids.push(bc);
        for j in 0..3 {
            if point_ids[pidx(el[j])] == -1 {
                point_ids[pidx(el[j])] = if version >= 2 { bc } else { 0 };
            }
        }
        let id = if version >= 2 { bc } else { 0 };
        let f: [i32; 3] = std::array::from_fn(|j| num.edge(i3[j], i3[(j + 1) % 3], id));
        face2edge.push(f);
    }
    const TETFACES: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    let mut element2face: Vec<[i32; 4]> = Vec::new();
    let mut elnum = vec![-1i32; mesh.volume_elements().len()];
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        if el.is_deleted() {
            continue;
        }
        elnum[ei] = element2face.len() as i32 + 1;
        let dom = el.index().nr1();
        for j in 0..4 {
            if point_ids[pidx(el[j])] == -1 {
                point_ids[pidx(el[j])] = if version >= 2 { dom } else { 0 };
            }
        }
        let mut e_to_f = [0; 4];
        for (i, tf) in TETFACES.iter().enumerate() {
            let i3a = rotate_min_first([el[tf[0]], el[tf[1]], el[tf[2]]]);
            let i3b = [i3a[0], i3a[2], i3a[1]];
            if let Some(&f) = facenumbers.get(&i3a) {
                e_to_f[i] = f;
            } else if let Some(&f) = facenumbers.get(&i3b) {
                e_to_f[i] = -f;
            } else {
                let f = face2edge.len() as i32 + 1;
                facenumbers.insert(i3a, f);
                e_to_f[i] = f;
                let id = if version >= 2 { dom } else { 0 };
                face_ids.push(id);
                let fe: [i32; 3] = std::array::from_fn(|j| num.edge(i3a[j], i3a[(j + 1) % 3], id));
                face2edge.push(fe);
            }
        }
        element2face.push(e_to_f);
    }
    let numelems = element2face.len();
    let numfaces = face2edge.len();
    let numedges = num.edge2node.len();
    let mut nodenum = vec![-1i32; np];
    let mut numnodes = 0;
    for i in 0..np {
        if point_ids[i] != -1 {
            numnodes += 1;
            nodenum[i] = numnodes;
        }
    }
    let uidpid = if version == 1 { "PID" } else { "UID" };
    let ids = mesh.identifications();
    let idmaps: Vec<Vec<PointIndex>> = (1..=ids.max_nr())
        .filter(|&i| ids.typ(i) == IdType::PERIODIC)
        .map(|i| ids.map(i, np, true))
        .collect();

    let mut o = Ostream::default();
    o.precision(16);
    let block = "// CST Tetrahedral High Frequency Mesh, Version no.:\n";
    o.s(block).s("// ").s(&"^".repeat(block.len() - 3)).s("\n");
    o.i(version).s(".").i(subversion).s("\n\n");
    o.s("// User Units Code (1=CM 2=MM 3=M 4=MIC 5=NM 6=FT 7=IN 8=MIL):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n3\n\n");
    o.s("// Geometric coord \"zero\" tolerance threshold:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    o.f(1e-5).s("\n\n");
    o.s("// Periodic UnitCell dS1 , dS2 , alphaDeg:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    o.f(0.).s(" ").f(0.).s(" ").f(0.).s("\n\n");
    o.s("// Periodic UnitCell origin in global coords (x3D,y3D,z3D):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    o.f(0.).s(" ").f(0.).s(" ").f(0.).s("\n").endl();
    if version == 2 {
        o.s("// Model entity count: Vertices, Edges, Faces, Cells:\n");
        o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
        o.s("0 0 0 0").endl().endl();
    }
    o.s("// Topological mesh-entity counts (#elements,#faces,#edges,#nodes):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    o.i(numelems as i64).s(" ").i(numfaces as i64).s(" ").i(numedges as i64).s(" ").i(numnodes).endl().endl();
    o.s("// NodeID, X, Y, Z, Type (0=Reg 1=PMaster 2=PMinion 3=CPMaster 4=CPMinion), ").s(uidpid).s(":\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");

    // point groups
    let mut pid_num = vec![0i32; np];
    let mut pid_type = vec![0i32; np];
    let mut pid_groups: Vec<Vec<usize>> = Vec::new();
    let (mut n2, mut n4, mut n8) = (0, 0, 0);
    for i in 0..np {
        if pid_num[i] != 0 || nodenum[i] == -1 {
            continue;
        }
        let mut group = vec![i];
        for (j, map) in idmaps.iter().enumerate() {
            let startsize = group.len();
            for k in 0..startsize {
                let id = map[group[k]];
                if let Some(idx) = id.idx() {
                    if !group.contains(&idx) && nodenum[idx] != -1 {
                        group.push(idx);
                        pid_num[idx] = j as i32 + 1 + pid_num[group[k]];
                    }
                }
            }
        }
        if group.len() > 1 {
            match group.len() {
                2 => {
                    pid_type[i] = 1;
                    pid_type[group[1]] = 2;
                    n2 += 1;
                }
                4 => {
                    pid_type[i] = 3;
                    for &g in &group[1..] {
                        pid_type[g] = 4;
                    }
                    n4 += 1;
                }
                8 => {
                    pid_type[i] = 5;
                    for &g in &group[1..] {
                        pid_type[g] = 6;
                    }
                    n8 += 1;
                }
                _ => {}
            }
            pid_groups.push(group);
        }
    }
    for (i, mp) in mesh.points().iter().enumerate() {
        if nodenum[i] == -1 {
            continue;
        }
        let p = mp.point();
        o.i(nodenum[i]).s(" ").f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s(" ").i(pid_type[i]).s(" ");
        o.i(point_ids[i]).s("\n");
    }
    o.endl();
    let point_groups = |o: &mut Ostream, size: usize| {
        for g in pid_groups.iter().filter(|g| g.len() == size) {
            for &p in g {
                o.i(nodenum[p]).s(" ");
            }
            for &p in &g[1..] {
                o.i(pid_num[p]).s(" ");
            }
            o.s("\n");
        }
        o.endl();
    };
    o.s("\n// Number of Periodic Master Nodes:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n").i(n2).s("\n\n");
    o.s("// MasterNodeID, MinionNodeID, TranslCode (1=dS1 2=dS2 3=dS1+dS2):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    point_groups(&mut o, 2);
    o.s("// Number of Corner Periodic Master Nodes:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n").i(n4).s("\n\n");
    o.s("// MasterNodeID, 3-MinionNodeID's, 3-TranslCodes (1=dS1 2=dS2 3=dS1+dS2):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    point_groups(&mut o, 4);
    o.s("// Number of Cubic Periodic Master Nodes:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n").i(n8).s("\n\n");
    o.s("// MasterNodeID, 7-MinionNodeID's, TranslCodes:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    point_groups(&mut o, 8);

    // edges
    o.s("// EdgeID, NodeID0, NodeID1, Type (0=Reg 1=PMaster 2=PMinion 3=CPMaster 4=CPMinion), ").s(uidpid).s(":\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    let mut vertex_to_edge: Vec<Vec<i32>> = vec![Vec::new(); np];
    let mut idmaps_edge: Vec<Vec<i32>> = vec![vec![0; numedges + 1]; idmaps.len()];
    for (i, v) in num.edge2node.iter().enumerate() {
        for (j, map) in idmaps.iter().enumerate() {
            let vid = [map[pidx(v[0])], map[pidx(v[1])]];
            if vid[0].is_valid() && vid[0] != v[0] && vid[1].is_valid() && vid[1] != v[1] {
                let (a, b) = (&vertex_to_edge[pidx(vid[0])], &vertex_to_edge[pidx(vid[1])]);
                let possible: Vec<i32> = a.iter().copied().filter(|e| b.contains(e)).collect();
                if possible.len() == 1 {
                    idmaps_edge[j][possible[0] as usize] = i as i32 + 1;
                    idmaps_edge[j][i + 1] = possible[0];
                }
            }
        }
        vertex_to_edge[pidx(v[0])].push(i as i32 + 1);
        vertex_to_edge[pidx(v[1])].push(i as i32 + 1);
    }
    let mut id_num = vec![0i32; numedges + 1];
    let mut id_type = vec![0i32; numedges + 1];
    let mut id_groups: Vec<Vec<i32>> = Vec::new();
    let (mut n2, mut n4) = (0, 0);
    for i in 1..=numedges {
        if id_num[i] != 0 {
            continue;
        }
        let group = group_of(i as i32, &idmaps_edge, &mut id_num);
        if group.len() > 1 {
            id_num[i] = 1;
            if group.len() == 2 {
                id_type[i] = 1;
                id_type[group[1] as usize] = 2;
                n2 += 1;
            } else if group.len() == 4 {
                id_type[i] = 3;
                for &g in &group[1..] {
                    id_type[g as usize] = 4;
                }
                n4 += 1;
            }
            id_groups.push(group);
        }
    }
    for (i, v) in num.edge2node.iter().enumerate() {
        o.i(i as i64 + 1).s(" ").i(nodenum[pidx(v[0])]).s(" ").i(nodenum[pidx(v[1])]);
        o.s(" ").i(id_type[i + 1]).s(" ").i(num.edge_ids[i]).s("\n");
    }
    o.endl();
    let groups_out = |o: &mut Ostream, groups: &[Vec<i32>], id_num: &[i32], size: usize| {
        for g in groups.iter().filter(|g| g.len() == size) {
            for &e in g {
                o.i(e).s(" ");
            }
            for &e in &g[1..] {
                o.i(id_num[e as usize]).s(" ");
            }
            o.s("\n");
        }
        o.endl();
    };
    o.s("// Number of Periodic Master Edges:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n").i(n2).s("\n\n");
    o.s("// MasterEdgeID, MinionEdgeID, TranslCode (1=dS1 2=dS2 3=dS1+dS2):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    groups_out(&mut o, &id_groups, &id_num, 2);
    o.s("// Number of Corner Periodic Master Edges:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n").i(n4).s("\n\n");
    o.s("// MasterEdgeID, 3 MinionEdgeID's, 3 TranslCode (1=dS1 2=dS2 3=dS1+dS2):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    groups_out(&mut o, &id_groups, &id_num, 4);

    // faces
    o.s("// FaceID, EdgeID0, EdgeID1, EdgeID2, FaceType (0=Reg 1=PMaster 2=PMinion), ").s(uidpid).s(":\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    let mut face_maps: Vec<Vec<i32>> = vec![vec![0; numfaces + 1]; idmaps.len()];
    let mut edge_to_face: Vec<Vec<i32>> = vec![Vec::new(); numedges + 1];
    for (i, f) in face2edge.iter().enumerate() {
        let a = |k: usize| f[k].unsigned_abs() as usize;
        for (j, me) in idmaps_edge.iter().enumerate() {
            let (e1, e2, e3) = (me[a(0)], me[a(1)], me[a(2)]);
            if e1 != 0 && e1 as usize != a(0) && e2 != 0 && e2 as usize != a(1) && e3 != 0 && e3 as usize != a(2) {
                let (l1, l2, l3) = (&edge_to_face[e1 as usize], &edge_to_face[e2 as usize], &edge_to_face[e3 as usize]);
                let possible: Vec<i32> = l1.iter().copied().filter(|x| l2.contains(x) && l3.contains(x)).collect();
                if possible.len() == 1 {
                    face_maps[j][possible[0] as usize] = i as i32 + 1;
                    face_maps[j][i + 1] = possible[0];
                }
            }
        }
        for k in 0..3 {
            edge_to_face[a(k)].push(i as i32 + 1);
        }
    }
    if face_maps.iter().any(|m| m.iter().any(|&x| x != 0)) {
        // upstream reads the face maps shifted by one and with the invalid
        // index as -1, which runs out of bounds
        return Err(FormatError::Unsupported("periodic faces in TET export are broken upstream".into()));
    }
    let mut id_num = vec![0i32; numfaces + 1];
    for (i, f) in face2edge.iter().enumerate() {
        o.i(i as i64 + 1).s(" ");
        for e in f {
            o.i(*e).s(" ");
        }
        o.i(match id_num[i + 1] {
            0 => 0,
            -1 => 1,
            _ => 2,
        });
        o.s(" ").i(face_ids[i]).s("\n");
    }
    id_num.clear();
    o.endl();
    o.s("// Number of Periodic Master Faces:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n0\n\n");
    o.s("// MasterFaceID, MinionFaceID, TranslCode (1=dS1 2=dS2):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    o.endl();
    o.s("// ElemID, FaceID0, FaceID1, FaceID2, FaceID3, ").s(uidpid).s(":\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        if elnum[ei] >= 0 {
            o.i(elnum[ei]).s(" ");
            for f in &element2face[(elnum[ei] - 1) as usize] {
                o.i(*f).s(" ");
            }
            o.i(el.index().nr1()).s("\n");
        }
    }
    o.endl();
    o.s("// ElemID, NodeID0, NodeID1, NodeID2, NodeID3:\n// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        if elnum[ei] >= 0 {
            o.i(elnum[ei]);
            for k in [1, 0, 2, 3] {
                o.s(" ").i(nodenum[pidx(el[k])]);
            }
            o.s("\n");
        }
    }
    o.endl();
    o.s("// Physical Object counts (#Obj3D,#Obj2D,#Obj1D,#Obj0D):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
    o.s(" 0 0 0 0\n\n");
    o.s("// Number of Ports (Ports are a subset of Object2D list):\n");
    o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n0\n").endl();
    for (dim, what) in [("3", "Elems"), ("2", "Faces"), ("1", "Edges"), ("0", "Nodes")] {
        let id = &what[..what.len() - 1];
        o.s("// Object").s(dim).s("D GroupID, #").s(what).s(" <immediately followed by> ").s(id).s("ID List:\n");
        o.s("// ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n");
        if dim != "3" {
            o.endl();
        }
    }
    save(path, o)
}
