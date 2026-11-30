//! The Abaqus format (`writeabaqus.cpp`).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::index::PointIndex;
use netgen_mesh::region::EdgeRegion;
use netgen_mesh::Mesh;

use crate::writeuser::pt;
use crate::{quoted, save, FormatError, WriteOptions};

/// `GetAbaqusType`: name and node permutation.
fn abaqus_type(dim: usize, num_nodes: usize) -> Result<(&'static str, &'static [usize]), FormatError> {
    let t: Option<(&'static str, &'static [usize])> = match (dim, num_nodes) {
        (1, 2) => Some(("T2D2", &[0, 1])),
        (2, 3) => Some(("CPS3", &[0, 1, 2])),
        (2, 6) => Some(("CPS6", &[0, 1, 2, 5, 3, 4])),
        (3, 4) => Some(("C3D4", &[0, 1, 3, 2])),
        (3, 10) => Some(("C3D10", &[0, 1, 3, 2, 4, 8, 6, 5, 7, 9])),
        _ => None,
    };
    t.ok_or_else(|| FormatError::Unsupported(format!("unsupported {dim}d Element type with {num_nodes} nodes")))
}

fn write_elements<'a>(
    o: &mut Ostream,
    dim: usize,
    els: impl Iterator<Item = (i32, &'a [PointIndex], &'a str)>,
    el_counter: &mut i32,
) -> Result<(), FormatError> {
    type Elset<'b> = Vec<(&'b [PointIndex], &'b str)>;
    let mut elset_map: BTreeMap<(i32, usize), Elset<'a>> = BTreeMap::new();
    for (index, pnums, name) in els {
        elset_map.entry((index, pnums.len())).or_default().push((pnums, name));
    }
    for ((_, num_nodes), elems) in &elset_map {
        let mut name = elems[0].1;
        if name.is_empty() {
            name = "default";
        }
        let (tname, perm) = abaqus_type(dim, *num_nodes)?;
        o.s("*Element, type=").s(tname).s(", ELSET=").s(name).endl();
        for (pnums, _) in elems {
            *el_counter += 1;
            o.i(*el_counter);
            for i in 0..pnums.len() {
                o.s(", ").i(pnums[perm[i]].nr1());
            }
            o.s("\n");
        }
    }
    Ok(())
}

/// `WriteAbaqusFormat`, with the rigid body constraints of periodic
/// identifications in a `.mpc` file.
pub fn write_abaqus_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.s("*Heading").endl();
    o.s(" ").s(&quoted(path)).endl();
    o.precision(8);
    let mut el_counter = 0;
    o.s("*Node").endl();
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.i(i as i64 + 1).s(", ");
        o.f(p[0]).s(", ").f(p[1]).s(", ").f(p[2]).s("\n");
    }
    let res = (|| {
        if mesh.dimension() < 3 {
            let segs = mesh.segments().iter().map(|s| {
                let ed = mesh.edge_descriptor(s.index());
                (ed.map_or(-1, EdgeRegion::edgenr), s.pnums(), ed.map_or("default", |e| e.name.get()))
            });
            write_elements(&mut o, 1, segs, &mut el_counter)?;
        }
        let sels = mesh.surface_elements().iter().map(|el| {
            let name = mesh.face_descriptor(el.index()).map_or("default", |f| f.name.get());
            (el.index().nr1(), el.pnums(), name)
        });
        write_elements(&mut o, 2, sels, &mut el_counter)?;
        let vels = mesh
            .volume_elements()
            .iter()
            .map(|el| (el.index().nr1(), el.pnums(), mesh.region_name(3, el.index().nr1())));
        write_elements(&mut o, 3, vels, &mut el_counter)
    })();
    if let Err(e) = res {
        save(path, o)?;
        return Err(e);
    }
    let ids = mesh.identifications();
    if ids.max_nr() > 0 {
        let np = mesh.points().len();
        let mut mpcfilename = PathBuf::from(path);
        if path.extension().is_some_and(|e| e == "inp") {
            mpcfilename.set_extension("mpc");
        } else {
            mpcfilename = PathBuf::from(format!("{}.mpc", path.display()));
        }
        let mut mpc = Ostream::default();
        let mut master = vec![true; np];
        for i in 1..=3 {
            let mut help = vec![false; np];
            for [m, _] in ids.pairs(i) {
                help[m.idx().expect("point")] = true;
            }
            for k in 0..np {
                master[k] = master[k] && help[k];
            }
        }
        let mut masternode = PointIndex::INVALID;
        for k in 0..np {
            if master[k] {
                masternode = PointIndex::from_usize(k);
            }
        }
        let mut minions = [PointIndex::INVALID; 3];
        for i in 1..=3 {
            for [m, s] in ids.pairs(i) {
                if m == masternode {
                    minions[(i - 1) as usize] = s;
                }
            }
        }
        o.s("**\n*NSET,NSET=CTENODS\n");
        o.i(minions[0].nr1()).s(", ").i(minions[1].nr1()).s(", ").i(minions[2].nr1()).endl();
        o.s("**\n**POINT_fixed\n**\n*BOUNDARY, OP=NEW\n");
        for j in 1..=3 {
            o.i(masternode.nr1()).s(", ").i(j).s(",,    0.\n");
        }
        o.s("**\n*BOUNDARY, OP=NEW\n");
        for minion in minions {
            let v = pt(mesh, minion) - pt(mesh, masternode);
            let vlen = v.length();
            let mut dir = 0;
            if v[0].abs() > 0.9 * vlen {
                dir = 2;
            }
            if v[1].abs() > 0.9 * vlen {
                dir = 3;
            }
            if v[2].abs() > 0.9 * vlen {
                dir = 1;
            }
            o.i(minion.nr1()).s(", ").i(dir).s(",,    0.\n");
        }
        o.s("**\n*EQUATION, INPUT=").s(&quoted(&mpcfilename)).endl();
        let mut eliminated = vec![false; np];
        for i in 1..=ids.max_nr() {
            for [m, s] in ids.pairs(i) {
                let si = s.idx().expect("point");
                if m != masternode && !eliminated[si] {
                    eliminated[si] = true;
                    for k in 1..=3 {
                        mpc.s("4").s("\n");
                        mpc.i(s.nr1()).s(",").i(k).s(", -1.0, ");
                        mpc.i(m.nr1()).s(",").i(k).s(", 1.0, ");
                        mpc.i(minions[(i - 1) as usize].nr1()).s(",").i(k).s(", 1.0, ");
                        mpc.i(masternode.nr1()).s(",").i(k).s(", -1.0 \n");
                    }
                }
            }
        }
        save(&mpcfilename, mpc)?;
    }
    save(path, o)
}
