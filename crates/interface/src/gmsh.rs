//! Gmsh formats (`writegmsh.cpp`, `writegmsh2.cpp`).

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::Mesh;

use crate::writeuser::bcprop;
use crate::{save, FormatError, WriteOptions};

fn fixed6() -> Ostream {
    let mut o = Ostream::default();
    o.precision(6);
    o.fixed();
    o.showpoint();
    o
}

fn nodes(o: &mut Ostream, mesh: &Mesh) {
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.i(i as i64 + 1).s(" ");
        o.f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s("\n");
    }
}

/// `WriteGmshFormat`: linear tetrahedra, or surface meshes; other meshes
/// give an empty file.
pub fn write_gmsh_format(mesh: &Mesh, path: &Path, opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = fixed6();
    let np = mesh.points().len();
    let ne = mesh.volume_elements().len();
    let nse = mesh.surface_elements().len();
    if ne > 0 && mesh.volume_elements()[0].np() == 4 {
        o.s("$NOD\n").i(np as i64).s("\n");
        nodes(&mut o, mesh);
        o.s("$ENDNOD\n$ELM\n").i((ne + nse) as i64).s("\n");
        for (i, el) in mesh.surface_elements().iter().enumerate() {
            let mut el = *el;
            if opts.inverttrigs {
                el.invert();
            }
            let bc = bcprop(mesh, el.index());
            o.i(i as i64 + 1).s(" 2 ").i(bc).s(" ").i(bc).s(" 3 ");
            for &p in el.pnums() {
                o.s(" ").i(p.nr1());
            }
            o.s("\n");
        }
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            let mut el = *el;
            if opts.inverttets {
                el.invert();
            }
            let dom = 100000 + el.index().nr1();
            o.i((nse + i + 1) as i64).s(" 4 ").i(dom).s(" ").i(dom).s(" 4");
            for &p in el.pnums() {
                o.s(" ").i(p.nr1());
            }
            o.s("\n");
        }
        o.s("$ENDELM\n");
    } else if ne == 0 {
        o.s("$NOD\n").i(np as i64).s("\n");
        nodes(&mut o, mesh);
        o.s("$ENDNOD\n$ELM\n").i(nse as i64).s("\n");
        for (k, el) in mesh.surface_elements().iter().enumerate() {
            let bc = bcprop(mesh, el.index());
            o.i(k as i64 + 1).s(" ").i(el.np() as i64 - 1).s(" ").i(bc).s(" ").i(bc).s(" ");
            o.i(el.np() as i64).s(" ");
            for &p in el.pnums() {
                o.s(" ").i(p.nr1());
            }
            o.s("\n");
        }
        o.s("$ENDELM$ \n");
    }
    save(path, o)
}

const TRI_GMSH: [usize; 7] = [0, 1, 2, 3, 6, 4, 5];
const QUAD_GMSH: [usize; 9] = [0, 1, 2, 3, 4, 5, 8, 6, 7];
const TET_GMSH: [usize; 11] = [0, 1, 2, 3, 4, 5, 8, 6, 7, 10, 9];

fn header2(o: &mut Ostream, mesh: &Mesh) {
    o.s("$MeshFormat\n").f(2.0).s(" 0 8\n$EndMeshFormat\n");
    o.s("$Nodes\n").i(mesh.points().len() as i64).s("\n");
    nodes(o, mesh);
    o.s("$EndNodes\n$Elements\n");
}

/// `WriteGmsh2Format`: up to second order triangles, quads and
/// tetrahedra. An unsupported element ends the file where it is, like
/// upstream.
pub fn write_gmsh2_format(mesh: &Mesh, path: &Path, opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = fixed6();
    let ne = mesh.volume_elements().len();
    let nse = mesh.surface_elements().len();
    if ne > 0 && mesh.volume_elements()[0].np() <= 10 && mesh.surface_elements().first().is_some_and(|e| e.np() <= 6) {
        header2(&mut o, mesh);
        o.i((ne + nse) as i64).s("\n");
        for (i, el) in mesh.surface_elements().iter().enumerate() {
            let mut el = *el;
            if opts.inverttrigs {
                el.invert();
            }
            let el_type = match el.np() {
                3 => 2,
                6 => 9,
                _ => return save(path, o),
            };
            let bc = bcprop(mesh, el.index());
            o.i(i as i64 + 1).s(" ").i(el_type).s(" 2 ").i(bc).s(" ").i(bc).s(" ");
            for j in 1..=el.np() {
                o.s(" ").i(el[TRI_GMSH[j] - 1].nr1());
            }
            o.s("\n");
        }
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            let mut el = *el;
            if opts.inverttets {
                el.invert();
            }
            let el_type = match el.np() {
                4 => 4,
                10 => 11,
                _ => return save(path, o),
            };
            let dom = 100000 + el.index().nr1();
            o.i((nse + i + 1) as i64).s(" ").i(el_type).s(" 2 ").i(dom).s(" ").i(dom).s(" ");
            for j in 1..=el.np() {
                o.s(" ").i(el[TET_GMSH[j] - 1].nr1());
            }
            o.s("\n");
        }
        o.s("$EndElements\n");
    } else if ne == 0 {
        header2(&mut o, mesh);
        o.i(nse as i64).s("\n");
        for (k, el) in mesh.surface_elements().iter().enumerate() {
            let (el_type, map) = match el.np() {
                3 => (2, &TRI_GMSH[..]),
                6 => (9, &TRI_GMSH[..]),
                4 => (3, &QUAD_GMSH[..]),
                8 => (16, &QUAD_GMSH[..]),
                _ => return save(path, o),
            };
            let bc = bcprop(mesh, el.index());
            o.i(k as i64 + 1).s(" ").i(el_type).s(" 2 ").i(bc).s(" ").i(bc).s(" ");
            for l in 1..=el.np() {
                o.s(" ").i(el[map[l] - 1].nr1());
            }
            o.s("\n");
        }
        o.s("$EndElements\n");
    }
    save(path, o)
}
