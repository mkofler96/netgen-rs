//! The DIFFPACK format (`writediffpack.cpp`).

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::PointType;
use netgen_mesh::Mesh;

use crate::writeuser::bcprop;
use crate::{save, FormatError, WriteOptions};

const NODES_HEAD: &str = "  Nodal coordinates and nodal boundary indicators,\n  the columns contain:\n   - node number\n   - coordinates\n   - no of boundary indicators that are set (ON)\n   - the boundary indicators that are set (ON) if any.\n#\n";
const ELEMENTS_HEAD: &str = "\n  Element types and connectivity\n  the columns contain:\n   - element number\n   - element type\n   - subdomain number\n   - the global node numbers of the nodes in the element.\n#\n";

fn head(o: &mut Ostream, dim: &str, ne: usize, np: usize, maxnp: usize) {
    o.s("\n\nFinite element mesh (GridFE):\n\n  Number of space dim. =  ").s(dim).s("\n");
    o.s("  Number of elements   =  ").i(ne as i64).s("\n");
    o.s("  Number of nodes      =  ").i(np as i64).s("\n\n");
    o.s("  All elements are of the same type : dpTRUE\n");
    o.s("  Max number of nodes in an element: ").i(maxnp as i64).s("\n");
    o.s("  Only one subdomain               : dpFALSE\n  Lattice data                     ? 0\n\n\n\n");
}

fn boundary_indicators(o: &mut Ostream, mesh: &Mesh) {
    let mut biname: Vec<i32> = Vec::new();
    for el in mesh.surface_elements() {
        let bi = bcprop(mesh, el.index());
        if !biname.contains(&bi) {
            biname.push(bi);
        }
    }
    o.s("  ").i(biname.len() as i64).s(" Boundary indicators:  ");
    for b in &biname {
        o.i(*b).s(" ");
    }
    o.s("\n\n\n");
}

fn point_bcs(o: &mut Ostream, bcs: &[i32]) {
    o.s("[").i(bcs.len() as i64).s("] ");
    for b in bcs {
        o.i(*b).s(" ");
    }
    o.s("\n");
}

/// `WriteDiffPackFormat`
pub fn write_diffpack_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.precision(6);
    o.fixed();
    o.showpoint();
    let np = mesh.points().len();
    let nse = mesh.surface_elements().len();
    if mesh.dimension() == 3 {
        let ne = mesh.volume_elements().len();
        head(&mut o, " 3", ne, np, mesh.volume_elements()[0].np());
        boundary_indicators(&mut o, mesh);
        o.s(NODES_HEAD);
        let mut point2sel: Vec<Vec<usize>> = vec![Vec::new(); np];
        for (sei, el) in mesh.surface_elements().iter().enumerate() {
            for &p in el.pnums() {
                point2sel[p.idx().expect("point")].push(sei);
            }
        }
        for (i, mp) in mesh.points().iter().enumerate() {
            let p = mp.point();
            o.width(12).i(i as i64 + 1).s("  (");
            o.width(16).f(p[0]).s(", ");
            o.width(16).f(p[1]).s(", ");
            o.width(16).f(p[2]).s(") ");
            if mp.typ() != PointType::Inner {
                let mut bcs: Vec<i32> = Vec::new();
                for &sei in &point2sel[i] {
                    let sel = &mesh.surface_elements()[sei];
                    for &q in sel.pnums() {
                        if q.idx() == Some(i) {
                            let bc = bcprop(mesh, sel.index());
                            if !bcs.contains(&bc) {
                                bcs.push(bc);
                            }
                        }
                    }
                }
                point_bcs(&mut o, &bcs);
            } else {
                o.s("[0]\n");
            }
        }
        o.s(ELEMENTS_HEAD);
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            o.width(5).i(i as i64 + 1);
            o.s(if el.np() == 4 { "  ElmT4n3D " } else { "  ElmT10n3D " });
            o.width(4).i(el.index().nr1()).s("    ");
            let order: &[usize] = if el.np() == 10 { &[0, 2, 1, 3, 5, 7, 4, 6, 9, 8] } else { &[0, 2, 1, 3] };
            for &k in order {
                o.width(8).i(el[k].nr1());
            }
            o.s("\n");
        }
    } else {
        let maxnp = mesh.surface_elements()[0].np();
        head(&mut o, "2", nse, np, maxnp);
        boundary_indicators(&mut o, mesh);
        o.s(NODES_HEAD);
        for (i, mp) in mesh.points().iter().enumerate() {
            let p = mp.point();
            o.width(12).i(i as i64 + 1).s("  (");
            o.width(16).f(p[0]).s(", ");
            o.width(16).f(p[1]).s(") ");
            if mp.typ() != PointType::Inner {
                let mut bcs: Vec<i32> = Vec::new();
                for sel in mesh.surface_elements() {
                    for k in 0..2 {
                        if sel[k].idx() == Some(i) {
                            let bc = bcprop(mesh, sel.index());
                            if !bcs.contains(&bc) {
                                bcs.push(bc);
                            }
                        }
                    }
                }
                point_bcs(&mut o, &bcs);
            } else {
                o.s("[0]\n");
            }
        }
        o.s(ELEMENTS_HEAD);
        for (i, el) in mesh.surface_elements().iter().enumerate() {
            o.width(12).i(i as i64 + 1);
            o.s(if maxnp == 3 { "  ElmT3n2D " } else { "  ElmT6n2D " });
            o.width(12).i(el.index().nr1()).s("    ");
            for k in 0..3 {
                o.width(16).i(el[k].nr1());
            }
            if maxnp == 6 {
                for k in [5, 3, 4] {
                    o.width(16).i(el[k].nr1());
                }
            }
            o.s("\n");
        }
    }
    save(path, o)
}
