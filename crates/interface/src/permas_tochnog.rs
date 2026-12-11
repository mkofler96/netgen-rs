//! The PERMAS (`writepermas.cpp`) and Tochnog (`writetochnog.cpp`)
//! formats.

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::index::PointIndex;
use netgen_mesh::Mesh;

use crate::{quoted, save, FormatError, WriteOptions};

fn pts(o: &mut Ostream, idx: &[PointIndex], order: &[usize]) {
    for &k in order {
        o.s(" ").i(idx[k].nr1());
    }
}

/// `WritePermasFormat`
pub fn write_permas_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.precision(8);
    o.s("$ENTER COMPONENT  NAME = KOMPO1  DOFTYPE = DISP MATH").endl().endl();
    o.s("   $SITUATION  NAME = SIT1").endl();
    o.s("   $END SITUATION").endl().endl();
    o.s("   $STRUCTURE").endl();
    let ne = mesh.volume_elements().len();
    if ne == 0 {
        let mut elnr = 0;
        for (nelp, head) in [(3, "$ELEMENT TYPE = TRIA3  ESET = ALLQUAD"), (4, "$ELEMENT TYPE = QUAD4  ESET = ALLQUAD")]
        {
            o.s(head).endl();
            for el in mesh.surface_elements() {
                if el.np() != nelp {
                    continue;
                }
                elnr += 1;
                o.i(elnr).s("  ");
                for k in 0..nelp {
                    o.s(" ").i(el[k].nr1());
                }
                o.endl();
            }
        }
    } else {
        let secondorder = mesh.volume_elements()[0].np() == 10;
        if !secondorder {
            o.s("$ELEMENT TYPE = TET4  ESET = ALLTET").endl();
            for (i, el) in mesh.volume_elements().iter().enumerate() {
                o.i(i as i64 + 1);
                pts(&mut o, el.pnums(), &[0, 1, 3, 2]);
                o.endl();
            }
        } else {
            o.s("$ELEMENT TYPE = TET10  ESET = ALLTET").endl();
            for (i, el) in mesh.volume_elements().iter().enumerate() {
                o.i(i as i64 + 1);
                pts(&mut o, el.pnums(), &[0, 4, 1, 7, 2, 5]);
                o.endl().s("& ");
                pts(&mut o, el.pnums(), &[6, 8, 9, 3]);
                o.endl();
            }
        }
        o.endl().endl();
        o.s("$SURFACE GEO  SURFID = 1  SFSET = ALLSUR").endl();
        for (np, name, order) in [
            (3, "STRIA3", &[0usize, 1, 2][..]),
            (4, "SQUAD4", &[0, 1, 2, 3][..]),
            (6, "STRIA6", &[0, 3, 1, 4, 2, 5][..]),
        ] {
            for el in mesh.surface_elements() {
                if el.np() == np {
                    o.s(name);
                    pts(&mut o, el.pnums(), order);
                    o.endl();
                }
            }
        }
    }
    o.endl().endl();
    o.s("$COOR  NSET = ALLNODES").endl();
    o.precision(6);
    o.fixed();
    o.showpoint();
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.i(i as i64 + 1).s(" ").f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s("\n");
    }
    save(path, o)
}

/// `WriteTochnogFormat`: elements by domain; only linear tetrahedra are
/// written in Tochnog's node order.
///
/// # Errors
///
/// Meshes without volume elements, on which upstream reads past the
/// element array.
pub fn write_tochnog_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let ne = mesh.volume_elements().len();
    if ne == 0 {
        return Err(FormatError::Unsupported("Tochnog format needs volume elements".into()));
    }
    let mut o = Ostream::default();
    o.s("(Nodes and Elements generated with NETGEN").endl();
    o.s(" ").s(&quoted(path)).s(")").endl();
    o.precision(8);
    o.s("(Nodes)").endl();
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.s("node ").s(" ").i(i as i64 + 1).s(" ");
        o.f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s("\n");
    }
    let mut elemcnt = 0;
    let mut indcnt = 1;
    loop {
        let mut actcnt = 0;
        let non = mesh.volume_elements()[0].np();
        if non == 4 {
            o.s("(Elements, type=-tet4)").endl();
        }
        for el in mesh.volume_elements() {
            if el.index().nr1() == indcnt {
                actcnt += 1;
                if el.np() != non {
                    continue;
                }
                elemcnt += 1;
                o.s("element ").i(elemcnt as i64).s(" -tet4 ");
                if non == 4 {
                    for k in [0, 1, 3] {
                        o.i(el[k].nr1()).s(" ");
                    }
                    o.i(el[2].nr1()).s("\n");
                } else {
                    for (j, p) in el.pnums().iter().enumerate() {
                        o.i(p.nr1());
                        if j + 1 != el.np() {
                            o.s(", ");
                        }
                    }
                    o.s("\n");
                }
            }
        }
        indcnt += 1;
        if elemcnt == ne || actcnt == 0 {
            break;
        }
    }
    save(path, o)
}
