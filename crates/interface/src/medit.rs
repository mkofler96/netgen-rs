//! The Medit format (`rw_medit.cpp`).

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::region::EdgeRegion;
use netgen_mesh::Mesh;

use crate::{save, FormatError, WriteOptions};

/// `WriteMeditFormat`; only the first three or four points of surface and
/// volume elements are written, like upstream.
pub fn write_medit_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.s("MeshVersionFormatted 2\n");
    o.s("Dimension\n").i(mesh.dimension()).endl();
    o.s("Vertices\n").i(mesh.points().len() as i64).endl();
    let mut base_index = 0;
    let mut max_index = 0;
    let get_index = |i: i32, base: i32, max_index: &mut i32| {
        *max_index = (*max_index).max(i + base);
        base + i
    };
    o.precision(16);
    for mp in mesh.points() {
        for i in 0..mesh.dimension() as usize {
            o.f(mp.point()[i]).s(" ");
        }
        o.i(get_index(1, base_index, &mut max_index)).endl();
    }
    base_index = max_index;
    o.s("Edges\n").i(mesh.segments().len() as i64).endl();
    for seg in mesh.segments() {
        let ednr = mesh.edge_descriptor(seg.index()).map_or(-1, EdgeRegion::edgenr);
        o.i(seg[0].nr1()).s(" ").i(seg[1].nr1()).s(" ").i(get_index(ednr, base_index, &mut max_index)).endl();
    }
    base_index = max_index;
    o.s("Triangles\n").i(mesh.surface_elements().len() as i64).endl();
    for sel in mesh.surface_elements() {
        o.i(sel[0].nr1()).s(" ").i(sel[1].nr1()).s(" ").i(sel[2].nr1()).s(" ");
        o.i(get_index(sel.index().nr1(), base_index, &mut max_index)).endl();
    }
    base_index = max_index;
    o.s("Tetrahedra\n").i(mesh.volume_elements().len() as i64).endl();
    for el in mesh.volume_elements() {
        o.i(el[0].nr1()).s(" ").i(el[1].nr1()).s(" ").i(el[2].nr1()).s(" ").i(el[3].nr1()).s("\t");
        o.i(get_index(el.index().nr1(), base_index, &mut max_index)).endl();
    }
    o.s("End").endl();
    save(path, o)
}
