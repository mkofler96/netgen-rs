//! The TecPlot format (`writetecplot.cpp`), which needs the surfaces of a
//! CSG geometry.

use std::path::Path;

use netgen_gprim::{Point3, Vec3};
use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::Mesh;

use crate::{save, FormatError, WriteOptions};

/// `WriteTecPlotFormat` without a geometry: upstream throws.
pub fn write_tecplot_format(_mesh: &Mesh, _path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    Err(FormatError::Unsupported("TecPlot format requires a CSGeometry".into()))
}

/// `WriteTecPlotFormat` for a geometry with `nsurf` surfaces whose normals
/// `normal(surface, p)` gives. Upstream reuses the surface counter in an
/// inner loop, so only surfaces 1, 5, 9, ... are written; this keeps that.
pub fn write_tecplot_format_with(
    mesh: &Mesh,
    path: &Path,
    nsurf: i32,
    normal: &dyn Fn(i32, &Point3) -> Vec3,
) -> Result<(), FormatError> {
    let np = mesh.points().len();
    let nse = mesh.surface_elements().len();
    let mut o = Ostream::default();
    o.s("TITLE=\" ").s(&path.to_string_lossy()).s("\"").endl();
    let mut sn = vec![0i32; np];
    let mut j = 1;
    while j <= nsurf {
        sn.iter_mut().for_each(|s| *s = 0);
        let mut e = 0;
        let surfnr = |el: &netgen_mesh::element::Element2d| mesh.face_descriptor(el.index()).expect("fd").surfnr();
        for el in mesh.surface_elements() {
            if j == surfnr(el) {
                for k in 0..3 {
                    sn[el[k].idx().expect("point")] = 1;
                }
                e += 1;
            }
        }
        let mut z = 0;
        for s in sn.iter_mut() {
            if *s == 1 {
                z += 1;
                *s = z;
            }
        }
        o.s("ZONE T=\" Surface ").i(j).s(" \", N=").i(z).s(", E=").i(e).s(", ET=TRIANGLE, F=FEPOINT").endl();
        for (pi, mp) in mesh.points().iter().enumerate() {
            if sn[pi] != 0 {
                let p = mp.point();
                let n = normal(j, p);
                o.f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s(" ").f(n[0]).s(" ").f(n[1]).s(" ").f(n[2]).s(" ");
                o.i(pi as i64 + 1).endl();
            }
        }
        for el in mesh.surface_elements() {
            if j == surfnr(el) {
                let s = |k: usize| sn[el[k].idx().expect("point")];
                o.i(s(0)).s(" ").i(s(1)).s(" ").i(s(2)).endl();
            }
            if nse > 0 {
                // the inner loop over three points leaves the counter at 4
                j = 4;
            }
        }
        j += 1;
    }
    save(path, o)
}
