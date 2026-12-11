//! The DOLFIN XML format (`writedolfin.cpp`), which upstream defines but
//! does not register as a user format.

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::Mesh;

use crate::{save, FormatError};

/// `WriteDolfinFormat`: points and tetrahedra (0-based) of a 3D mesh;
/// other meshes get only the closing tags, like upstream.
///
/// # Errors
///
/// If the file cannot be written.
pub fn write_dolfin_format(mesh: &Mesh, path: &Path) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.precision(8);
    o.fixed();
    o.showpoint();
    if mesh.dimension() == 3 {
        o.s("<?xml version=\"1.0\" encoding=\"UTF-8\"?>").endl();
        o.s("").endl();
        o.s("<dolfin xmlns:dolfin=\"http://www.phi.chalmers.se/dolfin/\">").endl();
        o.s("  <mesh celltype=\"tetrahedron\" dim=\"3\">").endl();
        o.s("      <vertices size=\"").i(mesh.points().len() as i64).s("\">").endl();
        for (i, p) in mesh.points().iter().enumerate() {
            let p = p.point();
            o.s("      <vertex index=\"").i(i as i64).s("\" x=\"").f(p[0]).s("\" y=\"").f(p[1]);
            o.s("\" z=\"").f(p[2]).s("\"/>").endl();
        }
        o.s("      </vertices>").endl();
        let ne = mesh.volume_elements().len();
        o.s("      <cells size=\"").i(ne as i64).s("\">").endl();
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            o.s("      <tetrahedron index=\"").i(i as i64);
            for k in 0..4 {
                o.s(&format!("\" v{k}=\"")).i(i64::from(el[k].nr0()));
            }
            o.s("\"/>").endl();
        }
        o.s("      </cells>").endl();
    }
    o.s("   </mesh>").endl();
    o.s("</dolfin>").endl();
    save(path, o)
}
