//! The FEAP (`writefeap.cpp`) and Fluent (`writefluent.cpp`) formats.

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::Element2d;
use netgen_mesh::Mesh;

use crate::{save, FormatError, WriteOptions};

/// `WriteFEAPFormat`
pub fn write_feap_format(mesh: &Mesh, path: &Path, opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.s("feap\n");
    o.i(mesh.points().len() as i64).s(",").i(mesh.volume_elements().len() as i64).s(",");
    o.s("1,3,3,4\n\n!numnp,numel,nummat,ndm,ndf,nen\n\n\n");
    o.s("!node,,         X           Y           Z\nCOOR\n");
    o.precision(4);
    o.fixed();
    o.showpoint();
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.width(5).i(i as i64 + 1).s(",,");
        o.width(10).f(p[0]).s("  ");
        o.width(10).f(p[1]).s("  ");
        o.width(10).f(p[2]).s("\n");
    }
    o.s("\n\n!elm,,mat,     n1      n2      n3      n4\nELEM\n");
    for (i, el) in mesh.volume_elements().iter().enumerate() {
        let mut el = *el;
        if opts.inverttets {
            el.invert();
        }
        o.width(5).i(i as i64 + 1).s(",,").i(el.index().nr1()).s(",");
        for &p in el.pnums() {
            o.width(8).i(p.nr1());
        }
        o.s("\n");
    }
    o.s("\n\n");
    save(path, o)
}

/// `Element2dRef::HasFace`: `el` is three consecutive points of `face`,
/// starting at one of its first three points.
fn has_face(face: &Element2d, el: &Element2d) -> bool {
    let np = face.np();
    (0..3).any(|i| face[i % np] == el[0] && face[(i + 1) % np] == el[1] && face[(i + 2) % np] == el[2])
}

/// `WriteFluentFormat`: every element face once, with the neighbour
/// across it, numbers in hex.
pub fn write_fluent_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let np = mesh.points().len();
    let ne = mesh.volume_elements().len();
    let nse = mesh.surface_elements().len();
    let mut o = Ostream::default();
    o.s("(0 \"Exported file from NETGEN \")\n(0 \"Dimension:\")\n(2 3)\n\n(0 \"Nodes:\")\n");
    o.s(&format!("(10 (0 1 {np:x} 1))\n(10 (7 1 {np:x} 1)(\n"));
    for mp in mesh.points() {
        let p = mp.point();
        o.f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s("\n");
    }
    o.s("))\n\n(0 \"Faces:\")\n");
    // `%x` of an int: negative counts print as 32-bit two's complement
    let noverbface = 2 * ne as i32 - nse as i32 / 2;
    let hx = |v: i32| format!("{:x}", v as u32);
    o.s(&format!("(13 (0 1 {} 0))\n", hx(noverbface + nse as i32)));
    o.s(&format!("(13 (4 1 {} 2 3)(\n", hx(noverbface)));
    // elements at each point: the neighbour across a face is unique
    let mut point2el: Vec<Vec<usize>> = vec![Vec::new(); np];
    for (i, el) in mesh.volume_elements().iter().enumerate() {
        for &p in el.pnums() {
            let l = &mut point2el[p.idx().expect("point")];
            if l.last() != Some(&i) {
                l.push(i);
            }
        }
    }
    let mut surfaceelp: Vec<[i32; 3]> = Vec::new();
    let mut surfaceeli: Vec<usize> = Vec::new();
    let mut face = Element2d::trig([netgen_mesh::index::PointIndex::INVALID; 3]);
    let mut face2 = face;
    for (i, el) in mesh.volume_elements().iter().enumerate() {
        for j in 1..=el.nfaces() {
            el.get_face(j, &mut face);
            face.invert();
            let mut eli2 = 0;
            'search: for &k in &point2el[face[0].idx().expect("point")] {
                let el2 = &mesh.volume_elements()[k];
                for j2 in 1..=el2.nfaces() {
                    el2.get_face(j2, &mut face2);
                    if has_face(&face2, &face) {
                        eli2 = k + 1;
                        break 'search;
                    }
                }
            }
            if eli2 > i + 1 {
                o.s(&format!("{:x} {:x} {:x} {:x} {:x}\n", face[1].nr1(), face[0].nr1(), face[2].nr1(), i + 1, eli2));
            }
            if eli2 == 0 {
                surfaceelp.push([face[1].nr1(), face[0].nr1(), face[2].nr1()]);
                surfaceeli.push(i + 1);
            }
        }
    }
    o.s("))\n");
    o.s(&format!("(13 (2 {} {} 3 3)(\n", hx(noverbface + 1), hx(noverbface + nse as i32)));
    for (f, e) in surfaceelp.iter().zip(&surfaceeli) {
        o.s(&format!("{:x} {:x} {:x} {:x} 0\n", f[0], f[1], f[2], e));
    }
    o.s("))\n\n(0 \"Cells:\")\n");
    o.s(&format!("(12 (0 1 {ne:x} 0))\n(12 (1 1 {ne:x} 1 2))\n\n"));
    o.s("(0 \"Zones:\")\n(45 (1 fluid fluid)())\n(45 (2 wall wall)())\n(45 (4 interior default-interior)())\n\n");
    save(path, o)
}
