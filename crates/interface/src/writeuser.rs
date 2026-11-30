//! The formats of `writeuser.cpp`: neutral, surface mesh, STL (plain and
//! one solid per boundary condition), VRML line and face sets, FEPP and
//! the edge element format.

use std::collections::HashMap;
use std::path::Path;

use netgen_gprim::Point3;
use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::index::{FaceRegionIndex, PointIndex};
use netgen_mesh::Mesh;

use crate::{save, FormatError, WriteOptions};

pub(crate) fn pt(mesh: &Mesh, pi: PointIndex) -> Point3 {
    *mesh.points()[pi.idx().expect("invalid point")].point()
}

pub(crate) fn bcprop(mesh: &Mesh, fi: FaceRegionIndex) -> i32 {
    mesh.face_descriptor(fi).expect("face descriptor").bcproperty()
}

fn fixed(prec: usize) -> Ostream {
    let mut o = Ostream::default();
    o.precision(prec);
    o.fixed();
    o.showpoint();
    o
}

/// `WriteNeutralFormat`
pub fn write_neutral_format(mesh: &Mesh, path: &Path, opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = fixed(6);
    o.i(mesh.points().len() as i64).s("\n");
    for mp in mesh.points() {
        let p = mp.point();
        o.width(10).f(p[0]).s(" ");
        o.width(9).f(p[1]).s(" ");
        if mesh.dimension() == 3 {
            o.width(9).f(p[2]);
        }
        o.s("\n");
    }
    if mesh.dimension() == 3 {
        o.i(mesh.volume_elements().len() as i64).s("\n");
        for el in mesh.volume_elements() {
            let mut el = *el;
            if opts.inverttets {
                el.invert();
            }
            o.width(4).i(el.index().nr1()).s("  ");
            for &p in el.pnums() {
                o.s(" ");
                o.width(8).i(p.nr1());
            }
            o.s("\n");
        }
    }
    o.i(mesh.surface_elements().len() as i64).s("\n");
    for el in mesh.surface_elements() {
        let mut el = *el;
        if opts.inverttrigs {
            el.invert();
        }
        o.width(4).i(bcprop(mesh, el.index())).s("    ");
        for &p in el.pnums() {
            o.s(" ");
            o.width(8).i(p.nr1());
        }
        o.s("\n");
    }
    if mesh.dimension() == 2 {
        o.i(mesh.segments().len() as i64).s("\n");
        for seg in mesh.segments() {
            o.width(4).i(seg.index().nr1()).s("    ");
            for &p in seg.pnums() {
                o.s(" ");
                o.width(8).i(p.nr1());
            }
            o.s("\n");
        }
    }
    save(path, o)
}

/// `WriteSurfaceFormat`
pub fn write_surface_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.s("surfacemesh").endl();
    o.i(mesh.points().len() as i64).endl();
    for mp in mesh.points() {
        for j in 0..3 {
            o.width(10).f(mp.point()[j]).s(" ");
        }
        o.endl();
    }
    o.i(mesh.surface_elements().len() as i64).endl();
    for sel in mesh.surface_elements() {
        for j in 0..3 {
            o.width(8).i(sel[j].nr1());
        }
        o.endl();
    }
    save(path, o)
}

fn stl_facet(o: &mut Ostream, p1: Point3, p2: Point3, p3: Point3) {
    o.s("facet normal ");
    let mut normal = (p2 - p1).cross(&(p3 - p1));
    if normal.length() != 0.0 {
        normal /= normal.length();
    }
    o.f(normal[0]).s(" ").f(normal[1]).s(" ").f(normal[2]).s("\n");
    o.s("outer loop\n");
    for p in [p1, p2, p3] {
        o.s("vertex ").f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s("\n");
    }
    o.s("endloop\n");
    o.s("endfacet\n");
}

/// `WriteSTLFormat`
pub fn write_stl_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.precision(10);
    o.s("solid").endl();
    for sel in mesh.surface_elements() {
        stl_facet(&mut o, pt(mesh, sel[0]), pt(mesh, sel[1]), pt(mesh, sel[2]));
    }
    o.s("endsolid").endl();
    save(path, o)
}

/// `WriteSTLExtFormat`: one solid per boundary condition number.
pub fn write_stl_ext_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    o.precision(10);
    let mut face_bcs: Vec<i32> = Vec::new();
    let mut mapping: Vec<Vec<usize>> = Vec::new();
    for face_nr in 1..=mesh.nfd() {
        let bc = mesh.face_descriptors()[face_nr - 1].bcproperty();
        match face_bcs.iter().position(|&b| b == bc) {
            Some(i) => mapping[i].push(face_nr),
            None => {
                face_bcs.push(bc);
                mapping.push(vec![face_nr]);
            }
        }
    }
    for (bc, faces) in face_bcs.iter().zip(&mapping) {
        o.s("solid Boundary_").i(*bc).s("\n");
        for &face_nr in faces {
            for sei in mesh.surface_elements_of_face(FaceRegionIndex::from_nr1(face_nr as i32)) {
                let el = mesh.surface_elements()[sei.idx().expect("element")];
                stl_facet(&mut o, pt(mesh, el[0]), pt(mesh, el[1]), pt(mesh, el[2]));
            }
        }
        o.s("endsolid Boundary_").i(*bc).s("\n");
    }
    save(path, o)
}

const VRML_HEAD: &str = "#VRML V2.0 utf8 \nBackground {\n    skyColor [1 1 1]\n    groundColor [1 1 1]\n}\nGroup{ children [\nShape{ \nappearance Appearance { material Material { }} \n";

fn vrml_points(o: &mut Ostream, mesh: &Mesh) {
    for mp in mesh.points() {
        let p = mp.point();
        o.width(10).f(p[0]).s(" ");
        o.f(p[1]).s(" ");
        o.f(p[2]).s(" \n");
    }
}

/// `WriteVRMLFormat (mesh, false, filename)`
pub fn write_vrml_lineset(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = fixed(6);
    o.s(VRML_HEAD).s("geometry IndexedLineSet { \ncoord Coordinate { point [ \n");
    vrml_points(&mut o, mesh);
    o.s("  ] } \ncoordIndex [ \n");
    for el in mesh.surface_elements() {
        for j in 0..3 {
            o.width(8).i(el[j].nr1() - 1);
        }
        o.width(8).i(el[0].nr1() - 1);
        o.s(" -1 \n");
    }
    o.s("  ] \n");
    o.s("colorPerVertex FALSE \n} } #end of Shape\n] } \n");
    save(path, o)
}

/// `WriteVRMLFormat (mesh, true, filename)`
pub fn write_vrml_faceset(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = fixed(6);
    o.s(VRML_HEAD).s("geometry IndexedFaceSet { \ncoord Coordinate { point [ \n");
    vrml_points(&mut o, mesh);
    o.s("  ] } \ncoordIndex [ \n");
    for el in mesh.surface_elements() {
        for j in 0..3 {
            o.width(8).i(el[j].nr1() - 1);
        }
        o.s(" -1 \n");
    }
    o.s("  ] \n");
    o.s("color Color { color [1 0 0, 0 1 0, 0 0 1, 1 1 0]} \ncolorIndex [\n");
    for el in mesh.surface_elements() {
        o.i(bcprop(mesh, el.index()));
        o.endl();
    }
    o.s(
        " ] \ncolorPerVertex FALSE \ncreaseAngle 0 \nsolid FALSE \nccw FALSE \nconvex TRUE \n} } # end of Shape\n] }\n",
    );
    save(path, o)
}

/// `WriteFEPPFormat`; 2D meshes give an empty file, like upstream.
pub fn write_fepp_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    let mut o = Ostream::default();
    if mesh.dimension() == 3 {
        o.precision(5);
        o.fixed();
        o.showpoint();
        o.s("volumemesh4").endl();
        o.i(mesh.surface_elements().len() as i64).endl();
        for el in mesh.surface_elements() {
            o.width(4).i(el.index().nr1()).s(" ");
            o.width(4).i(bcprop(mesh, el.index())).s(" ");
            o.width(4).i(el.np() as i64).s("    ");
            for &p in el.pnums() {
                o.width(8).i(p.nr1());
            }
            o.s("\n");
        }
        o.i(mesh.volume_elements().len() as i64).s("\n");
        for el in mesh.volume_elements() {
            o.width(4).i(el.index().nr1()).s(" ");
            o.width(4).i(el.np() as i64).s(" ");
            for &p in el.pnums() {
                o.width(8).i(p.nr1());
            }
            o.s("\n");
        }
        o.i(mesh.points().len() as i64).s("\n");
        for mp in mesh.points() {
            let p = mp.point();
            o.width(10).f(p[0]).s(" ");
            o.width(9).f(p[1]).s(" ");
            o.width(9).f(p[2]).s("\n");
        }
        o.s("0").endl();
    }
    save(path, o)
}

/// The topology's edge numbers (1-based) of local edges `edges` of an
/// element with points `pnums` (`MeshTopology::GetEdges`).
pub(crate) fn element_edge_numbers(
    map: &HashMap<[PointIndex; 2], usize>,
    pnums: &[PointIndex],
    edges: &[[i32; 2]],
) -> Vec<usize> {
    edges
        .iter()
        .map(|e| {
            let (a, b) = (pnums[e[0] as usize], pnums[e[1] as usize]);
            let key = if a < b { [a, b] } else { [b, a] };
            map[&key] + 1
        })
        .collect()
}

pub(crate) fn edge_map(mesh: &Mesh) -> HashMap<[PointIndex; 2], usize> {
    mesh.topology_numbering().edges.iter().enumerate().map(|(i, e)| (*e, i)).collect()
}

/// `WriteEdgeElementFormat`
pub fn write_edge_element_format(mesh: &Mesh, path: &Path, opts: &WriteOptions) -> Result<(), FormatError> {
    let map = edge_map(mesh);
    let nedges = mesh.topology_numbering().edges.len();
    let mut o = fixed(6);
    o.i(mesh.points().len() as i64).s("\n");
    for mp in mesh.points() {
        let p = mp.point();
        o.width(10).f(p[0]).s(" ");
        o.width(9).f(p[1]).s(" ");
        o.width(9).f(p[2]).s("\n");
    }
    o.i(mesh.volume_elements().len() as i64).s(" ").i(nedges as i64).s("\n");
    for orig in mesh.volume_elements() {
        let mut el = *orig;
        if opts.inverttets {
            el.invert();
        }
        o.width(4).i(el.index().nr1()).s("  ");
        o.width(8).i(el.np() as i64);
        for &p in el.pnums() {
            o.s(" ");
            o.width(8).i(p.nr1());
        }
        let ledges = orig.typ().edges();
        let eledges = element_edge_numbers(&map, orig.pnums(), ledges);
        o.endl().s("      ");
        o.width(8).i(eledges.len() as i64);
        for e in &eledges {
            o.s(" ");
            o.width(8).i(*e as i64);
        }
        o.s("\n");
        o.s("              ");
        for e in ledges {
            o.s(" ");
            let orient = if orig[e[0] as usize] > orig[e[1] as usize] { -1 } else { 1 };
            o.width(8).i(orient);
        }
        o.s("\n");
    }
    o.i(mesh.surface_elements().len() as i64).s("\n");
    for orig in mesh.surface_elements() {
        let mut el = *orig;
        if opts.inverttrigs {
            el.invert();
        }
        o.width(4).i(bcprop(mesh, el.index())).s("  ");
        o.width(8).i(el.np() as i64);
        for &p in el.pnums() {
            o.s(" ");
            o.width(8).i(p.nr1());
        }
        let edges = element_edge_numbers(&map, orig.pnums(), orig.typ().edges());
        o.endl().s("      ");
        o.width(8).i(edges.len() as i64);
        for e in &edges {
            o.s(" ");
            o.width(8).i(*e as i64);
        }
        o.s("\n");
    }
    o.i(nedges as i64).s("\n");
    for e in &mesh.topology_numbering().edges {
        o.width(4).i(e[0].nr1());
        o.s(" ");
        o.width(8).i(e[1].nr1()).endl();
    }
    save(path, o)
}
