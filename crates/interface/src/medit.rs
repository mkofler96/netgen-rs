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

/// `ReadMeditFormat`: vertices, edges, triangles and tetrahedra (inverted
/// to netgen's orientation); the other sections are skipped.
///
/// # Errors
///
/// If the file cannot be read or is malformed.
pub fn read_medit_format(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    use std::collections::HashMap;

    use netgen_gprim::Point3;
    use netgen_mesh::cpp_io::Istream;
    use netgen_mesh::element::{Element, Element2d, Segment};
    use netgen_mesh::index::{EdgeRegionIndex, FaceRegionIndex, PointIndex, VolumeRegionIndex};
    use netgen_mesh::region::FaceRegion;

    let text = std::fs::read_to_string(path)?;
    let mut is = Istream::new(&text);
    mesh.clear_face_descriptors();
    let mut index_cnt = [0i32; 4];
    let mut index_map: HashMap<(usize, i32), i32> = HashMap::new();
    let mut get_index = |mesh: &mut Mesh, eldim: usize, index: i32| -> i32 {
        if let Some(&n) = index_map.get(&(eldim, index)) {
            return n;
        }
        index_cnt[eldim] += 1;
        let n = index_cnt[eldim];
        index_map.insert((eldim, index), n);
        if eldim == 1 {
            mesh.add_edge_descriptor(EdgeRegion::default());
        }
        if eldim == 2 {
            let mut fd = FaceRegion::new(n - 1, 1, 0, 0);
            fd.set_bcproperty(n);
            mesh.add_face_descriptor(fd);
        }
        n
    };
    let pi = |v: i32| PointIndex::from_nr1(v);
    let mut dim = 3;
    while let Some(token) = is.word() {
        match token {
            "End" => break,
            "MeshVersionFormatted" => {
                is.int()?;
            }
            "Dimension" => {
                dim = is.int()?;
                mesh.set_dimension(dim);
            }
            "Vertices" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut p = Point3::new(0., 0., 0.);
                    for i in 0..dim as usize {
                        p[i] = is.double()?;
                    }
                    is.int()?;
                    mesh.add_point(p);
                }
            }
            "Edges" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut seg = Segment::new(pi(is.int()?), pi(is.int()?));
                    let idx = is.int()?;
                    let e = get_index(mesh, 1, idx);
                    seg.set_index(EdgeRegionIndex::from_nr1(e));
                    mesh.add_segment(seg);
                }
            }
            "Triangles" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut sel = Element2d::trig([pi(is.int()?), pi(is.int()?), pi(is.int()?)]);
                    let idx = is.int()?;
                    let f = get_index(mesh, 2, idx);
                    sel.set_index(FaceRegionIndex::from_nr1(f));
                    mesh.add_surface_element(sel);
                }
            }
            "Tetrahedra" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut el = Element::tet([pi(is.int()?), pi(is.int()?), pi(is.int()?), pi(is.int()?)]);
                    let idx = is.int()?;
                    let d = get_index(mesh, 3, idx);
                    el.set_index(VolumeRegionIndex::from_nr1(d));
                    el.invert();
                    mesh.add_volume_element(el);
                }
            }
            "Corners" | "RequiredVertices" | "Ridges" => {
                let n = is.int()?;
                for _ in 0..n {
                    is.int()?;
                }
            }
            "Normals" | "Tangents" => {
                let n = is.int()?;
                for _ in 0..n * 3 {
                    is.double()?;
                }
            }
            "NormalAtVertices" | "TangentAtVertices" => {
                let n = is.int()?;
                for _ in 0..n * 2 {
                    is.int()?;
                }
            }
            _ => {
                let n = is.int()?;
                for _ in 0..n {
                    is.word();
                }
            }
        }
    }
    mesh.reconstruct_edge_descriptors(None, None);
    Ok(())
}
