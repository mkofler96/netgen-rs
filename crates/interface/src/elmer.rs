//! The Elmer format (`writeelmer.cpp`): a directory with header, nodes,
//! elements, boundary and names files.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::{Element2d, ElementType};
use netgen_mesh::index::PointIndex;
use netgen_mesh::Mesh;

use crate::writeuser::bcprop;
use crate::{save, FormatError, WriteOptions};

fn tmap(t: ElementType) -> i32 {
    use ElementType as T;
    match t {
        T::Trig => 303,
        T::Trig6 => 306,
        T::Quad => 404,
        T::Quad8 => 408,
        T::Tet => 504,
        T::Tet10 => 510,
        T::Pyramid => 605,
        T::Pyramid13 => 613,
        T::Prism => 706,
        T::Prism15 => 715,
        T::Hex => 808,
        T::Hex20 => 820,
        // std::map's operator[] default
        _ => 0,
    }
}

/// The 1-based point order of each type (`pmap`).
fn pmap(t: ElementType) -> Vec<usize> {
    use ElementType as T;
    match t {
        T::Trig => vec![1, 2, 3],
        T::Trig6 => vec![1, 2, 3, 6, 4, 5],
        T::Quad | T::Tet => vec![1, 2, 3, 4],
        T::Quad8 => vec![1, 2, 3, 4, 5, 8, 6, 7],
        T::Tet10 => vec![1, 2, 3, 4, 5, 8, 6, 7, 9, 10],
        T::Pyramid => vec![1, 2, 3, 4, 5],
        T::Hex20 => vec![1, 2, 3, 4, 5, 8, 6, 7, 8, 9, 12, 10, 11, 17, 20, 19, 18, 13, 16, 14, 15],
        _ => (1..=t.np()).collect(),
    }
}

fn face_key(el: &Element2d) -> Result<[PointIndex; 3], FormatError> {
    use ElementType as T;
    match el.typ() {
        T::Trig | T::Trig6 => {
            let mut k = [el[0], el[1], el[2]];
            k.sort();
            Ok(k)
        }
        T::Quad | T::Quad8 => {
            let mut k = [el[0], el[1], el[2], el[3]];
            k.sort();
            Ok([k[0], k[1], k[2]])
        }
        _ => Err(FormatError::Unsupported("Got invalid type (no face)".into())),
    }
}

/// `WriteElmerFormat`: `path` is the directory.
pub fn write_elmer_format(mesh: &Mesh, path: &Path, opts: &WriteOptions) -> Result<(), FormatError> {
    std::fs::create_dir_all(path)?;
    let mut oh = Ostream::default();
    let mut on = Ostream::default();
    let mut oe = Ostream::default();
    let mut ob = Ostream::default();
    let mut onames = Ostream::default();
    let res = (|| {
        for codim in 0..mesh.dimension() - 1 {
            let dim = mesh.dimension() - codim;
            for i0 in 0..mesh.n_regions(dim) {
                let name = mesh.region_name(dim, i0 as i32 + 1);
                if name.is_empty() || name == "default" {
                    continue;
                }
                onames.s("$").s(name).s("=").i(i0 as i64 + 1).s("\n");
            }
        }
        let mut face2volelement: HashMap<[PointIndex; 3], usize> = HashMap::new();
        let mut face = Element2d::trig([PointIndex::INVALID; 3]);
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            let mut linear = netgen_mesh::element::Element::from_np(el.nv()).expect("linear element");
            for k in 0..el.nv() {
                linear[k] = el[k];
            }
            for j in 1..=el.nfaces() {
                linear.get_face(j, &mut face);
                face2volelement.insert(face_key(&face)?, i + 1);
            }
        }
        let mut elcount: BTreeMap<i32, (ElementType, usize)> = BTreeMap::new();
        for (i, mp) in mesh.points().iter().enumerate() {
            let p = mp.point();
            on.i(i as i64 + 1).s(" -1 ").f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s("\n");
        }
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            let mut el = *el;
            if opts.inverttets {
                el.invert();
            }
            let t = el.typ();
            elcount.entry(t as i32).or_insert((t, 0)).1 += 1;
            oe.i(i as i64 + 1).s(" ").i(el.index().nr1()).s(" ").i(tmap(t)).s("  ");
            let map = pmap(t);
            for j in 0..el.np() {
                oe.s(" ").i(el[map[j] - 1].nr1());
            }
            oe.s("\n");
        }
        for (i, el) in mesh.surface_elements().iter().enumerate() {
            let mut el = *el;
            if opts.inverttrigs {
                el.invert();
            }
            let t = el.typ();
            elcount.entry(t as i32).or_insert((t, 0)).1 += 1;
            let key = face_key(&el)?;
            let Some(&elind) = face2volelement.get(&key) else {
                return Err(FormatError::Unsupported(format!(
                    "illegal key: {} {} {} ",
                    key[0].nr1(),
                    key[1].nr1(),
                    key[2].nr1()
                )));
            };
            ob.i(i as i64 + 1).s(" ").i(bcprop(mesh, el.index())).s(" ").i(elind as i64).s(" 0 ").i(tmap(t)).s("    ");
            let map = pmap(t);
            for j in 0..el.np() {
                ob.s(" ").i(el[map[j] - 1].nr1());
            }
            ob.s("\n");
        }
        oh.i(mesh.points().len() as i64).s(" ").i(mesh.volume_elements().len() as i64).s(" ");
        oh.i(mesh.surface_elements().len() as i64).s("\n").s("2\n");
        for (t, count) in elcount.values() {
            oh.i(tmap(*t)).s(" ").i(*count as i64).s("\n");
        }
        Ok(())
    })();
    // upstream's streams are flushed while the exception unwinds
    save(&path.join("mesh.header"), oh)?;
    save(&path.join("mesh.nodes"), on)?;
    save(&path.join("mesh.elements"), oe)?;
    save(&path.join("mesh.boundary"), ob)?;
    save(&path.join("mesh.names"), onames)?;
    res
}
