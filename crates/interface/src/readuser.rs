//! Reading meshes (`readuser.cpp`'s `ReadFile`, by file extension): surface
//! meshes (`.surf`), I-DEAS universal files (`.unv`), FEPP 2D (`.mesh2d`),
//! the neutral format (`.mesh`), Olaf's `.emt`/`.pkt` pairs, STL, and,
//! through their own modules, TET (`.tet`) and Pro/ENGINEER (`.fnf`).

use std::collections::HashMap;
use std::path::Path;

use netgen_gprim::{dist, Point3};
use netgen_mesh::cpp_io::{Istream, ParseError};
use netgen_mesh::element::{Element, Element2d, ElementType, Segment};
use netgen_mesh::index::{EdgeRegionIndex, FaceRegionIndex, PointIndex, VolumeRegionIndex};
use netgen_mesh::region::{EdgeRegion, FaceRegion};
use netgen_mesh::Mesh;

use crate::FormatError;

impl From<ParseError> for FormatError {
    fn from(e: ParseError) -> Self {
        Self::Unsupported(e.to_string())
    }
}

fn pnr(i: i32) -> PointIndex {
    PointIndex::from_nr1(i)
}

/// `ReadFile`: reads `path` into `mesh` by its extension.
///
/// # Errors
///
/// If the file cannot be read or is malformed.
pub fn read_file(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let ext = path.extension().and_then(|e| e.to_str()).map(|e| format!(".{e}")).unwrap_or_default();
    match ext.as_str() {
        ".surf" => {
            if !read_surf(mesh, path)? {
                return Ok(());
            }
        }
        ".unv" => read_unv(mesh, path)?,
        ".mesh2d" => {
            // upstream adds the elements before their points and without
            // face descriptors, and crashes
            return Err(FormatError::Unsupported("FEPP 2D meshes cannot be read (broken upstream)".into()));
        }
        ".mesh" => read_neutral(mesh, path)?,
        ".emt" => read_emt(mesh, path)?,
        ".tet" => crate::readtet::read_tet_format(mesh, path)?,
        ".fnf" => crate::readfnf::read_fnf_format(mesh, path)?,
        ".stl" | ".stlb" => read_stl(mesh, path)?,
        _ => {}
    }
    mesh.reconstruct_edge_descriptors(None, None);
    Ok(())
}

/// `.surf`; `false` where upstream returns early on a bad point number.
fn read_surf(mesh: &mut Mesh, path: &Path) -> Result<bool, FormatError> {
    let text = std::fs::read_to_string(path)?;
    let mut is = Istream::new(&text);
    is.word();
    let np = is.int()?;
    for _ in 0..np {
        let p = Point3::new(is.double()?, is.double()?, is.double()?);
        mesh.add_point(p);
    }
    mesh.clear_face_descriptors();
    mesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 0));
    let nbe = is.int()?;
    for _ in 0..nbe {
        let mut el = Element2d::trig([PointIndex::INVALID; 3]);
        el.set_index(FaceRegionIndex::from_nr1(1));
        for j in 0..3 {
            let v = is.int()?;
            el[j] = pnr(v);
            if v < 1 || v > np {
                return Ok(false);
            }
        }
        mesh.add_surface_element(el);
    }
    Ok(true)
}

/// The neutral format: linear tetrahedra and triangles; a file not
/// starting with a number is skipped, like upstream.
fn read_neutral(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let text = std::fs::read_to_string(path)?;
    let mut is = Istream::new(&text);
    let Some(np) = is.try_int() else {
        return Ok(());
    };
    for _ in 0..np {
        let p = Point3::new(is.double()?, is.double()?, is.double()?);
        mesh.add_point(p);
    }
    let ne = is.int()?;
    for _ in 0..ne {
        let mat = is.int()?;
        let mut el = Element::tet([PointIndex::INVALID; 4]);
        el.set_index(VolumeRegionIndex::from_nr1(mat));
        for j in 0..4 {
            el[j] = pnr(is.int()?);
        }
        mesh.add_volume_element(el);
    }
    mesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 0));
    let mut nfd = 1;
    let nse = is.int()?;
    for _ in 0..nse {
        let mat = is.int()?;
        let mut el = Element2d::trig([PointIndex::INVALID; 3]);
        el.set_index(FaceRegionIndex::from_nr1(mat));
        while nfd < mat {
            nfd += 1;
            mesh.add_face_descriptor(FaceRegion::new(nfd, nfd, 0, 0));
        }
        for j in 0..3 {
            el[j] = pnr(is.int()?);
        }
        mesh.add_surface_element(el);
    }
    Ok(())
}

/// Olaf's format: points from the `.pkt` file next to the `.emt`, plus
/// upstream's hard-wired `ngusers/guenter/cylinder.surf` if present.
fn read_emt(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let emt = std::fs::read_to_string(path)?;
    let pkt = std::fs::read_to_string(path.with_extension("pkt")).unwrap_or_default();
    let mut inpkt = Istream::new(&pkt);
    let np = inpkt.try_int().unwrap_or(0);
    let mut values = Vec::new();
    for _ in 0..np {
        let p = Point3::new(inpkt.double()?, inpkt.double()?, inpkt.double()?);
        inpkt.int()?;
        values.push(inpkt.double()?);
        mesh.add_point(p);
    }
    mesh.clear_face_descriptors();
    for bc in 1..=5 {
        let i = mesh.add_face_descriptor(FaceRegion::new(0, 1, 0, 0));
        mesh.face_descriptor_mut(i).expect("fd").set_bcproperty(bc);
    }
    let mut inemt = Istream::new(&emt);
    let nse = inemt.int()?;
    for i in 1..=nse {
        let p1 = inemt.int()? + 1;
        let mut p2 = inemt.int()? + 1;
        let mut p3 = inemt.int()? + 1;
        let bcprop = inemt.int()?;
        inemt.double()?;
        if i > 110354 {
            std::mem::swap(&mut p2, &mut p3);
        }
        if mesh.points()[(p1 - 1) as usize].point()[0] < 0.25 {
            std::mem::swap(&mut p2, &mut p3);
        }
        let mut el = Element2d::trig([pnr(p1), pnr(p2), pnr(p3)]);
        let index = if bcprop == 1 {
            if values[(p1 - 1) as usize] < -69999.0 {
                1
            } else {
                2
            }
        } else {
            3
        };
        el.set_index(FaceRegionIndex::from_nr1(index));
        mesh.add_surface_element(el);
    }
    let cyl = std::fs::read_to_string("ngusers/guenter/cylinder.surf").unwrap_or_default();
    let mut incyl = Istream::new(&cyl);
    if let Some(npcyl) = incyl.try_int() {
        for _ in 0..npcyl {
            let p = Point3::new(incyl.double()?, incyl.double()?, incyl.double()?);
            mesh.add_point(p);
        }
        let nsecyl = incyl.int()?;
        for _ in 0..nsecyl {
            let (a, b, c) = (incyl.int()? + np, incyl.int()? + np, incyl.int()? + np);
            let mut el = Element2d::trig([pnr(a), pnr(b), pnr(c)]);
            el.set_index(FaceRegionIndex::from_nr1(5));
            mesh.add_surface_element(el);
        }
    }
    Ok(())
}

fn read_stl(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let geom = netgen_stl::StlGeometry::load(path, false)
        .map_err(|e| FormatError::Unsupported(format!("cannot read STL file: {e:?}")))?;
    mesh.set_dimension(3);
    for i in 1..=geom.np() {
        mesh.add_point(geom.point(i));
    }
    mesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 1));
    for ti in 1..=geom.nt() {
        let t = geom.triangle(ti);
        let mut el = Element2d::trig([pnr(t.p(0)), pnr(t.p(1)), pnr(t.p(2))]);
        el.set_index(FaceRegionIndex::from_nr1(1));
        mesh.add_surface_element(el);
    }
    Ok(())
}

/// Reads one I-DEAS coordinate, `D` exponents allowed.
fn unv_coord(tok: &str) -> Result<f64, FormatError> {
    tok.replace('D', "E").parse().map_err(|_| FormatError::Unsupported(format!("bad coordinate {tok:?}")))
}

/// I-DEAS universal files: nodes (2411), elements (2412) and groups (2467).
fn read_unv(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let text = std::fs::read_to_string(path)?;
    let mut is = Istream::new(&text);
    mesh.clear_face_descriptors();
    let fd = mesh.add_face_descriptor(FaceRegion::new(0, 1, 0, 0));
    mesh.face_descriptor_mut(fd).expect("fd").set_bcproperty(1);
    // label -> (number, codim)
    let mut element_map: HashMap<i32, (usize, i32)> = HashMap::new();
    let mut dim = 3;
    let mut bccounter = 0;
    let mut tmp_segments: Vec<Segment> = Vec::new();
    while let Some(reco) = is.word() {
        match reco {
            "-1" => continue,
            "2411" => {
                loop {
                    let pi = is.int()?;
                    if pi == -1 {
                        break;
                    }
                    is.int()?;
                    is.int()?;
                    is.int()?;
                    let x = unv_coord(is.word().unwrap_or(""))?;
                    let y = unv_coord(is.word().unwrap_or(""))?;
                    let z = unv_coord(is.word().unwrap_or(""))?;
                    mesh.add_point(Point3::new(x, y, z));
                }
                let (pmin, pmax) = mesh.get_box(-1);
                if (pmin[2] - pmax[2]).abs() < 1e-10 * dist(&pmin, &pmax) {
                    mesh.set_dimension(2);
                    dim = 2;
                }
            }
            "2412" => loop {
                let label = is.int()?;
                if label == -1 {
                    break;
                }
                let fe_id = is.int()?;
                is.int()?;
                is.int()?;
                is.int()?;
                let nnodes = is.int()?;
                if (11..=32).contains(&fe_id) {
                    is.int()?;
                    is.int()?;
                    is.int()?;
                }
                let mut nodes = Vec::new();
                for _ in 0..nnodes {
                    nodes.push(is.int()?);
                }
                match fe_id {
                    11 | 22 => {
                        let mut el = if fe_id == 11 {
                            Segment::new(pnr(nodes[0]), pnr(nodes[1]))
                        } else {
                            let mut s = Segment::new(pnr(nodes[0]), pnr(nodes[2]));
                            s[2] = pnr(nodes[1]);
                            s
                        };
                        if dim == 3 {
                            tmp_segments.push(el);
                            element_map.insert(label, (tmp_segments.len(), 2));
                        } else {
                            el.set_index(EdgeRegionIndex::INVALID);
                            let nr = mesh.add_segment(el);
                            element_map.insert(label, (nr.nr1() as usize, 2));
                        }
                    }
                    41 | 42 => {
                        let mut el = Element2d::new(if fe_id == 41 { ElementType::Trig } else { ElementType::Trig6 })
                            .expect("type");
                        el.set_index(FaceRegionIndex::from_nr1(1));
                        if fe_id == 41 {
                            for (j, &n) in nodes.iter().enumerate() {
                                el[j] = pnr(n);
                            }
                        } else {
                            for (jj, j) in [0, 2, 4, 3, 5, 1].into_iter().enumerate() {
                                el[jj] = pnr(nodes[j]);
                            }
                        }
                        let nr = mesh.add_surface_element(el);
                        element_map.insert(label, (nr.nr1() as usize, 1));
                    }
                    111 | 118 => {
                        let mut el = Element::new(if fe_id == 111 { ElementType::Tet } else { ElementType::Tet10 })
                            .expect("type");
                        el.set_index(VolumeRegionIndex::from_nr1(1));
                        if fe_id == 111 {
                            for (j, &n) in nodes.iter().enumerate() {
                                el[j] = pnr(n);
                            }
                        } else {
                            for (jj, j) in [0, 2, 4, 9, 1, 5, 6, 3, 7, 8].into_iter().enumerate() {
                                el[jj] = pnr(nodes[j]);
                            }
                        }
                        let nr = mesh.add_volume_element(el);
                        element_map.insert(label, (nr.nr1() as usize, 0));
                    }
                    _ => {}
                }
            },
            "2467" => {
                let mut matnr = 1;
                while let Some(mut len) = is.try_int() {
                    if len == -1 {
                        break;
                    }
                    for _ in 0..7 {
                        len = is.int()?;
                    }
                    let name = is.word().unwrap_or("").to_owned();
                    is.int()?;
                    let index = is.int()?;
                    is.int()?;
                    is.int()?;
                    let (nr, codim) = *element_map.entry(index).or_insert((0, 0));
                    let mut fdnr = -1;
                    match codim {
                        0 => {
                            matnr += 1;
                            mesh.set_material(matnr, &name);
                            set_vol_index(mesh, nr, matnr);
                        }
                        1 => {
                            if dim == 3 {
                                let bcpr = mesh.nfd() as i32;
                                let fi = mesh.add_face_descriptor(FaceRegion::new(bcpr, 0, 0, 0));
                                fdnr = fi.nr1();
                                mesh.face_descriptor_mut(fi).expect("fd").set_bcproperty(bcpr + 1);
                                mesh.set_bc_name(bcpr, &name);
                                set_surf_index(mesh, nr, fdnr);
                                bccounter += 1;
                            } else {
                                let fi = mesh.add_face_descriptor(FaceRegion::new(matnr, 0, 0, 0));
                                fdnr = fi.nr1();
                                mesh.set_material(matnr, &name);
                                set_surf_index(mesh, nr, matnr);
                                mesh.face_descriptor_mut(fi).expect("fd").set_bcproperty(matnr);
                                matnr += 1;
                            }
                        }
                        2 => {
                            if dim == 3 {
                                let bcpr = mesh.edge_descriptors().len() as i32 + 1;
                                let mut ed = EdgeRegion::default();
                                ed.set_surfnr(0, bcpr);
                                ed.name.set(Some(name.clone()));
                                mesh.add_edge_descriptor(ed);
                                mesh.add_segment(tmp_segments[nr - 1]);
                            } else {
                                let si = netgen_mesh::index::SegmentIndex::from_nr1(nr as i32);
                                mesh.segment_mut(si).expect("segment").set_index(EdgeRegionIndex::from_nr0(bccounter));
                                mesh.set_bc_name(bccounter, &name);
                                bccounter += 1;
                            }
                        }
                        _ => {}
                    }
                    for _ in 0..len - 1 {
                        is.int()?;
                        let index = is.int()?;
                        is.int()?;
                        is.int()?;
                        let (nr, _) = *element_map.entry(index).or_insert((0, 0));
                        match codim {
                            0 => set_vol_index(mesh, nr, matnr),
                            1 => {
                                if dim == 3 {
                                    set_surf_index(mesh, nr, fdnr);
                                } else {
                                    set_surf_index(mesh, nr, matnr - 1);
                                    let fi = FaceRegionIndex::from_nr1(fdnr);
                                    mesh.face_descriptor_mut(fi).expect("fd").set_bcproperty(matnr);
                                }
                            }
                            2 => {
                                if dim == 3 {
                                    mesh.add_segment(tmp_segments[nr - 1]);
                                } else {
                                    let si = netgen_mesh::index::SegmentIndex::from_nr1(nr as i32);
                                    mesh.segment_mut(si)
                                        .expect("segment")
                                        .set_index(EdgeRegionIndex::from_nr1(bccounter));
                                }
                            }
                            _ => {}
                        }
                    }
                }
            }
            _ => {
                // skip the data field
                while let Some(w) = is.word() {
                    if w == "-1" {
                        break;
                    }
                }
            }
        }
    }
    if dim == 2 {
        let mut bccounter_tmp = bccounter;
        for si in 0..mesh.segments().len() {
            if !mesh.segments()[si].index().is_valid() {
                mesh.segments_mut()[si].set_index(EdgeRegionIndex::from_nr0(bccounter));
                if bccounter_tmp == bccounter {
                    mesh.set_bc_name(bccounter, "default");
                }
                bccounter_tmp += 1;
            }
        }
        mesh.reconstruct_edge_descriptors(None, None);
    }
    mesh.rebuild_surface_element_lists();
    mesh.update_topology();
    Ok(())
}

fn set_vol_index(mesh: &mut Mesh, nr: usize, dom: i32) {
    let ei = netgen_mesh::index::ElementIndex::from_nr1(nr as i32);
    mesh.volume_element_mut(ei).expect("element").set_index(VolumeRegionIndex::from_nr1(dom));
}

fn set_surf_index(mesh: &mut Mesh, nr: usize, fd: i32) {
    let sei = netgen_mesh::index::SurfaceElementIndex::from_nr1(nr as i32);
    mesh.surface_element_mut(sei).expect("element").set_index(FaceRegionIndex::from_nr1(fd));
}
