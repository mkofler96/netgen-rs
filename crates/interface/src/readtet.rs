//! Reading the CST TET format (`readtetmesh.cpp`). The user data upstream
//! keeps for writing the file back (groups, ports, version) is dropped.
//!
//! Upstream adds the surface elements before creating the face
//! descriptors and crashes; here they get their descriptors afterwards,
//! as intended.

use std::path::Path;

use netgen_gprim::Point3;
use netgen_mesh::cpp_io::Istream;
use netgen_mesh::element::{Element, Element2d, Segment};
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::{EdgeRegionIndex, FaceRegionIndex, PointIndex, SurfaceElementIndex, VolumeRegionIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::Mesh;

use crate::FormatError;

/// Skips whitespace and `//` comment lines.
fn skip_comments(is: &mut Istream<'_>) {
    loop {
        let mut ch = is.get_char();
        while matches!(ch, Some(b' ' | b'\n' | b'\t' | b'\r')) {
            ch = is.get_char();
        }
        if ch != Some(b'/') {
            if ch.is_some() {
                is.putback();
            }
            return;
        }
        let ch2 = is.get_char();
        if ch2 != Some(b'/') {
            if ch2.is_some() {
                is.putback();
            }
            is.putback();
            return;
        }
        is.get_until(b'\n');
    }
}

/// `ReadTETFormat`
///
/// # Errors
///
/// If the file cannot be read or is malformed.
pub fn read_tet_format(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let text = std::fs::read_to_string(path)?;
    let mut is = Istream::new(&text);
    let mut version = String::new();
    let (mut nelts, mut nfaces, mut nedges, mut nnodes) = (0, 0, 0, 0);
    let (mut npm, mut ncpm, mut ncubic, mut npme, mut ncpme, mut npmf) = (0, 0, 0, 0, 0, 0);
    let (mut num_obj3d, mut num_obj2d, mut num_obj1d, mut num_obj0d) = (0, 0, 0, 0);
    let mut eldom: Vec<i32> = Vec::new();
    let (mut min_id3d, mut min_id2d) = (-1, -1);
    let mut segmentdata: Vec<[i32; 7]> = Vec::new();
    let mut tris: Vec<Element2d> = Vec::new();
    let mut tetfacedata: Vec<i32> = Vec::new();
    let mut inputsection = 0;
    loop {
        skip_comments(&mut is);
        match inputsection {
            0 => version = is.word().unwrap_or("").to_owned(),
            1 => {
                is.int()?;
            }
            2 => {
                is.double()?;
            }
            3 => {
                for _ in 0..3 {
                    is.double()?;
                }
            }
            4 => {
                for _ in 0..3 {
                    is.double()?;
                }
            }
            5 => {
                for _ in 0..4 {
                    is.int()?;
                }
            }
            6 => {
                nelts = is.int()?;
                nfaces = is.int()?;
                nedges = is.int()?;
                nnodes = is.int()?;
            }
            7 => {
                for _ in 0..nnodes {
                    is.int()?;
                    let p = Point3::new(is.double()?, is.double()?, is.double()?);
                    is.int()?;
                    is.int()?;
                    mesh.add_point(p);
                }
            }
            8 => npm = is.int()?,
            9 => {
                for _ in 0..npm * 3 {
                    is.int()?;
                }
            }
            10 => ncpm = is.int()?,
            11 => {
                for _ in 0..ncpm * 7 {
                    is.int()?;
                }
            }
            12 => ncubic = is.int()?,
            13 => {
                for _ in 0..ncubic * 15 {
                    is.int()?;
                }
            }
            14 => {
                for _ in 0..nedges {
                    let mut sd = [-1; 7];
                    is.int()?;
                    sd[0] = is.int()?;
                    sd[1] = is.int()?;
                    is.int()?;
                    sd[2] = is.int()?;
                    segmentdata.push(sd);
                }
            }
            15 => npme = is.int()?,
            16 => {
                for _ in 0..npme * 3 {
                    is.int()?;
                }
            }
            17 => ncpme = is.int()?,
            18 => {
                for _ in 0..ncpme * 7 {
                    is.int()?;
                }
            }
            19 => {
                for i in 0..nfaces {
                    let mut el = Element2d::trig([PointIndex::INVALID; 3]);
                    let trinum = is.int()?;
                    let mut segnum_ng = [0usize; 3];
                    let mut neg = [false; 3];
                    for j in 0..3 {
                        let segnum = is.int()?;
                        neg[j] = segnum < 0;
                        segnum_ng[j] = (segnum.abs() - 1) as usize;
                        let sd = &segmentdata[segnum_ng[j]];
                        el[j] = PointIndex::from_nr1(if neg[j] { sd[1] } else { sd[0] });
                        el.geominfo_mut()[j].trignum = trinum;
                    }
                    is.int()?;
                    let faceid = is.int()?;
                    if i == 0 || faceid < min_id2d {
                        min_id2d = faceid;
                    }
                    el.set_index(FaceRegionIndex::from_nr1(faceid));
                    if faceid > 0 {
                        for j in 0..3 {
                            let sd = &mut segmentdata[segnum_ng[j]];
                            if neg[j] {
                                sd[4] = faceid;
                                sd[6] = trinum;
                            } else {
                                sd[3] = faceid;
                                sd[5] = trinum;
                            }
                        }
                    }
                    tris.push(el);
                }
            }
            20 => npmf = is.int()?,
            21 => {
                let randomvec = netgen_gprim::Vec3::new(-1.32834, 3.82399, 0.5429151);
                let mut maxtransl = -1;
                for _ in 0..npmf {
                    let (tri1, tri2, transl) = (is.int()?, is.int()?, is.int()?);
                    maxtransl = maxtransl.max(transl);
                    let sorted = |t: usize, mesh: &Mesh| {
                        let mut v: Vec<(f64, PointIndex)> = (0..3)
                            .map(|j| {
                                let p = tris[t][j];
                                (mesh.points()[p.idx().expect("point")].point().to_vector() * randomvec, p)
                            })
                            .collect();
                        // BubbleSort: stable, by the sort values
                        for a in 0..3 {
                            for b in (a + 1..3).rev() {
                                if v[b - 1].0 > v[b].0 {
                                    v.swap(b - 1, b);
                                }
                            }
                        }
                        v
                    };
                    let n1 = sorted((tri1 - 1) as usize, mesh);
                    let n2 = sorted((tri2 - 1) as usize, mesh);
                    for j in 0..3 {
                        mesh.identifications_mut().add(n1[j].1, n2[j].1, transl);
                    }
                }
                for i in 1..=maxtransl {
                    mesh.identifications_mut().set_type(i, IdType::PERIODIC);
                }
            }
            22 => {
                eldom = vec![0; nelts as usize];
                for i in 0..nelts as usize {
                    is.int()?;
                    for _ in 0..4 {
                        let d = is.int()?;
                        tetfacedata.push(d.abs() - 1);
                        tetfacedata.push(i32::from(d < 0));
                    }
                    let domain = is.int()?;
                    eldom[i] = domain;
                    tetfacedata.push(domain);
                    if i == 0 || domain < min_id3d {
                        min_id3d = domain;
                    }
                }
            }
            23 => {
                for i in 0..nelts as usize {
                    is.int()?;
                    let mut el = Element::tet([PointIndex::INVALID; 4]);
                    for j in 0..4 {
                        el[j] = PointIndex::from_nr1(is.int()?);
                    }
                    let t = el[0];
                    el[0] = el[1];
                    el[1] = t;
                    el.set_index(VolumeRegionIndex::from_nr1(eldom[i]));
                    mesh.add_volume_element(el);
                }
            }
            24 => {
                num_obj3d = is.int()?;
                num_obj2d = is.int()?;
                num_obj1d = is.int()?;
                num_obj0d = is.int()?;
            }
            25 => {
                is.int()?;
            }
            26 | 28 | 29 => {
                let n = match inputsection {
                    26 => num_obj3d,
                    28 => num_obj1d,
                    _ => num_obj0d,
                };
                for _ in 0..n {
                    is.int()?;
                    let nelems = is.int()?;
                    for _ in 0..nelems {
                        is.int()?;
                    }
                }
            }
            27 => {
                for _ in 0..num_obj2d {
                    is.int()?;
                    let nelems = is.int()?;
                    for _ in 0..nelems {
                        is.int()?;
                        let mut port = is.get_char();
                        while port == Some(b' ') {
                            port = is.get_char();
                        }
                        if !matches!(port, Some(b'P' | b'p')) && port.is_some() {
                            is.putback();
                        }
                    }
                }
            }
            _ => break,
        }
        if inputsection == 4 && version == "1.1" {
            inputsection += 1;
        }
        inputsection += 1;
    }
    let v: f64 = version.parse().unwrap_or(0.0);
    let mut surfindices = vec![SurfaceElementIndex::INVALID; tris.len()];
    for (i, tri) in tris.iter_mut().enumerate() {
        // upstream adds them before any face descriptor exists, which
        // crashes; the per-face lists are rebuilt below instead
        if v <= 1.999999 {
            if tri.index().is_valid() {
                surfindices[i] = SurfaceElementIndex::from_usize(mesh.surface_elements().len());
                mesh.push_surface_element_raw(*tri);
            }
        } else if tri.index().is_valid() && tri.index().nr1() < min_id3d {
            tri.set_index(FaceRegionIndex::from_nr1(tri.index().nr1() - min_id2d + 1));
            surfindices[i] = SurfaceElementIndex::from_usize(mesh.surface_elements().len());
            mesh.push_surface_element_raw(*tri);
        }
    }
    mesh.clear_face_descriptors();
    if v <= 1.999999 {
        let max_id2d = tris.iter().map(|t| t.index().nr1()).max().unwrap_or(-1);
        for i in 1..=max_id2d {
            mesh.add_face_descriptor(FaceRegion::new(i, 0, 0, 0));
        }
    } else {
        for i in min_id2d..min_id3d {
            mesh.add_face_descriptor(FaceRegion::new(i, 0, 0, 0));
        }
    }
    mesh.rebuild_surface_element_lists();
    for chunk in tetfacedata.chunks(9) {
        for j in 0..4 {
            let surf = surfindices[chunk[2 * j] as usize];
            if !surf.is_valid() {
                continue;
            }
            let fi = mesh.surface_elements()[surf.idx().expect("element")].index();
            let fd = mesh.face_descriptor_mut(fi).expect("face descriptor");
            if chunk[2 * j + 1] == 1 {
                fd.set_domain_out(chunk[8]);
            } else {
                fd.set_domain_in(chunk[8]);
            }
        }
    }
    for sd in &segmentdata {
        if (v <= 1.999999 && sd[2] > 0) || (v > 1.999999 && sd[2] > 0 && sd[2] < min_id2d) {
            for (a, b, f, t) in [(sd[0], sd[1], sd[3], sd[5]), (sd[1], sd[0], sd[4], sd[6])] {
                let mut seg = Segment::new(PointIndex::from_nr1(a), PointIndex::from_nr1(b));
                seg.set_index(EdgeRegionIndex::from_nr0(f - min_id2d));
                seg.epgeominfo_mut(0).gi.trignum = t;
                seg.epgeominfo_mut(1).gi.trignum = t;
                mesh.add_segment(seg);
            }
        }
    }
    mesh.calc_surfaces_of_node();
    mesh.reconstruct_edge_descriptors(None, None);
    Ok(())
}
