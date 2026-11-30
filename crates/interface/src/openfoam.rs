//! The OpenFOAM 1.5+ format (`writeOpenFOAM15x.cpp`): a case directory
//! with `constant/polyMesh/{points,faces,owner,neighbor,boundary}`,
//! the "compressed" variant naming all but `boundary` `*.gz` (without
//! compressing them, like upstream).

use std::collections::HashMap;
use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::ElementType;
use netgen_mesh::index::PointIndex;
use netgen_mesh::Mesh;

use crate::writeuser::bcprop;
use crate::{FormatError, WriteOptions};

const BANNER: &str = concat!(
    "/*--------------------------------*- C++ -*----------------------------------*\\\n",
    "| =========                 |                                                 |\n",
    "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n",
    "|  \\\\    /   O peration     | Version:  1.5                                   |\n",
    "|   \\\\  /    A nd           | Web:      http://www.OpenFOAM.org               |\n",
    "|    \\\\/     M anipulation  |                                                 |\n",
    "\\*---------------------------------------------------------------------------*/\n",
);
const DIVIDER_START: &str = "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n";
const DIVIDER_END: &str = "// ************************************************************************* //\n";
/// Upstream's `PACKAGE_VERSION` in the builds the goldens come from.
const PACKAGE_VERSION: &str = "6.2-dev";

fn header(o: &mut Ostream, class: &str, object: &str) {
    o.s(BANNER);
    o.s("FoamFile \n{ \n    version     2.0; \n    format      ascii; \n");
    o.s("    class       ").s(class).s("; \n");
    o.s("    note        \"Mesh generated and converted using NETGEN-").s(PACKAGE_VERSION).s("\"; \n");
    o.s("    location    \"constant\\polyMesh\"; \n");
    o.s("    object      ").s(object).s("; \n} \n");
    o.s(DIVIDER_START);
}

/// Upstream's "compressed" files are plain text named `*.gz`.
fn write_file(path: &Path, o: Ostream, compressed: bool) -> Result<(), FormatError> {
    let mut p = path.as_os_str().to_owned();
    if compressed {
        p.push(".gz");
    }
    std::fs::write(p, o.into_string())?;
    Ok(())
}

/// The normalized face key of the topology (sorted triangle, quad with
/// its smallest vertex first), as `MeshTopology` numbers faces.
fn face_key(mesh_face: &[PointIndex]) -> [PointIndex; 4] {
    if mesh_face.len() == 3 {
        let mut f = [mesh_face[0], mesh_face[1], mesh_face[2]];
        f.sort();
        [f[0], f[1], f[2], PointIndex::INVALID]
    } else {
        let mut f = [mesh_face[0], mesh_face[1], mesh_face[2], mesh_face[3]];
        let min2 = |a: PointIndex, b: PointIndex| if a < b { a } else { b };
        if min2(f[0], f[1]) > min2(f[3], f[2]) {
            f.swap(0, 3);
            f.swap(1, 2);
        }
        if min2(f[0], f[3]) > min2(f[1], f[2]) {
            f.swap(0, 1);
            f.swap(2, 3);
        }
        if f[1] > f[3] {
            f.swap(1, 3);
        }
        f
    }
}

fn write_openfoam(mesh: &Mesh, dir: &Path, compressed: bool) -> Result<(), FormatError> {
    // upstream compresses and renumbers the (const) mesh first
    let mut mesh = mesh.clone();
    mesh.compress();
    mesh.calc_surfaces_of_node();
    mesh.rebuild_surface_element_lists();
    let np = mesh.points().len();
    let nse = mesh.surface_elements().len();
    let ne = mesh.volume_elements().len();
    if np == 0 || ne == 0 || nse == 0 {
        return Ok(());
    }
    if mesh.curved.ishighorder {
        return Ok(());
    }
    let st = mesh.surface_elements()[nse / 2 - usize::from(nse / 2 > 0)].typ();
    let vt = mesh.volume_elements()[ne / 2 - usize::from(ne / 2 > 0)].typ();
    if (st != ElementType::Trig && st != ElementType::Quad) || vt == ElementType::Tet10 || vt == ElementType::Prism12 {
        return Ok(());
    }
    let mesh_dir = dir.join("constant").join("polyMesh");
    std::fs::create_dir_all(&mesh_dir)?;
    mesh.update_topology();
    let faces = mesh.topology_numbering().faces.clone();
    let face_nr: HashMap<[PointIndex; 4], usize> = faces.iter().enumerate().map(|(i, f)| (*f, i + 1)).collect();
    let mut face2surfel = vec![0usize; faces.len() + 1];
    for (sei, el) in mesh.surface_elements().iter().enumerate() {
        let f = face_nr[&face_key(&el.pnums()[..el.typ().nv()])];
        face2surfel[f] = sei + 1;
    }
    // BuildOwnerNeighbourLists
    let totfaces = faces.len();
    let mut owner_facelist = vec![0i32; totfaces.saturating_sub(nse)];
    let mut owner_celllist = vec![0i32; totfaces.saturating_sub(nse)];
    let mut neighbour_celllist = vec![0i32; totfaces.saturating_sub(nse)];
    let mut surfelem_bclist = vec![0i32; nse];
    let mut surfelem_lists = vec![[0i32; 2]; nse];
    let mut ownerfaces = vec![0usize; totfaces];
    let mut owner_ind = 1usize;
    let mut bc_ind = 1usize;
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        let elind = ei as i32 + 1;
        let locfaces: Vec<i32> = el
            .typ()
            .faces()
            .iter()
            .map(|lf| {
                let n = if lf[3] < 0 { 3 } else { 4 };
                let pts: Vec<PointIndex> = (0..n).map(|k| el[lf[k] as usize]).collect();
                let f = face_nr[&face_key(&pts)];
                let v = faces[f - 1];
                let mut classnr = 0;
                if v[0] > v[1] {
                    classnr += 1;
                }
                if v[1] > v[2] {
                    classnr += 1;
                }
                if v[2] > v[0] {
                    classnr += 1;
                }
                if classnr == 1 {
                    -(f as i32)
                } else {
                    f as i32
                }
            })
            .collect();
        for &lf in &locfaces {
            let absfacenr = lf.unsigned_abs() as usize;
            let owner_face = ownerfaces[absfacenr - 1];
            if owner_face != 0 {
                neighbour_celllist[owner_face - 1] = elind;
                let curr_owner = owner_celllist[owner_face - 1];
                let mut peek_loc = owner_face as i64 - 1;
                let mut new_loc = owner_face;
                // upstream reads owner_celllist[peek_loc-1] before testing peek_loc
                while peek_loc >= 1 && owner_celllist[(peek_loc - 1) as usize] == curr_owner {
                    let pl = peek_loc as usize;
                    if neighbour_celllist[pl - 1] != 0 && neighbour_celllist[new_loc - 1] < neighbour_celllist[pl - 1] {
                        neighbour_celllist.swap(new_loc - 1, pl - 1);
                        owner_facelist.swap(new_loc - 1, pl - 1);
                        new_loc = pl;
                    }
                    peek_loc -= 1;
                }
                let mut peek_loc = owner_face + 1;
                // upstream also reads entry owner_ind - 1, not yet written
                // (uninitialized memory, never a cell number in practice)
                while peek_loc < owner_ind && owner_celllist[peek_loc - 1] == curr_owner {
                    if neighbour_celllist[peek_loc - 1] != 0
                        && neighbour_celllist[new_loc - 1] > neighbour_celllist[peek_loc - 1]
                    {
                        neighbour_celllist.swap(new_loc - 1, peek_loc - 1);
                        owner_facelist.swap(new_loc - 1, peek_loc - 1);
                        new_loc = peek_loc;
                    }
                    peek_loc += 1;
                }
                continue;
            }
            let surfelem = face2surfel[absfacenr];
            if surfelem == 0 {
                owner_celllist[owner_ind - 1] = elind;
                owner_facelist[owner_ind - 1] = lf;
                ownerfaces[absfacenr - 1] = owner_ind;
                owner_ind += 1;
            } else {
                // faces between two domains come twice; upstream writes the
                // surplus past the end of its arrays, where it is lost
                if bc_ind <= nse {
                    let sel = &mesh.surface_elements()[surfelem - 1];
                    surfelem_bclist[bc_ind - 1] = bcprop(&mesh, sel.index());
                    surfelem_lists[bc_ind - 1] = [lf, elind];
                }
                bc_ind += 1;
            }
        }
    }
    owner_facelist.truncate(owner_ind - 1);
    owner_celllist.truncate(owner_ind - 1);
    neighbour_celllist.truncate(owner_ind - 1);
    quick_sort_pair(&mut surfelem_bclist, &mut surfelem_lists);

    let mut own = Ostream::default();
    header(&mut own, "labelList", "owner");
    own.s("\n\n").i((owner_celllist.len() + surfelem_lists.len()) as i64).s("\n(\n");
    for c in &owner_celllist {
        own.i(c - 1).s("\n");
    }
    for s in &surfelem_lists {
        own.i(s[1] - 1).s("\n");
    }
    own.s(")\n\n").s(DIVIDER_END);
    write_file(&mesh_dir.join("owner"), own, compressed)?;

    let mut nei = Ostream::default();
    header(&mut nei, "labelList", "neighbour");
    nei.s("\n\n").i(neighbour_celllist.len() as i64).s("\n(\n");
    for c in &neighbour_celllist {
        nei.i(c - 1).s("\n");
    }
    nei.s(")\n\n").s(DIVIDER_END);
    write_file(&mesh_dir.join("neighbor"), nei, compressed)?;

    let mut fo = Ostream::default();
    header(&mut fo, "faceList", "faces");
    fo.s("\n\n").i((owner_facelist.len() + surfelem_lists.len()) as i64).s("\n(\n");
    let face_line = |fo: &mut Ostream, oriented: i32| {
        let v = faces[oriented.unsigned_abs() as usize - 1];
        let mut pnts: Vec<i32> = v.iter().take_while(|p| p.is_valid()).map(|p| p.nr1()).collect();
        if oriented > 0 {
            if pnts.len() == 4 {
                pnts.swap(0, 1);
                pnts.swap(2, 3);
            } else if pnts.len() == 3 {
                pnts.swap(0, 2);
            }
        }
        fo.i(pnts.len() as i64).s("(");
        for (j, p) in pnts.iter().enumerate() {
            fo.i(p - 1);
            if j + 1 != pnts.len() {
                fo.s(" ");
            }
        }
        fo.s(")\n");
    };
    for &f in &owner_facelist {
        face_line(&mut fo, f);
    }
    for s in &surfelem_lists {
        face_line(&mut fo, s[0]);
    }
    fo.s(")\n\n").s(DIVIDER_END);
    write_file(&mesh_dir.join("faces"), fo, compressed)?;

    let mut po = Ostream::default();
    header(&mut po, "vectorField", "points");
    po.s("\n\n").i(np as i64).s("\n");
    po.precision(6);
    po.fixed();
    po.showpoint();
    po.s("(\n");
    for mp in mesh.points() {
        let p = mp.point();
        po.s("(").f(p[0]).s(" ").f(p[1]).s(" ").f(p[2]).s(")\n");
    }
    po.s(")\n\n").s(DIVIDER_END);
    write_file(&mesh_dir.join("points"), po, compressed)?;

    let mut bo = Ostream::default();
    header(&mut bo, "polyBoundaryMesh", "boundary");
    bo.s("\n");
    let mut bcarray: Vec<[i32; 3]> = vec![[surfelem_bclist[0], 1, 0]];
    for i in 2..=surfelem_bclist.len() {
        let last = bcarray.last_mut().unwrap_or_else(|| unreachable!());
        if surfelem_bclist[i - 1] == last[0] {
            last[1] += 1;
        } else {
            bcarray.push([surfelem_bclist[i - 1], 1, i as i32 - 1]);
        }
    }
    bo.i(bcarray.len() as i64).s("\n(\n");
    for b in &bcarray {
        let startface = owner_celllist.len() as i32 + b[2];
        bo.s("    patch").i(b[0]).s("\n    {\n        type            patch;\n        physicalType    patch;\n");
        bo.s("        nFaces          ").i(b[1]).s(";\n");
        bo.s("        startFace       ").i(startface).s(";\n    }\n");
    }
    bo.s(")\n\n").s(DIVIDER_END);
    // upstream never compresses the boundary file
    write_file(&mesh_dir.join("boundary"), bo, false)?;
    Ok(())
}

/// `QuickSortPair`
fn quick_sort_pair<T>(data: &mut [i32], index: &mut [T]) {
    fn rec<T>(data: &mut [i32], index: &mut [T], left: usize, right: usize) {
        let mut i = left as isize;
        let mut j = right as isize;
        let midval = data[(left + right) / 2];
        loop {
            while data[i as usize] < midval {
                i += 1;
            }
            while midval < data[j as usize] {
                j -= 1;
            }
            if i <= j {
                data.swap(i as usize, j as usize);
                index.swap(i as usize, j as usize);
                i += 1;
                j -= 1;
            }
            if i > j {
                break;
            }
        }
        if (left as isize) < j {
            rec(data, index, left, j as usize);
        }
        if i < right as isize {
            rec(data, index, i as usize, right);
        }
    }
    if data.len() > 1 {
        let n = data.len() - 1;
        rec(data, index, 0, n);
    }
}

/// `WriteOpenFOAM15xFormatUncompressed`: `path` is the case directory.
pub fn write_openfoam_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    write_openfoam(mesh, path, false)
}

/// `WriteOpenFOAM15xFormatCompressed`
pub fn write_openfoam_compressed(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    write_openfoam(mesh, path, true)
}
