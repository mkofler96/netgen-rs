//! Reads a STEP file as one geometry (like upstream's `LoadOCC_STEP`),
//! meshes it stage by stage with timings, and writes `<out>.vol`:
//!
//! ```text
//! cargo run --release -p netgen-solidcore --example mesh_step -- part.step [maxh] [out]
//! ```

use std::time::Instant;

use netgen_mesh::{vol, Mesh};
use netgen_meshing::basegeom::{
    MESHCONST_ANALYSE, MESHCONST_MESHEDGES, MESHCONST_MESHSURFACE, MESHCONST_MESHVOLUME, MESHCONST_OPTSURFACE,
    MESHCONST_OPTVOLUME,
};
use netgen_meshing::params::MeshingParameters;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).ok_or("usage: mesh_step <file.step> [maxh] [out]")?;
    let maxh: f64 = args.get(2).map_or(Ok(1e10), |s| s.parse())?;
    let out =
        args.get(3).cloned().unwrap_or_else(|| path.trim_end_matches(".step").trim_end_matches(".stp").to_owned());
    // NG_FROM_VOL: volume meshing only, from a saved surface mesh
    if let Some(vol_path) = std::env::var_os("NG_FROM_VOL") {
        let mut mesh = vol::read(&std::fs::read_to_string(vol_path)?)?;
        let mp = MeshingParameters { maxh, ..MeshingParameters::default() };
        if std::env::var_os("NG_CHECK_OVERLAP").is_some() {
            let t = Instant::now();
            netgen_meshing::meshfunc::check_overlapping_boundary(&mut mesh);
            let bad: Vec<_> = mesh.surface_elements().iter().filter(|el| el.flags.badel).collect();
            let mut faces: Vec<usize> = bad.iter().map(|el| el.index().nr1() as usize).collect();
            faces.sort_unstable();
            faces.dedup();
            println!("overlap check {:.2?}: {} triangles meet others, on faces {faces:?}", t.elapsed(), bad.len());
        }
        let t = Instant::now();
        let res = netgen_meshing::meshfunc::mesh_volume(&mp, &mut mesh);
        println!(
            "volume: {:.2?} ({res:?}): {} points, {} tets",
            t.elapsed(),
            mesh.points().len(),
            mesh.volume_elements().len()
        );
        let t = Instant::now();
        netgen_meshing::meshfunc::optimize_volume(&mp, &mut mesh);
        println!("optimize volume: {:.2?}: {} tets", t.elapsed(), mesh.volume_elements().len());
        print_quality(&mesh, &mp);
        if let Some(out) = args.get(3) {
            std::fs::write(format!("{out}.vol"), vol::write(&mesh, vol::WRITER_VERSION))?;
        }
        return Ok(());
    }
    let text = String::from_utf8_lossy(&std::fs::read(path)?).into_owned();

    let t = Instant::now();
    let (sg, failures) = netgen_solidcore::read_step_geometry(&text)?;
    println!(
        "read: {} solids, {} faces, {} edges, {} vertices in {:.2?}",
        sg.geometry.solids.len(),
        sg.geometry.faces.len(),
        sg.geometry.edges.len(),
        sg.geometry.vertices.len(),
        t.elapsed()
    );
    for f in &failures {
        eprintln!("{f}");
    }
    // the exact volume heals the whole B-rep first: slow on big models
    let exact: f64 = if std::env::var_os("NG_EXACT_VOLUME").is_some() {
        sg.records
            .iter()
            .filter_map(|r| {
                solidcore_ops::body::Body::from_record(r, false).ok().and_then(|(b, _)| b.volume(1e-6).ok())
            })
            .sum()
    } else {
        f64::NAN
    };

    let mp = MeshingParameters { maxh, ..MeshingParameters::default() };
    let mut mesh = Mesh::new();
    let total = Instant::now();
    let stages = [
        ("analyse", MESHCONST_ANALYSE, MESHCONST_ANALYSE),
        ("edges", MESHCONST_MESHEDGES, MESHCONST_MESHEDGES),
        ("surface", MESHCONST_MESHSURFACE, MESHCONST_OPTSURFACE),
        ("volume", MESHCONST_MESHVOLUME, MESHCONST_MESHVOLUME),
        ("optimize volume", MESHCONST_OPTVOLUME, MESHCONST_OPTVOLUME),
    ];
    for (name, start, end) in stages {
        let t = Instant::now();
        // NG_NO_OPTSURFACE: the surface as meshed, without its optimization
        let end = if end == MESHCONST_OPTSURFACE && std::env::var_os("NG_NO_OPTSURFACE").is_some() {
            MESHCONST_MESHSURFACE
        } else {
            end
        };
        let mps = MeshingParameters { perfstepsstart: start, perfstepsend: end, ..mp.clone() };
        let res = sg.generate_mesh(&mut mesh, &mps);
        println!(
            "{name}: {:.2?} (result {res}): {} points, {} segments, {} triangles, {} tets",
            t.elapsed(),
            mesh.points().len(),
            mesh.segments().len(),
            mesh.surface_elements().len(),
            mesh.volume_elements().len()
        );
        if name == "surface" && std::env::var_os("NG_CHORD").is_some() {
            print_chord_volume(&mesh, &sg.geometry.faces);
        }
        if res != 0 || (name == "surface" && std::env::var_os("NG_SURFACE_ONLY").is_some()) {
            break;
        }
    }
    print_quality(&mesh, &mp);
    let volume: f64 = mesh.volume_elements().iter().map(|e| e.volume(mesh.points())).sum();
    println!("total {:.2?}; mesh volume {volume:.6}, exact {exact:.6}", total.elapsed());
    let file = format!("{out}.vol");
    std::fs::write(&file, vol::write(&mesh, vol::WRITER_VERSION))?;
    println!("wrote {file}");
    Ok(())
}

/// The volume the surface mesh encloses, and the same corrected for the
/// chords: each triangle's centroid projected to its face, the gap along
/// the outer normal times the area times 3/4 (the mean of a quadratic
/// that vanishes at the corners against its value at the centroid).
fn print_chord_volume(mesh: &Mesh, faces: &[Box<dyn netgen_meshing::basegeom::GeometryFace>]) {
    let pts = mesh.points();
    let (mut vol, mut corr) = (0.0, 0.0);
    for el in mesh.surface_elements() {
        let p: Vec<_> = (0..3).map(|k| *pts[el[k].idx().unwrap()].point()).collect();
        let face = &faces[el.index().nr0() as usize];
        // the elements' normals point to the face's outer domain
        let flip = if face.domin() == 0 { -1.0 } else { 1.0 };
        let n = (p[1] - p[0]).cross(&(p[2] - p[0])) * flip;
        vol += (p[0] - netgen_gprim::Point3::new(0.0, 0.0, 0.0)) * n / 6.0;
        let c = netgen_gprim::point::center3(&p[0], &p[1], &p[2]);
        let g = el.geominfo();
        let mut gi = netgen_mesh::PointGeomInfo {
            trignum: g[0].trignum,
            u: (g[0].u + g[1].u + g[2].u) / 3.0,
            v: (g[0].v + g[1].v + g[2].v) / 3.0,
        };
        let mut q = c;
        if !face.project_point_gi(&mut q, &mut gi) {
            continue;
        }
        corr += 0.75 * ((q - c) * n) / 2.0;
    }
    // the orientation: enclosed volume positive
    let s = vol.signum();
    println!("surface encloses {:.1}, corrected for chords {:.1}", vol * s, (vol + corr) * s);
}

/// Tet quality: counts of tets by smallest dihedral angle, mean badness.
fn print_quality(mesh: &Mesh, mp: &MeshingParameters) {
    let pts = mesh.points();
    let (mut n5, mut n10, mut n20, mut nt, mut bad, mut worst) = (0, 0, 0, 0usize, 0.0, 0.0f64);
    let mut min_dih = 180.0f64;
    let mut on_surface = [0usize; 5];
    let mut inverted = 0usize;
    for el in mesh.volume_elements() {
        if el.np() != 4 {
            continue;
        }
        let p: Vec<_> = (0..4).map(|k| *pts[el[k].idx().unwrap()].point()).collect();
        let mut dmin = 180.0f64;
        for i in 0..4 {
            for j in i + 1..4 {
                let (k, l) = match (i, j) {
                    (0, 1) => (2, 3),
                    (0, 2) => (1, 3),
                    (0, 3) => (1, 2),
                    (1, 2) => (0, 3),
                    (1, 3) => (0, 2),
                    _ => (0, 1),
                };
                let e = p[j] - p[i];
                let n1 = e.cross(&(p[k] - p[i]));
                let n2 = e.cross(&(p[l] - p[i]));
                let c = (n1 * n2) / (n1.length() * n2.length());
                dmin = dmin.min(c.clamp(-1.0, 1.0).acos().to_degrees());
            }
        }
        min_dih = min_dih.min(dmin);
        if el.volume(pts) <= 0.0 {
            inverted += 1;
        }
        if dmin < 10.0 {
            let surf = (0..4).filter(|&k| pts[el[k].idx().unwrap()].typ() != netgen_mesh::PointType::Inner).count();
            on_surface[surf] += 1;
        }
        n5 += usize::from(dmin < 5.0);
        n10 += usize::from(dmin < 10.0);
        n20 += usize::from(dmin < 20.0);
        nt += 1;
        let b = netgen_meshing::meshtool::calc_bad(pts, el, 0.0, mp);
        bad += b;
        worst = worst.max(b);
    }
    println!(
        "quality: {nt} tets, min dihedral {min_dih:.2} deg, under 5 deg {n5}, under 10 {n10}, under 20 {n20}, mean badness {:.4}, worst {worst:.1}",
        bad / nt.max(1) as f64
    );
    println!("tets under 10 deg by number of surface points: {on_surface:?}; {inverted} inverted or flat");
    let mut tri = [0usize; 4];
    let mut edge_pts = [0usize; 4];
    let mut edge_pts30 = [0usize; 4];
    let mut amin = 180.0f64;
    for sel in mesh.surface_elements() {
        if sel.np() != 3 {
            continue;
        }
        let p: Vec<_> = (0..3).map(|k| *pts[sel[k].idx().unwrap()].point()).collect();
        let mut m = 180.0f64;
        for i in 0..3 {
            let (u, v) = (p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]);
            m = m.min(((u * v) / (u.length() * v.length())).clamp(-1.0, 1.0).acos().to_degrees());
        }
        amin = amin.min(m);
        tri[0] += 1;
        if m < 30.0 {
            let on_edges = (0..3)
                .filter(|&k| {
                    matches!(
                        pts[sel[k].idx().unwrap()].typ(),
                        netgen_mesh::PointType::Edge | netgen_mesh::PointType::Fixed
                    )
                })
                .count();
            edge_pts[on_edges] += 1;
            if m >= 10.0 {
                edge_pts30[on_edges] += 1;
            }
        }
        tri[1] += usize::from(m < 10.0);
        tri[2] += usize::from(m < 20.0);
        tri[3] += usize::from(m < 30.0);
    }
    println!(
        "surface: {} triangles, min angle {amin:.2} deg, under 10 deg {}, under 20 {}, under 30 {}",
        tri[0], tri[1], tri[2], tri[3]
    );
    let edge_pts10: Vec<usize> = (0..4).map(|k| edge_pts[k] - edge_pts30[k]).collect();
    println!(
        "surface triangles by number of corners on edges: under 10 deg {edge_pts10:?}, 10 to 30 deg {edge_pts30:?}"
    );
    let mut types = [0usize; 5];
    for p in pts.iter() {
        types[p.typ() as usize] += 1;
    }
    let on_segments: std::collections::HashSet<usize> =
        mesh.segments().iter().flat_map(|s| [s[0].idx().unwrap(), s[1].idx().unwrap()]).collect();
    println!("point types (fixed, edge, surface, inner): {:?}; {} points on segments", &types[1..], on_segments.len());
}
