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
        if res != 0 || (name == "surface" && std::env::var_os("NG_SURFACE_ONLY").is_some()) {
            break;
        }
    }
    let volume: f64 = mesh.volume_elements().iter().map(|e| e.volume(mesh.points())).sum();
    println!("total {:.2?}; mesh volume {volume:.6}, exact {exact:.6}", total.elapsed());
    let file = format!("{out}.vol");
    std::fs::write(&file, vol::write(&mesh, vol::WRITER_VERSION))?;
    println!("wrote {file}");
    Ok(())
}
