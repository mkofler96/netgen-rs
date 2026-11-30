//! Meshes every solid of a STEP file and writes `<out>-<n>.vol`:
//!
//! ```text
//! cargo run --release -p netgen-solidcore --example mesh_step -- part.step [maxh] [out]
//! ```

use netgen_mesh::{vol, Mesh};
use netgen_meshing::params::MeshingParameters;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).ok_or("usage: mesh_step <file.step> [maxh] [out]")?;
    let maxh: f64 = args.get(2).map_or(Ok(1e10), |s| s.parse())?;
    let out =
        args.get(3).cloned().unwrap_or_else(|| path.trim_end_matches(".step").trim_end_matches(".stp").to_owned());
    let text = String::from_utf8_lossy(&std::fs::read(path)?).into_owned();
    // the exact volumes, for comparison
    let ex = solidcore_record::step::p21::parse(&text).map_err(|e| format!("{e:?}"))?;
    let exact: Vec<Option<f64>> = solidcore_step::topology::read_solids(&ex)
        .solids
        .iter()
        .map(|s| solidcore_ops::body::Body::from_record(&s.brep, false).ok().and_then(|(b, _)| b.volume(1e-6).ok()))
        .collect();
    for (n, geo) in netgen_solidcore::read_step(&text)?.into_iter().enumerate() {
        let geo = match geo {
            Ok(g) => g,
            Err(e) => {
                eprintln!("solid {n}: {e}");
                continue;
            }
        };
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { maxh, ..MeshingParameters::default() };
        let t = std::time::Instant::now();
        let res = geo.generate_mesh(&mut mesh, &mp);
        let volume: f64 = mesh.volume_elements().iter().map(|e| e.volume(mesh.points())).sum();
        println!(
            "solid {n}: {} faces, {} points, {} triangles, {} tets, volume {volume:.6} (exact {:?}), result {res}, {:.2?}",
            geo.faces.len(),
            mesh.points().len(),
            mesh.surface_elements().len(),
            mesh.volume_elements().len(),
            exact.get(n).copied().flatten(),
            t.elapsed()
        );
        let file = format!("{out}-{n}.vol");
        std::fs::write(&file, vol::write(&mesh, vol::WRITER_VERSION))?;
        println!("wrote {file}");
    }
    Ok(())
}
