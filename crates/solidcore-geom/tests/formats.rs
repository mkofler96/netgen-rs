//! OpenCascade BREP and IGES files: solidcore primitives written as BREP
//! and read back, hand-written files in OpenCascade's syntax read, each
//! meshed and its volume checked; malformed files refused.

use std::collections::HashMap;
use std::f64::consts::PI;

use netgen_mesh::{Mesh, PointIndex};
use netgen_meshing::params::MeshingParameters;
use netgen_solidcore::{read_brep_geometry, read_iges_geometry, SolidGeometry};
use solidcore::primitive::api_primitives as api;
use solidcore::{Kernel, Vec3};

fn record(make: impl Fn(&mut Kernel) -> solidcore::Brep) -> solidcore_record::brep::Brep {
    let mut k = Kernel::default();
    let mut body = make(&mut k);
    solidcore_convert::brep::to_record(&mut k, &mut body).expect("record").0
}

/// Meshes the geometry; checks a closed, positively oriented mesh whose
/// volume is `exact` within `tol` (relative).
fn check_mesh(sg: &SolidGeometry, maxh: f64, exact: f64, tol: f64) {
    assert!(!sg.geometry.solids.is_empty(), "no solid");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh, ..MeshingParameters::default() };
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0, "meshing failed");
    assert!(!mesh.volume_elements().is_empty(), "no tets");
    let mut edges: HashMap<(PointIndex, PointIndex), i32> = HashMap::new();
    for sel in mesh.surface_elements() {
        let n = sel.np();
        // the elements follow their face's normal; outward where the solid
        // is behind it
        let outward = mesh.face_descriptor(sel.index()).is_some_and(|fd| fd.domain_in() > 0);
        for j in 0..n {
            let (a, b) = (sel[j], sel[(j + 1) % n]);
            *edges.entry(if outward { (a, b) } else { (b, a) }).or_insert(0) += 1;
        }
    }
    for (&(a, b), &c) in &edges {
        assert_eq!(c, 1, "surface edge {a:?}-{b:?} used {c} times in one direction");
        assert_eq!(edges.get(&(b, a)), Some(&1), "surface edge {a:?}-{b:?} not closed");
    }
    let mut volume = 0.0;
    for el in mesh.volume_elements() {
        let v = el.volume(mesh.points());
        assert!(v > 0.0, "tet with volume {v}");
        volume += v;
    }
    let rel = (volume - exact).abs() / exact;
    assert!(rel < tol, "mesh volume {volume} vs exact {exact}");
}

fn round_trip(make: impl Fn(&mut Kernel) -> solidcore::Brep, maxh: f64, exact: f64) -> String {
    let sg = SolidGeometry::from_records(vec![record(make)]).expect("geometry");
    let text = sg.to_brep().expect("BREP");
    let (back, notes) = read_brep_geometry(&text).unwrap_or_else(|e| panic!("{e}\n{text}"));
    assert!(notes.is_empty(), "{notes:?}");
    assert_eq!(back.records.len(), 1);
    assert_eq!(back.geometry.faces.len(), sg.geometry.faces.len(), "faces");
    check_mesh(&back, maxh, exact, 0.05);
    // and once more: the file written from what was read reads the same
    let again = back.to_brep().expect("BREP");
    let (third, _) = read_brep_geometry(&again).expect("read again");
    assert_eq!(third.geometry.faces.len(), sg.geometry.faces.len());
    text
}

#[test]
fn brep_round_trip_box() {
    let text = round_trip(|k| api::create_box(k, Vec3::new(0.0, 0.0, 0.0), 2.0, 1.0, 1.0).expect("box"), 0.4, 2.0);
    assert!(text.starts_with("CASCADE Topology V1, (c) Matra-Datavision\n"));
    assert!(text.contains("\nTShapes "));
}

#[test]
fn brep_round_trip_cylinder() {
    let (r, h) = (1.0, 2.0);
    round_trip(|k| api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), r, h).expect("cylinder"), 0.3, PI * r * r * h);
}

#[test]
fn brep_round_trip_sphere() {
    let r = 1.0;
    round_trip(
        |k| api::create_sphere(k, Vec3::new(0.0, 0.0, 0.0), r).expect("sphere"),
        0.3,
        4.0 / 3.0 * PI * r * r * r,
    );
}

#[test]
fn brep_round_trip_cone() {
    let (r0, r1, h) = (1.0, 0.5, 2.0);
    let v = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    round_trip(|k| api::create_cone(k, Vec3::new(0.0, 0.0, 0.0), r0, r1, h).expect("cone"), 0.3, v);
}

#[test]
fn brep_round_trip_torus() {
    let (big, small) = (2.0, 0.5);
    let v = 2.0 * PI * PI * big * small * small;
    round_trip(|k| api::create_torus(k, Vec3::new(0.0, 0.0, 0.0), big, small).expect("torus"), 0.25, v);
}

#[test]
fn brep_round_trip_two_solids() {
    let a = record(|k| api::create_box(k, Vec3::new(0.0, 0.0, 0.0), 1.0, 1.0, 1.0).expect("box"));
    let b = record(|k| api::create_box(k, Vec3::new(3.0, 0.0, 0.0), 1.0, 1.0, 1.0).expect("box"));
    let sg = SolidGeometry::from_records(vec![a, b]).expect("geometry");
    let text = sg.to_brep().expect("BREP");
    assert!(text.contains("\nCo\n"), "a compound of the solids");
    let (back, _) = read_brep_geometry(&text).expect("read");
    assert_eq!(back.geometry.solids.len(), 2);
    check_mesh(&back, 0.4, 2.0, 1e-9);
}

fn data(name: &str) -> String {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

#[test]
fn occ_brep_cube() {
    let (sg, notes) = read_brep_geometry(&data("cube.brep")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    assert_eq!(sg.geometry.faces.len(), 6);
    assert_eq!(sg.geometry.edges.len(), 12);
    assert_eq!(sg.geometry.vertices.len(), 8);
    check_mesh(&sg, 0.3, 1.0, 1e-9);
    // the loader reads the same
    let path = format!("{}/tests/data/cube.brep", env!("CARGO_MANIFEST_DIR"));
    assert_eq!(netgen_solidcore::load_brep(path).expect("load").geometry.faces.len(), 6);
}

#[test]
fn occ_brep_cylinder() {
    let (sg, notes) = read_brep_geometry(&data("cylinder.brep")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    assert_eq!(sg.geometry.faces.len(), 3);
    check_mesh(&sg, 0.3, PI * 2.0, 0.05);
}

#[test]
fn occ_brep_cone() {
    let (sg, notes) = read_brep_geometry(&data("cone.brep")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    let (r0, r1, h) = (1.0, 0.5, 2.0);
    check_mesh(&sg, 0.3, PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1), 0.05);
}

#[test]
fn occ_brep_sphere() {
    let (sg, notes) = read_brep_geometry(&data("sphere.brep")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    assert_eq!(sg.geometry.faces.len(), 1);
    check_mesh(&sg, 0.3, 4.0 / 3.0 * PI, 0.05);
}

#[test]
fn occ_brep_placed_cube() {
    // the cube placed by a location: a rotation about z and a move
    let (sg, _) = read_brep_geometry(&data("cube_placed.brep")).expect("read");
    check_mesh(&sg, 0.3, 1.0, 1e-9);
    let zmin = sg.geometry.vertices.iter().map(|v| v.point()[2]).fold(f64::INFINITY, f64::min);
    assert!((zmin - 5.0).abs() < 1e-9, "{zmin}");
}

#[test]
fn occ_brep_free_faces_are_sewn() {
    let (sg, _) = read_brep_geometry(&data("cube_faces.brep")).expect("read");
    check_mesh(&sg, 0.3, 1.0, 1e-9);
}

#[test]
fn iges_msbo_cube() {
    let (sg, notes) = read_iges_geometry(&data("cube.igs")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    assert_eq!(sg.geometry.faces.len(), 6);
    check_mesh(&sg, 0.3, 1.0, 1e-9);
    let path = format!("{}/tests/data/cube.igs", env!("CARGO_MANIFEST_DIR"));
    assert_eq!(netgen_solidcore::load_iges(path).expect("load").geometry.faces.len(), 6);
}

#[test]
fn iges_colours_and_units() {
    let (sg, _) = read_iges_geometry(&data("cube.igs")).expect("read");
    for f in &sg.geometry.faces {
        let c = f.properties().col.expect("colour");
        assert!((c[0] - 0.8).abs() < 1e-12 && (c[1] - 0.4).abs() < 1e-12 && (c[2] - 0.2).abs() < 1e-12, "{c:?}");
    }
    // the same cube in inches is 25.4 mm wide
    let inches = data("cube.igs").replacen("2,2HMM", "1,2HIN", 1);
    let (sg, _) = read_iges_geometry(&inches).expect("read");
    let xmax = sg.geometry.vertices.iter().map(|v| v.point()[0]).fold(f64::NEG_INFINITY, f64::max);
    assert!((xmax - 25.4).abs() < 1e-9, "{xmax}");
}

#[test]
fn iges_trimmed_cylinder_is_sewn() {
    // a tabulated cylinder trimmed by a composite of an arc, lines and a
    // rational B-spline circle, and two planes
    let (sg, notes) = read_iges_geometry(&data("cylinder_trimmed.igs")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    check_mesh(&sg, 0.3, PI * 2.0, 0.05);
}

#[test]
fn iges_trimmed_cube_is_sewn() {
    let (sg, _) = read_iges_geometry(&data("cube_trimmed.igs")).expect("read");
    check_mesh(&sg, 0.3, 1.0, 1e-9);
}

#[test]
fn iges_cylinder() {
    let (sg, notes) = read_iges_geometry(&data("cylinder.igs")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    check_mesh(&sg, 0.3, PI * 2.0, 0.05);
}

#[test]
fn iges_sphere() {
    let (sg, notes) = read_iges_geometry(&data("sphere.igs")).expect("read");
    assert!(notes.is_empty(), "{notes:?}");
    check_mesh(&sg, 0.3, 4.0 / 3.0 * PI, 0.05);
}

#[test]
fn malformed_brep_is_refused() {
    let cube = data("cube.brep");
    for (what, text) in [
        ("empty", String::new()),
        ("no header", "Locations 0\n".to_string()),
        ("cut short", cube[..cube.len() / 2].to_string()),
        ("bad number", cube.replacen("1e-07", "1e-0x", 1)),
        ("bad version", cube.replacen("Topology V1", "Topology V9", 1)),
        ("bad reference", cube.replacen("+1 0", "+999 0", 1)),
        ("bad curve type", cube.replacen("Curves 12\n1 ", "Curves 12\n42 ", 1)),
    ] {
        assert!(read_brep_geometry(&text).is_err(), "{what} read");
    }
}

#[test]
fn malformed_iges_is_refused() {
    let cube = data("cube.igs");
    for (what, text) in [
        ("empty", String::new()),
        ("no sections", "hello\nworld\n".to_string()),
        ("cut short", cube.lines().take(cube.lines().count() / 2).collect::<Vec<_>>().join("\n")),
        ("no solid", cube.lines().filter(|l| !l.contains("186,")).collect::<Vec<_>>().join("\n")),
    ] {
        assert!(read_iges_geometry(&text).is_err(), "{what} read");
    }
}
