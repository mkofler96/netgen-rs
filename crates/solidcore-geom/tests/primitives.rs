//! Meshing solidcore primitives end to end: the mesh must be valid (closed
//! surface, positively oriented tets) and fill the solid's volume.

use std::collections::HashMap;

use netgen_mesh::{Mesh, PointIndex};
use netgen_meshing::params::MeshingParameters;
use netgen_solidcore::geometry_from_record;
use solidcore::primitive::api_primitives as api;
use solidcore::{Kernel, Vec3};

/// Meshes a primitive and checks the mesh; returns it.
fn mesh_primitive(make: impl Fn(&mut Kernel) -> solidcore::Brep, maxh: f64, exact_volume: f64) -> Mesh {
    let mut k = Kernel::default();
    let mut body = make(&mut k);
    let (rec, _) = solidcore_convert::brep::to_record(&mut k, &mut body).expect("record");
    let geo = geometry_from_record(&rec).expect("geometry");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh, ..MeshingParameters::default() };
    let res = geo.generate_mesh(&mut mesh, &mp);
    assert_eq!(res, 0, "volume meshing failed");
    assert!(!mesh.volume_elements().is_empty(), "no tets");

    // closed surface: every edge of the surface triangles used twice, in
    // opposite directions
    let mut edges: HashMap<(PointIndex, PointIndex), i32> = HashMap::new();
    for sel in mesh.surface_elements() {
        let n = sel.np();
        for j in 0..n {
            *edges.entry((sel[j], sel[(j + 1) % n])).or_insert(0) += 1;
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
    let rel = (volume - exact_volume).abs() / exact_volume;
    assert!(rel < 0.05, "mesh volume {volume} vs exact {exact_volume}");
    mesh
}

#[test]
fn box_meshes() {
    let mesh = mesh_primitive(|k| api::create_box(k, Vec3::new(0.0, 0.0, 0.0), 2.0, 1.0, 1.0).expect("box"), 0.4, 2.0);
    let vol: f64 = mesh.volume_elements().iter().map(|e| e.volume(mesh.points())).sum();
    assert!((vol - 2.0).abs() < 1e-9, "a box is meshed exactly: {vol}");
}

#[test]
fn cylinder_meshes() {
    let (r, h) = (1.0, 2.0);
    mesh_primitive(|k| api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), r, h).expect("cylinder"), 0.3, std::f64::consts::PI * r * r * h);
}

#[test]
fn sphere_meshes() {
    let r = 1.0;
    mesh_primitive(|k| api::create_sphere(k, Vec3::new(0.0, 0.0, 0.0), r).expect("sphere"), 0.3, 4.0 / 3.0 * std::f64::consts::PI * r * r * r);
}

#[test]
fn cone_meshes() {
    let (r0, r1, h) = (1.0, 0.5, 2.0);
    let v = std::f64::consts::PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    mesh_primitive(|k| api::create_cone(k, Vec3::new(0.0, 0.0, 0.0), r0, r1, h).expect("cone"), 0.3, v);
}

#[test]
fn torus_meshes() {
    let (big, small) = (2.0, 0.5);
    let v = 2.0 * std::f64::consts::PI * std::f64::consts::PI * big * small * small;
    mesh_primitive(|k| api::create_torus(k, Vec3::new(0.0, 0.0, 0.0), big, small).expect("torus"), 0.25, v);
}
