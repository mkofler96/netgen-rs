//! Meshing solidcore primitives end to end: the mesh must be valid (closed
//! surface, positively oriented tets) and fill the solid's volume.

use std::collections::HashMap;

use netgen_mesh::{Mesh, PointIndex};
use netgen_meshing::params::MeshingParameters;
use netgen_solidcore::geometry_from_record;
use solidcore::primitive::api_primitives as api;
use solidcore::{Kernel, Vec3};

/// Meshes a primitive and checks the mesh, its volume within `tol`
/// (relative); returns it.
fn mesh_primitive_tol(make: impl Fn(&mut Kernel) -> solidcore::Brep, maxh: f64, exact_volume: f64, tol: f64) -> Mesh {
    mesh_primitive_mp(make, &MeshingParameters { maxh, ..MeshingParameters::default() }, exact_volume, tol)
}

/// [`mesh_primitive_tol`] with the meshing parameters `mp`.
/// The smallest angle of the surface triangles, in degrees.
fn smallest_surface_angle(mesh: &Mesh) -> f64 {
    let mut amin = 180.0f64;
    for sel in mesh.surface_elements() {
        let p: Vec<_> = (0..3).map(|j| *mesh.points()[sel[j].idx().expect("point")].point()).collect();
        for i in 0..3 {
            let (u, v) = (p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]);
            amin = amin.min(((u * v) / (u.length() * v.length())).clamp(-1.0, 1.0).acos().to_degrees());
        }
    }
    amin
}

fn mesh_primitive_mp(
    make: impl Fn(&mut Kernel) -> solidcore::Brep,
    mp: &MeshingParameters,
    exact_volume: f64,
    tol: f64,
) -> Mesh {
    let mut k = Kernel::default();
    let mut body = make(&mut k);
    let (rec, _) = solidcore_convert::brep::to_record(&mut k, &mut body).expect("record");
    let geo = geometry_from_record(&rec).expect("geometry");
    let mut mesh = Mesh::new();
    let mp = mp.clone();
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
    assert!(rel < tol, "mesh volume {volume} vs exact {exact_volume}");
    mesh
}

/// [`mesh_primitive_tol`] within 5 percent.
fn mesh_primitive(make: impl Fn(&mut Kernel) -> solidcore::Brep, maxh: f64, exact_volume: f64) -> Mesh {
    mesh_primitive_tol(make, maxh, exact_volume, 0.05)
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
    mesh_primitive(
        |k| api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), r, h).expect("cylinder"),
        0.3,
        std::f64::consts::PI * r * r * h,
    );
}

#[test]
fn sphere_meshes() {
    let r = 1.0;
    mesh_primitive(
        |k| api::create_sphere(k, Vec3::new(0.0, 0.0, 0.0), r).expect("sphere"),
        0.3,
        4.0 / 3.0 * std::f64::consts::PI * r * r * r,
    );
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

/// Every face carries a triangulation in its parameters for the mesh-size
/// analysis, and its corners lie on the face.
#[test]
fn faces_have_parameter_triangulations() {
    let makers: [fn(&mut Kernel) -> solidcore::Brep; 4] = [
        |k| api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), 1.0, 2.0).expect("cylinder"),
        |k| api::create_sphere(k, Vec3::new(0.0, 0.0, 0.0), 1.0).expect("sphere"),
        |k| api::create_cone(k, Vec3::new(0.0, 0.0, 0.0), 1.0, 0.5, 2.0).expect("cone"),
        |k| api::create_torus(k, Vec3::new(0.0, 0.0, 0.0), 2.0, 0.5).expect("torus"),
    ];
    for make in makers {
        let mut k = Kernel::default();
        let mut body = make(&mut k);
        let (rec, _) = solidcore_convert::brep::to_record(&mut k, &mut body).expect("record");
        let geo = geometry_from_record(&rec).expect("geometry");
        for (fi, face) in geo.faces.iter().enumerate() {
            let tri = face.uv_triangulation().unwrap_or_else(|| panic!("face {fi} without triangulation"));
            assert!(!tri.trigs.is_empty(), "face {fi}: no triangles");
            let mut bb = face.bounding_box();
            // the face's box is sampled, so allow a little slack
            bb.increase(0.05 * bb.diam());
            for uv in &tri.uv {
                let p = face.point(&netgen_mesh::PointGeomInfo { trignum: 0, u: uv[0], v: uv[1] });
                assert!(bb.contains(&p), "face {fi}: node {uv:?} at {p:?} off the face");
            }
            // a triangle spans a small part of the face: no seam-crossing
            // triangle running round the whole parameter range
            for t in &tri.trigs {
                let ps: Vec<_> = t
                    .iter()
                    .map(|&i| face.point(&netgen_mesh::PointGeomInfo { trignum: 0, u: tri.uv[i][0], v: tri.uv[i][1] }))
                    .collect();
                let side = (ps[0] - ps[1]).length().max((ps[1] - ps[2]).length()).max((ps[2] - ps[0]).length());
                assert!(side < 2.0, "face {fi}: triangle with side {side}");
            }
        }
    }
}

/// The faces' and edges' curvature limits the mesh size far below a coarse
/// `maxh`: 1 / (curvaturesafety * kappa) on a unit sphere.
#[test]
fn curvature_refines_coarse_mesh() {
    // h = 0.5 on a unit sphere: 112 flat triangles, about 10 percent short
    let mesh = mesh_primitive_tol(
        |k| api::create_sphere(k, Vec3::new(0.0, 0.0, 0.0), 1.0).expect("sphere"),
        10.0,
        4.0 / 3.0 * std::f64::consts::PI,
        0.15,
    );
    let mp = MeshingParameters::default();
    let target = 1.0 / mp.curvaturesafety;
    let mut longest = 0.0f64;
    for sel in mesh.surface_elements() {
        for j in 0..3 {
            let a = *mesh.points()[sel[j].idx().expect("point")].point();
            let b = *mesh.points()[sel[(j + 1) % 3].idx().expect("point")].point();
            longest = longest.max((a - b).length());
        }
    }
    assert!(longest < 2.0 * target, "longest surface edge {longest}, size from curvature {target}");
    assert!(mesh.surface_elements().len() > 50, "only {} surface triangles", mesh.surface_elements().len());
}

/// Modern mode (frontal-Delaunay faces, boundary recovery, worst-tet
/// optimization) meshes every primitive validly, with the same volume.
#[test]
fn primitives_mesh_in_modern_mode() {
    let o = Vec3::new(0.0, 0.0, 0.0);
    let pi = std::f64::consts::PI;
    let mp = |maxh: f64| MeshingParameters { maxh, modern: true, ..MeshingParameters::default() };
    let mesh = mesh_primitive_mp(|k| api::create_box(k, o, 2.0, 1.0, 1.0).expect("box"), &mp(0.4), 2.0, 1e-9);
    assert!(mesh.surface_elements().len() > 40);
    mesh_primitive_mp(|k| api::create_cylinder(k, o, 1.0, 2.0).expect("cylinder"), &mp(0.3), 2.0 * pi, 0.05);
    // the sphere's poles and the pointed cone's apex: fans of shapely
    // triangles, no point split off at the pole
    let mesh = mesh_primitive_mp(|k| api::create_sphere(k, o, 1.0).expect("sphere"), &mp(0.3), 4.0 / 3.0 * pi, 0.05);
    let a = smallest_surface_angle(&mesh);
    assert!(a > 15.0, "sphere: smallest surface angle {a}");
    let (r0, r1, h) = (1.0, 0.5, 2.0);
    let v = pi * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    mesh_primitive_mp(|k| api::create_cone(k, o, r0, r1, h).expect("cone"), &mp(0.3), v, 0.05);
    let mesh =
        mesh_primitive_mp(|k| api::create_cone(k, o, 1.0, 0.0, 2.0).expect("cone"), &mp(0.3), 2.0 * pi / 3.0, 0.05);
    let a = smallest_surface_angle(&mesh);
    assert!(a > 15.0, "pointed cone: smallest surface angle {a}");
    let (big, small) = (2.0, 0.5);
    mesh_primitive_mp(
        |k| api::create_torus(k, o, big, small).expect("torus"),
        &mp(0.25),
        2.0 * pi * pi * big * small * small,
        0.05,
    );
}
