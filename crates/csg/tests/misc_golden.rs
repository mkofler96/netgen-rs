//! Small leftovers compared with the C++ results
//! (`goldens/cpp/misc_golden.cpp`): `.vol.gz` files, the quadratic
//! polynomials, `LinearOptimize` and the spline tube.

use netgen_csg::spline3d::{Spline3d, SplineTube};
use netgen_csg::surface::{Surface, TangentPlane};
use netgen_gprim::{BoxSphere, Point2, Point3, Vec3};
use netgen_mesh::cpp_io::format_general;
use netgen_mesh::Mesh;
use netgen_meshing::linalg::{
    linear_optimize, DenseMatrix, LinearPolynomial2V, QuadraticPolynomial1V, QuadraticPolynomial2V,
};

fn data(f: &str) -> String {
    format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR"))
}

fn g(v: f64) -> String {
    format_general(v, 17, false) + " "
}

fn check(failures: &mut Vec<String>, file: &str, got: &str) {
    let expected = std::fs::read_to_string(data(&format!("misc/{file}"))).expect("golden");
    if expected != got {
        failures.push(format!("{file}:\n  cpp  {expected}\n  rust {got}"));
    }
}

#[test]
fn misc_matches_cpp() {
    let mut failures = Vec::new();

    // .vol.gz written by upstream reads like the plain file, and our
    // compressed files read back
    let plain = Mesh::load_vol(format!("{}/../meshing/tests/data/fieldlines/cube.vol", env!("CARGO_MANIFEST_DIR")))
        .expect("plain");
    let gz = Mesh::load_vol(data("misc/cube.vol.gz")).expect("gz");
    if plain.to_vol_string() != gz.to_vol_string() {
        failures.push("cube.vol.gz differs from cube.vol".into());
    }
    let dir = std::env::temp_dir().join(format!("netgen-rs-misc-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("temp dir");
    plain.save_vol(dir.join("again.vol.gz")).expect("save gz");
    plain.save_vol(dir.join("noext")).expect("save without extension");
    for f in ["again.vol.gz", "noext.vol.gz"] {
        let m = Mesh::load_vol(dir.join(f)).expect("reload");
        if m.to_vol_string() != plain.to_vol_string() {
            failures.push(format!("{f} does not read back"));
        }
    }
    let _ = std::fs::remove_dir_all(&dir);

    let mut pol = String::new();
    for c in [
        [1.0, -2.0, 0.5, -1.0, 0.3, -2.0],
        [0.2, 1.0, 1.0, 0.5, -0.7, 0.25],
        [-1.0, 0.4, -0.3, -2.0, 0.1, -0.5],
        [0.0, 3.0, -1.0, -1.0, 0.0, 1.0],
    ] {
        let q = QuadraticPolynomial2V::new(c[0], c[1], c[2], c[3], c[4], c[5]);
        pol += &g(q.value(0.3, 0.6));
        pol += &g(q.max_unit_square());
        pol += &g(q.max_unit_triangle());
        let mut s = QuadraticPolynomial2V::default();
        s.square(&LinearPolynomial2V::new(c[0], c[1], c[2]));
        s.add(0.5, &q);
        pol += &g(s.value(0.7, 0.1));
        pol += &g(s.max_unit_square());
        pol += &g(s.max_unit_triangle());
        let q1 = QuadraticPolynomial1V::new(c[0], c[1], c[3]);
        pol += &g(q1.value(0.4));
        pol += &g(q1.max_unit_interval());
        pol += "\n";
    }
    check(&mut failures, "polynomial.txt", &pol);

    let mut lo = String::new();
    let av =
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [-1.0, -1.0, -1.0]];
    let b = [1.0, 1.0, 1.0, 0.2, 0.3, -0.5];
    let mut a = DenseMatrix::new(6, 3);
    for i in 0..6 {
        for j in 0..3 {
            *a.at_mut(i, j) = av[i][j];
        }
    }
    for c in [[1.0, 1.0, 1.0], [-1.0, 2.0, 0.5], [0.0, -1.0, 0.0], [0.3, 0.2, -1.0]] {
        let mut x = [0.0; 3];
        linear_optimize(&a, &b, &c, &mut x);
        for v in x {
            lo += &g(v);
        }
        lo += "\n";
    }
    check(&mut failures, "linopt.txt", &lo);

    let mut curve = Spline3d::new();
    curve.add_segment(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.2), Point3::new(0.0, 1.0, 0.4));
    curve.add_segment(Point3::new(0.0, 1.0, 0.4), Point3::new(-1.0, 1.0, 0.2), Point3::new(-1.0, 0.0, 0.0));
    curve.add_segment(Point3::new(-1.0, 0.0, 0.0), Point3::new(-1.0, -1.0, -0.1), Point3::new(0.0, -1.0, 0.0));
    curve.add_segment(Point3::new(0.0, -1.0, 0.0), Point3::new(1.0, -1.0, 0.1), Point3::new(1.0, 0.0, 0.0));
    let tube = SplineTube::new(curve.clone(), 0.3);
    let mut st = String::new();
    for p in [
        Point3::new(1.2, 0.1, 0.05),
        Point3::new(-0.4, 0.95, 0.5),
        Point3::new(0.1, -1.3, 0.2),
        Point3::new(0.7, 0.7, -0.1),
    ] {
        let mut q = p;
        let t = curve.project_to_spline(&mut q);
        st += &g(t);
        for k in 0..3 {
            st += &g(q[k]);
        }
        let e = curve.evaluate(t + 0.3);
        let tg = curve.evaluate_tangent(t + 0.3);
        for k in 0..3 {
            st += &g(e[k]);
        }
        for k in 0..3 {
            st += &g(tg[k]);
        }
        st += &g(tube.calc_function_value(&p));
        let gr = tube.calc_gradient(&p);
        for k in 0..3 {
            st += &g(gr[k]);
        }
        let mut pp = p;
        tube.project(&mut pp);
        for k in 0..3 {
            st += &g(pp[k]);
        }
        let d = Vec3::new(0.05, 0.05, 0.05);
        st += &format!("{} \n", tube.box_in_solid(&BoxSphere::from_corners(p - d, p + d)) as i32);
    }
    let sp = tube.surface_point();
    for k in 0..3 {
        st += &g(sp[k]);
    }
    st += "\n";
    let (mut a, mut b) = (Point3::new(1.3, 0.0, 0.0), Point3::new(1.25, 0.15, 0.1));
    tube.project(&mut a);
    tube.project(&mut b);
    let mut tp = TangentPlane::default();
    tube.define_tangential_plane(&mut tp, &a, &b);
    let (p2, zone) = tube.to_plane(&tp, &b, 0.1);
    st += &g(p2[0]);
    st += &g(p2[1]);
    st += &format!("{zone} ");
    let back = tube.from_plane(&tp, &Point2::new(0.5, -0.3), 0.1);
    for k in 0..3 {
        st += &g(back[k]);
    }
    st += "\n";
    check(&mut failures, "splinetube.txt", &st);

    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
