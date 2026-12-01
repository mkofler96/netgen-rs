//! The batch STL doctor functions (marking dirty, reverted, inconsistent and
//! non-smooth triangles, smoothing normals, points and geometry, normals
//! from the geometry, inverting, orienting, deleting and destroying
//! triangles, statistics) compared with the C++ results
//! (`goldens/cpp/stldoctor_golden.cpp`).

use netgen_mesh::cpp_io::format_general;
use netgen_stl::doctor::StlDoctorParameters;
use netgen_stl::{StlGeometry, StlParameters};

fn data(f: &str) -> String {
    format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR"))
}

fn g(v: f64) -> String {
    format_general(v, 17, false)
}

fn marked(os: &mut String, what: &str, geo: &StlGeometry) {
    let m: Vec<i32> = (1..=geo.nt()).filter(|&i| geo.is_marked_trig(i)).collect();
    *os += &format!("{what} {}\n", m.len());
    for i in m {
        *os += &format!("{i} ");
    }
    *os += "\n";
}

fn run(file: &str, doctor: &StlDoctorParameters) -> String {
    let stlparam = StlParameters::default();
    let mut geo = StlGeometry::load(data(&format!("stl/{file}.stl")), false).expect("stl");
    let mut os = String::new();
    geo.mark_top_error_trigs();
    marked(&mut os, "toperror", &geo);
    geo.mark_dirty_trigs(&stlparam, doctor);
    marked(&mut os, "dirty", &geo);
    geo.smooth_dirty_trigs(&stlparam, doctor);
    marked(&mut os, "smoothed", &geo);
    os += "normals\n";
    for i in 1..=geo.nt() {
        let n = geo.triangle(i).normal();
        os += &format!("{} {} {}\n", g(n[0]), g(n[1]), g(n[2]));
    }
    geo.mark_reverted_trigs(&stlparam, doctor);
    marked(&mut os, "reverted", &geo);
    os += "badness\n";
    for i in 1..=geo.nt() {
        os += &format!("{}\n", g(geo.trig_badness(i)));
    }
    geo.geom_smooth_reverted_trigs(&stlparam, doctor);
    marked(&mut os, "geomsmoothed", &geo);
    os += "points\n";
    for i in 1..=geo.np() {
        let p = geo.point(i);
        os += &format!("{} {} {}\n", g(p[0]), g(p[1]), g(p[2]));
    }
    os
}

fn info(os: &mut String, geo: &StlGeometry) {
    *os += "info";
    for d in geo.stl_info() {
        *os += &format!(" {}", g(d));
    }
    *os += &format!("\nbodies {}\n", geo.n_bodies());
}

fn triangles(os: &mut String, geo: &StlGeometry) {
    *os += &format!("triangles {}\n", geo.nt());
    for i in 1..=geo.nt() {
        let t = geo.triangle(i);
        *os += &format!("{} {} {} nb", t.p(0), t.p(1), t.p(2));
        for j in 1..=geo.n_neighbour_trigs(i) {
            *os += &format!(" {}", geo.neighbour_trig(i, j));
        }
        let n = t.normal();
        *os += &format!(" n {} {} {}\n", g(n[0]), g(n[1]), g(n[2]));
    }
}

fn normals(os: &mut String, geo: &StlGeometry) {
    *os += "normals\n";
    for i in 1..=geo.nt() {
        let n = geo.triangle(i).normal();
        *os += &format!("{} {} {}\n", g(n[0]), g(n[1]), g(n[2]));
    }
}

fn points(os: &mut String, geo: &StlGeometry) {
    *os += "points\n";
    for i in 1..=geo.np() {
        let p = geo.point(i);
        *os += &format!("{} {} {}\n", g(p[0]), g(p[1]), g(p[2]));
    }
}

fn run2(file: &str) -> String {
    let stlparam = StlParameters::default();
    let doctor = StlDoctorParameters::default();
    let mut geo = StlGeometry::load(data(&format!("stl/{file}.stl")), false).expect("stl");
    let mut os = String::new();
    info(&mut os, &geo);
    geo.mark_non_smooth_normals(&stlparam);
    marked(&mut os, "nonsmooth", &geo);
    geo.smooth_normals(&stlparam, &doctor);
    normals(&mut os, &geo);
    geo.mark_non_smooth_normals(&stlparam);
    marked(&mut os, "nonsmooth", &geo);
    geo.calc_normals_from_geometry();
    normals(&mut os, &geo);
    geo.smooth_geometry();
    points(&mut os, &geo);
    geo.invert_trig(5);
    geo.orient_after_trig(1);
    triangles(&mut os, &geo);
    geo.delete_trig(3);
    info(&mut os, &geo);
    geo.destroy_dirty_trigs();
    info(&mut os, &geo);
    triangles(&mut os, &geo);
    os
}

#[test]
fn doctor_matches_cpp() {
    let mut failures = Vec::new();
    for file in ["cube", "cylinder", "part1", "hinge"] {
        for (suffix, doctor) in [
            ("default", StlDoctorParameters::default()),
            ("strong", StlDoctorParameters { dirtytrigfact: 0.5, smoothangle: 10.0, ..StlDoctorParameters::default() }),
        ] {
            let name = format!("{file}_{suffix}.doctor.txt");
            let expected = std::fs::read_to_string(data(&format!("doctor/{name}"))).expect("golden");
            let got = run(file, &doctor);
            if expected != got {
                let el: Vec<&str> = expected.lines().collect();
                let gl: Vec<&str> = got.lines().collect();
                let i = el.iter().zip(&gl).position(|(a, b)| a != b).unwrap_or(el.len().min(gl.len()));
                failures.push(format!(
                    "{name}: first diff at line {}:\n  cpp  {}\n  rust {}",
                    i + 1,
                    el.get(i).unwrap_or(&"<eof>"),
                    gl.get(i).unwrap_or(&"<eof>")
                ));
            }
        }
    }
    for file in ["cube", "cylinder", "part1", "hinge"] {
        let name = format!("{file}.doctor2.txt");
        let expected = std::fs::read_to_string(data(&format!("doctor/{name}"))).expect("golden");
        let got = run2(file);
        if expected != got {
            let el: Vec<&str> = expected.lines().collect();
            let gl: Vec<&str> = got.lines().collect();
            let i = el.iter().zip(&gl).position(|(a, b)| a != b).unwrap_or(el.len().min(gl.len()));
            failures.push(format!(
                "{name}: first diff at line {}:\n  cpp  {}\n  rust {}",
                i + 1,
                el.get(i).unwrap_or(&"<eof>"),
                gl.get(i).unwrap_or(&"<eof>")
            ));
        }
    }
    for file in ["cube", "cylinder", "part1", "hinge"] {
        let mut geo = StlGeometry::load(data(&format!("stl/{file}.stl")), false).expect("stl");
        geo.build_edges(&StlParameters::default());
        for (ext, got) in [
            ("stl", geo.to_ascii_stl().into_bytes()),
            ("stlb", geo.to_binary_stl("Binary STL Geometry")),
            ("stle", geo.to_stle().into_bytes()),
            ("open.stle", {
                let mut open = StlGeometry::load(data(&format!("stl/{file}.stl")), false).expect("stl");
                open.build_edges(&StlParameters::default());
                open.delete_trig(1);
                open.build_edges(&StlParameters::default());
                open.to_stle().into_bytes()
            }),
        ] {
            let name = if ext.starts_with("open") { format!("{file}.{ext}") } else { format!("{file}.saved.{ext}") };
            let expected = std::fs::read(data(&format!("doctor/{name}"))).expect("golden");
            if expected != got {
                let i = expected.iter().zip(&got).position(|(a, b)| a != b).unwrap_or(expected.len().min(got.len()));
                failures.push(format!(
                    "{name}: {} vs {} bytes, first difference at byte {i}",
                    expected.len(),
                    got.len()
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
