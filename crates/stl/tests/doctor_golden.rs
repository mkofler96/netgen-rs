//! The batch STL doctor functions (marking dirty, reverted and inconsistent
//! triangles, smoothing normals and points) compared with the C++ results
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

#[test]
fn doctor_matches_cpp() {
    let mut failures = Vec::new();
    for file in ["cube", "cylinder", "part1", "hinge"] {
        for (suffix, doctor) in [
            ("default", StlDoctorParameters::default()),
            ("strong", StlDoctorParameters { dirtytrigfact: 0.5, smoothangle: 10.0 }),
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
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
