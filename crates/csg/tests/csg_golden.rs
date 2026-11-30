//! CSG geometries parsed and meshed stage by stage, compared with the C++
//! results (`goldens/cpp/csg_golden.cpp`).

use netgen_csg::parser::load_geo;
use netgen_csg::specpoin::SpecialPointCalculation;
use netgen_mesh::cpp_io::format_general;

fn data(f: &str) -> String {
    format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR"))
}

const CASES: &[(&str, f64)] = &[
    ("cube", 0.3),
    ("sphere", 1e10),
    ("cylinder", 1e10),
    ("cone", 1e10),
    ("torus", 1e10),
    ("ellipsoid", 1e10),
    ("cubemcyl", 1e10),
    ("sphereincube", 1e10),
    ("cubemsphere", 1e10),
    ("twocubes", 1e10),
    ("boxcyl", 1e10),
    ("matrix", 1e10),
    ("lshape3d", 1e10),
    ("ortho", 1e10),
    ("period", 1e10),
    ("shaft", 1e10),
    ("cubeandspheres", 1e10),
    ("trafo", 1e10),
    ("ellipticcone", 1e10),
    ("ellipticcyl", 1e10),
    ("fichera", 1e10),
];

fn g(v: f64) -> String {
    format_general(v, 17, false)
}

fn specpoints_dump(name: &str) -> String {
    let src = std::fs::read_to_string(data(&format!("geo/{name}.geo"))).expect("read geo");
    let mut geom = load_geo(&src).expect("parse geo");
    let ideps = geom.id_eps();
    let mut spc = SpecialPointCalculation::new(&mut geom);
    spc.set_id_eps(ideps);
    let mut pts = spc.calc_special_points().expect("special points");
    let sps = spc.analyze_special_points(&mut pts);
    let mut os = String::new();
    for sp in &sps {
        os += &format!(
            "{} {} {}  v {} {} {}  l {} u {} s {} {} o {} {}\n",
            g(sp.p[0]),
            g(sp.p[1]),
            g(sp.p[2]),
            g(sp.v[0]),
            g(sp.v[1]),
            g(sp.v[2]),
            sp.layer,
            i32::from(sp.unconditional),
            sp.s1,
            sp.s2,
            sp.s1_orig,
            sp.s2_orig
        );
    }
    os
}

#[test]
fn special_points_match_cpp() {
    let mut failed = Vec::new();
    for (name, _) in CASES {
        let golden = std::fs::read_to_string(data(&format!("vol/{name}.specpoints.txt"))).expect("golden");
        let got = specpoints_dump(name);
        if got != golden {
            let gl: Vec<&str> = golden.lines().collect();
            let rl: Vec<&str> = got.lines().collect();
            let first = gl.iter().zip(&rl).position(|(a, b)| a != b).unwrap_or(gl.len().min(rl.len()));
            eprintln!(
                "{name}: {} vs {} lines, first diff at {first}:\n  cpp  {}\n  rust {}",
                gl.len(),
                rl.len(),
                gl.get(first).unwrap_or(&""),
                rl.get(first).unwrap_or(&"")
            );
            failed.push(*name);
        }
    }
    assert!(failed.is_empty(), "special points differ: {failed:?}");
}
