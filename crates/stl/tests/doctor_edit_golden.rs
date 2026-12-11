//! The interactive STL doctor functions (selecting edges, lines and
//! clusters and setting their status, undo, external edges, vicinity,
//! moving points, the edge, edge data, AVL and marked triangle files)
//! compared with the C++ results (`goldens/cpp/stldoctor_edit_golden.cpp`).

use netgen_gprim::{Point3, Vec3};
use netgen_mesh::cpp_io::format_general;
use netgen_stl::doctor::StlDoctorParameters;
use netgen_stl::{StlGeometry, StlParameters};

fn data(f: &str) -> String {
    format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR"))
}

fn golden(f: &str) -> String {
    std::fs::read_to_string(data(&format!("doctor_edit/{f}"))).expect("golden")
}

fn g(v: f64) -> String {
    format_general(v, 17, false)
}

fn st(os: &mut String, label: &str, geo: &StlGeometry) {
    *os += &format!("{label} conf {}\n", geo.n_conf_edges());
    for i in 1..=geo.nte() {
        *os += &geo.top_edge(i).status().to_string();
    }
    *os += "\n";
}

fn ext(os: &mut String, label: &str, geo: &StlGeometry) {
    *os += &format!("{label} ext {}\n", geo.n_external_edges());
    for i in 1..=geo.n_external_edges() {
        let e = geo.external_edge(i);
        *os += &format!("{} {} ", e[0], e[1]);
    }
    *os += "\n";
}

fn sel(os: &mut String, label: &str, geo: &StlGeometry) {
    let s = geo.selected_multi_edge();
    *os += &format!("{label} sel {}\n", s.len());
    for e in s {
        *os += &format!("{} {} ", e[0], e[1]);
    }
    *os += "\n";
}

fn edges(os: &mut String, label: &str, geo: &StlGeometry) {
    *os += &format!("{label} edges {}\n", geo.ne());
    for i in 1..=geo.ne() {
        let e = geo.edge(i);
        *os += &format!("{} {} {} {}\n", e.pnum(1), e.pnum(2), e.left_trig(), e.right_trig());
    }
}

fn lines(os: &mut String, geo: &StlGeometry) {
    *os += &format!("lines {}\n", geo.n_lines());
    for i in 1..=geo.n_lines() {
        let l = geo.line(i);
        *os += &format!("{}:", l.np());
        for j in 1..=l.np() {
            *os += &format!(" {}", l.pnum(j));
        }
        *os += "\n";
    }
}

fn vic(os: &mut String, label: &str, geo: &StlGeometry) {
    *os += &format!("{label} vicinity");
    for i in 1..=geo.nt() {
        if geo.vicinity(i) != 0 {
            *os += &format!(" {i}");
        }
    }
    *os += "\n";
}

/// Compares the text, reports the first differing line.
fn compare(name: &str, expected: &str, got: &str, failures: &mut Vec<String>) {
    if expected != got {
        let el: Vec<&str> = expected.lines().collect();
        let gl: Vec<&str> = got.lines().collect();
        let i = el.iter().zip(&gl).position(|(a, b)| a != b).unwrap_or(el.len().min(gl.len()));
        let cut = |s: &str| s.chars().take(200).collect::<String>();
        failures.push(format!(
            "{name}: first diff at line {}:\n  cpp  {}\n  rust {}",
            i + 1,
            cut(el.get(i).unwrap_or(&"<eof>")),
            cut(gl.get(i).unwrap_or(&"<eof>"))
        ));
    }
}

fn run(file: &str, failures: &mut Vec<String>) -> String {
    let stlparam = StlParameters::default();
    let mut doctor = StlDoctorParameters::default();
    let mut geo = StlGeometry::load(data(&format!("stl/{file}.stl")), false).expect("stl");
    geo.set_select_trig(0);
    geo.set_node_of_sel_trig(1);
    let mut os = String::new();
    let nt = geo.nt();
    let t = [1, nt / 3 + 1, nt / 2 + 1, (2 * nt) / 3 + 1, nt];

    geo.stl_doctor_build_edges(&stlparam);
    st(&mut os, "build", &geo);
    edges(&mut os, "build", &geo);

    // single edges
    doctor.selectmode = 1;
    let modes = [2, 3, 4, 1, 2];
    for k in 0..5 {
        doctor.edgeselectmode = modes[k];
        geo.select_edge(t[k], k as i32 % 3 + 1, &doctor);
        st(&mut os, &format!("select {k}"), &geo);
        sel(&mut os, &format!("select {k}"), &geo);
    }
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo again", &geo);
    geo.set_select_trig(t[1]);
    geo.set_node_of_sel_trig(2);
    geo.stl_doctor_confirm_edge(&doctor);
    st(&mut os, "confirm", &geo);
    geo.stl_doctor_exclude_edge(&doctor);
    st(&mut os, "exclude", &geo);
    geo.stl_doctor_candidate_edge(&doctor);
    st(&mut os, "candidate", &geo);
    geo.set_node_of_sel_trig(3);
    geo.stl_doctor_undefined_edge(&doctor);
    st(&mut os, "undefined", &geo);
    geo.set_node_of_sel_trig(0);
    geo.stl_doctor_confirm_edge(&doctor);
    st(&mut os, "node 0", &geo);
    geo.set_select_trig(nt + 1);
    geo.set_node_of_sel_trig(1);
    geo.stl_doctor_confirm_edge(&doctor);
    st(&mut os, "invalid trig", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);

    // nearest defined edge
    for &tk in &t {
        for node in 1..=3 {
            geo.set_select_trig(tk);
            geo.set_node_of_sel_trig(node);
            let e = geo.nearest_selected_defined_edge();
            os += &format!("nearest {tk} {node} {} {}\n", e[0], e[1]);
        }
    }

    // lines
    doctor.selectmode = 3;
    doctor.edgeselectmode = 0;
    for &tk in &t {
        for node in 1..=3 {
            geo.select_edge(tk, node, &doctor);
            sel(&mut os, &format!("line {tk} {node}"), &geo);
        }
    }
    doctor.edgeselectmode = 4;
    geo.select_edge(t[2], 1, &doctor);
    st(&mut os, "line exclude", &geo);
    sel(&mut os, "line exclude", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);
    doctor.edgeselectmode = 3;
    geo.select_edge(t[4], 2, &doctor);
    st(&mut os, "line candidate", &geo);

    // clusters
    doctor.selectmode = 4;
    doctor.edgeselectmode = 0;
    for &tk in &t {
        for node in 1..=3 {
            geo.select_edge(tk, node, &doctor);
            sel(&mut os, &format!("cluster {tk} {node}"), &geo);
        }
    }
    doctor.edgeselectmode = 3;
    geo.select_edge(t[3], 1, &doctor);
    st(&mut os, "cluster candidate", &geo);
    sel(&mut os, "cluster candidate", &geo);
    doctor.edgeselectmode = 1;
    geo.select_edge(t[0], 3, &doctor);
    st(&mut os, "cluster undefined", &geo);
    sel(&mut os, "cluster undefined", &geo);

    // batch changes
    geo.stl_doctor_confirm_candidate_edges();
    st(&mut os, "confirm candidates", &geo);
    geo.stl_doctor_confirmed_to_candidate_edges();
    st(&mut os, "confirmed to candidates", &geo);
    geo.stl_doctor_erase_candidate_edges();
    st(&mut os, "erase candidates", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);
    geo.stl_doctor_dirty_edges_to_candidates();
    st(&mut os, "dirty to candidates", &geo);
    geo.stl_doctor_long_lines_to_candidates();
    st(&mut os, "long lines to candidates", &geo);
    geo.stl_doctor_set_all_undefined_edges();
    st(&mut os, "all undefined", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);

    // edge data
    geo.stl_doctor_confirm_candidate_edges();
    st(&mut os, "confirm candidates", &geo);
    let edgedata = geo.save_edge_data();
    compare(&format!("{file}.edgedata"), &golden(&format!("{file}.edgedata")), &edgedata, failures);
    geo.stl_doctor_set_all_undefined_edges();
    geo.load_edge_data(&edgedata);
    st(&mut os, "load edge data", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);
    geo.load_edge_data(&edgedata);
    st(&mut os, "load edge data", &geo);

    // edges file
    let edgesfile = geo.export_edges();
    compare(&format!("{file}.edges.ng"), &golden(&format!("{file}.edges.ng")), &edgesfile, failures);
    geo.stl_doctor_set_all_undefined_edges();
    geo.import_edges(&edgesfile);
    st(&mut os, "import edges", &geo);
    {
        let tr = geo.triangle(t[2]);
        let mut eps: Vec<Point3> =
            [tr.pnum(1), tr.pnum(2), tr.pnum(3), tr.pnum(1)].iter().map(|&p| geo.point(p)).collect();
        geo.add_edges(&eps);
        st(&mut os, "add edges", &geo);
        let tr = geo.triangle(t[2]);
        eps.push(*geo.bounding_box().pmax() + Vec3::new(1., 1., 1.));
        eps.push(geo.point(tr.pnum(2)));
        geo.stl_doctor_set_all_undefined_edges();
        geo.add_edges(&eps);
        st(&mut os, "add edges missing point", &geo);
    }

    // AVL file
    let avl = std::fs::read(data(&format!("doctor_edit/{file}.avl"))).expect("avl");
    geo.stl_doctor_set_all_undefined_edges();
    geo.import_external_edges(&avl);
    st(&mut os, "import avl", &geo);
    geo.undo_edge_change();
    st(&mut os, "undo", &geo);
    geo.load_edge_data(&edgedata);
    st(&mut os, "load edge data", &geo);

    // edges and lines from the statuses
    geo.stl_doctor_build_edges(&stlparam);
    st(&mut os, "rebuild", &geo);
    edges(&mut os, "rebuild", &geo);
    geo.link_edges(&stlparam);
    lines(&mut os, &geo);

    // external edges
    geo.build_external_edges_from_edges();
    ext(&mut os, "from edges", &geo);
    geo.set_select_trig(t[2]);
    geo.set_node_of_sel_trig(1);
    for node in 1..=3 {
        geo.set_node_of_sel_trig(node);
        geo.delete_external_edge_at_selected();
        ext(&mut os, "delete at selected", &geo);
    }
    geo.add_external_edge_at_selected();
    ext(&mut os, "add at selected", &geo);
    geo.add_external_edge_at_selected();
    ext(&mut os, "add at selected again", &geo);
    geo.undo_external_edges();
    ext(&mut os, "undo", &geo);
    geo.undo_external_edges();
    ext(&mut os, "undo again", &geo);
    if geo.n_external_edges() != 0 {
        let e = geo.external_edge(1);
        geo.add_external_edge(e[0], e[1]);
        ext(&mut os, "add duplicate", &geo);
        geo.delete_external_edge(e[1], e[0]);
        ext(&mut os, "delete reversed", &geo);
        os += &format!(
            "is external {} {} {}\n",
            i32::from(geo.is_external_edge(e[0], e[1])),
            i32::from(geo.is_external_edge(e[1], e[0])),
            i32::from(geo.is_external_edge(1, 1))
        );
    }
    geo.delete_external_edge(1, 1);
    ext(&mut os, "delete missing", &geo);
    geo.store_external_edges();
    geo.delete_dirty_external_edges();
    ext(&mut os, "delete dirty", &geo);
    geo.restore_external_edges();
    ext(&mut os, "restore", &geo);
    while geo.n_external_edges() != 0 {
        let e = geo.external_edge(geo.n_external_edges());
        geo.delete_external_edge(e[0], e[1]);
    }
    geo.add_closed_lines_to_external_edges();
    ext(&mut os, "closed lines", &geo);
    doctor.dirtytrigfact = 0.3;
    geo.add_long_lines_to_external_edges(&doctor);
    ext(&mut os, "long lines", &geo);
    doctor.dirtytrigfact = 0.001;
    geo.add_all_not_single_lines_to_external_edges();
    ext(&mut os, "not single lines", &geo);
    geo.delete_dirty_external_edges();
    ext(&mut os, "delete dirty", &geo);
    while geo.n_external_edges() != 0 {
        let e = geo.external_edge(1);
        geo.delete_external_edge(e[0], e[1]);
    }
    for &tk in &t {
        for node in 1..=3 {
            geo.set_select_trig(tk);
            geo.set_node_of_sel_trig(node);
            geo.add_external_edges_from_geom_line();
            ext(&mut os, &format!("geom line {tk} {node}"), &geo);
        }
    }
    geo.build_external_edges_from_edges();

    // vicinity
    doctor.showvicinity = true;
    doctor.vicinity = 2;
    geo.calc_vicinity(t[2], &doctor);
    vic(&mut os, "calc", &geo);
    geo.delete_external_edge_in_vicinity(&doctor);
    ext(&mut os, "delete in vicinity", &geo);
    os += "get vicinity";
    for v in geo.get_vicinity(t[3], 3) {
        os += &format!(" {v}");
    }
    os += "\n";
    doctor.vicinity = 0;
    geo.calc_vicinity(t[0], &doctor);
    vic(&mut os, "calc 0", &geo);
    doctor.vicinity = 1;
    geo.calc_vicinity(nt + 1, &doctor);
    vic(&mut os, "calc invalid", &geo);
    doctor.showvicinity = false;
    geo.calc_vicinity(t[4], &doctor);
    vic(&mut os, "calc hidden", &geo);
    geo.delete_external_edge_in_vicinity(&doctor);
    ext(&mut os, "delete in hidden vicinity", &geo);
    geo.use_external_edges();
    edges(&mut os, "use external", &geo);

    // neighbour angles
    for &tk in &t {
        geo.set_select_trig(tk);
        for (nb, a, b) in geo.neighbour_angles_of_selected_trig() {
            os += &format!("angle {tk} {nb} {} {}\n", g(a), g(b));
        }
    }

    // move points
    for (k, &tk) in t.iter().enumerate() {
        let node = k as i32 % 3 + 1;
        geo.set_select_trig(tk);
        geo.set_node_of_sel_trig(node);
        geo.move_selected_point_to_middle();
        geo.move_selected_point_to_middle();
        let p = geo.triangle(tk).pnum(node);
        let pp = geo.point(p);
        os += &format!("moved {p} {} {} {}\n", g(pp[0]), g(pp[1]), g(pp[2]));
    }
    geo.set_select_trig(0);
    geo.move_selected_point_to_middle();

    // marked triangles
    geo.init_marked_trigs();
    for i in 1..=nt {
        geo.set_marked_trig(
            i,
            if i % 5 == 0 {
                1
            } else if i % 7 == 0 {
                2
            } else {
                0
            },
        );
    }
    {
        let tr = geo.triangle(t[4]).clone();
        geo.add_marked_seg(geo.point(tr.pnum(1)), geo.point(tr.pnum(2)));
        geo.add_marked_seg(tr.center, geo.point(tr.pnum(3)));
    }
    let markedfile = geo.save_marked_trigs();
    compare(&format!("{file}.markedtrigs.ng"), &golden(&format!("{file}.markedtrigs.ng")), &markedfile, failures);
    geo.init_marked_trigs();
    geo.load_marked_trigs(&markedfile);
    os += "marked";
    for i in 1..=nt {
        if geo.is_marked_trig(i) {
            os += &format!(" {i}:{}", geo.marked_trig(i));
        }
    }
    os += &format!("\nsegs {}\n", geo.n_marked_segs());
    for i in 1..=geo.n_marked_segs() {
        let (a, b) = geo.marked_seg(i);
        os += &format!("{} {} {} {} {} {}\n", g(a[0]), g(a[1]), g(a[2]), g(b[0]), g(b[1]), g(b[2]));
    }
    os
}

#[test]
fn doctor_edit_matches_cpp() {
    let mut failures = Vec::new();
    for file in ["cube", "cylinder", "part1", "hinge"] {
        let got = run(file, &mut failures);
        compare(&format!("{file}.edit.txt"), &golden(&format!("{file}.edit.txt")), &got, &mut failures);
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}

#[test]
fn load_edge_and_marked_files_like_ifstream() {
    let mut geo = StlGeometry::load(data("stl/cube.stl"), false).expect("stl");
    geo.stl_doctor_build_edges(&StlParameters::default());
    // a missing or empty file changes nothing but stores the statuses
    let before: Vec<i32> = (1..=geo.nte()).map(|i| geo.top_edge(i).status()).collect();
    geo.load_edge_data("");
    geo.import_edges("");
    geo.load_marked_trigs("");
    assert_eq!(before, (1..=geo.nte()).map(|i| geo.top_edge(i).status()).collect::<Vec<_>>());
    // a wrong triangle count is refused
    geo.load_marked_trigs("3\n1\n1\n1\n0\n");
    assert!((1..=geo.nt()).all(|i| !geo.is_marked_trig(i)));
    // a file ending among the marks keeps the triangle count as the
    // segment count, as upstream
    geo.load_marked_trigs("12\n1\n2\n");
    assert_eq!(geo.marked_trig(1), 1);
    assert_eq!(geo.marked_trig(2), 2);
    assert_eq!(geo.marked_trig(3), 0);
    assert_eq!(geo.n_marked_segs(), 12);
}
