//! The NGSolve mesh interface (`Ngx_Mesh` and the `Ng_*` functions) on a
//! curved sphere, a 2D quad mesh, a periodic cube, a bisected sphere with
//! hierarchy tables and an hp-refined L-shape, compared with the C++
//! results (`goldens/cpp/ngx_golden.cpp`).

use netgen_csg::genmesh::generate_mesh;
use netgen_csg::parser::load_geo;
use netgen_geom2d::{mesh_from_spline_2d, SplineGeometry2d};
use netgen_mesh::cpp_io::format_general;
use netgen_mesh::Mesh;
use netgen_meshing::params::MeshingParameters;
use netgen_nglib::ngx::{NgxMesh, RefinementType};

fn crates(f: &str) -> String {
    format!("{}/../{f}", env!("CARGO_MANIFEST_DIR"))
}

fn data(f: &str) -> String {
    format!("{}/tests/data/ngx/{f}", env!("CARGO_MANIFEST_DIR"))
}

fn first_diff(name: &str, expected: &str, got: &str) -> Option<String> {
    if expected == got {
        return None;
    }
    let el: Vec<&str> = expected.lines().collect();
    let gl: Vec<&str> = got.lines().collect();
    let i = el.iter().zip(&gl).position(|(a, b)| a != b).unwrap_or(el.len().min(gl.len()));
    Some(format!(
        "{name}: {} vs {} lines, first diff at line {}:\n  cpp  {}\n  rust {}",
        el.len(),
        gl.len(),
        i + 1,
        el.get(i).unwrap_or(&"<eof>"),
        gl.get(i).unwrap_or(&"<eof>")
    ))
}

fn g(v: f64) -> String {
    format_general(v, 17, false) + " "
}

fn dump_elements(os: &mut String, m: &NgxMesh, dim: i32) {
    let n = m.n_elements(dim);
    *os += &format!("elements{dim} {n}\n");
    for i in 0..n as usize {
        let el = m.element(dim, i);
        let t = el.typ.map_or(0, |t| t as i32);
        *os += &format!("{t} {} {} {} p", el.index, el.mat, m.element_index(dim, i));
        for p in &el.points {
            *os += &format!(" {p}");
        }
        *os += " v";
        for p in &el.vertices {
            *os += &format!(" {p}");
        }
        *os += " e";
        for e in &el.edges {
            *os += &format!(" {e}");
        }
        *os += " f";
        for f in &el.faces {
            *os += &format!(" {f}");
        }
        *os += " fa";
        for f in &el.facets {
            *os += &format!(" {f}");
        }
        *os += &format!(" c {}\n", i32::from(el.is_curved));
    }
}

fn dump(m: &NgxMesh, hier: bool) -> String {
    let dim = m.dimension();
    let mut os = format!("dim {dim} levels {} nvl", m.n_levels());
    for l in 0..=m.n_levels() {
        os += &format!(" {}", m.nv_level(l));
    }
    os += " nodes";
    for nt in 0..4 {
        os += &format!(" {}", m.n_nodes(nt));
    }
    os += &format!(" np {} curve {}\n", m.np(), m.curve_order());
    dump_elements(&mut os, m, 0);
    dump_elements(&mut os, m, 1);
    dump_elements(&mut os, m, 2);
    if dim == 3 {
        dump_elements(&mut os, m, 3);
    }
    for cd in 0..3 {
        os += &format!("mat{cd} {}|", m.material_cd(0, 0));
    }
    os += &format!("{}|{}|{}\n", m.material_cd(1, 0), m.material_cd(2, 0), m.material_cd(3, 0));
    os += "vertexnodes\n";
    for v in 0..m.n_nodes(0) as usize {
        let (els, bnd) = m.vertex_node(v);
        for e in els {
            os += &format!("{e} ");
        }
        os += "|";
        for e in bnd {
            os += &format!(" {e}");
        }
        let par = m.parent_nodes(v);
        os += &format!(" par {} {}\n", par[0], par[1]);
    }
    os += "edgenodes\n";
    for e in 0..m.n_nodes(1) as usize {
        let v = m.edge_node(e);
        os += &format!("{} {}", v[0], v[1]);
        if hier {
            let (info, nrs) = m.parent_edges(e);
            os += &format!(" pa {info} {} {} {}", nrs[0], nrs[1], nrs[2]);
        }
        os += "\n";
    }
    os += "facenodes\n";
    for f in 0..m.n_nodes(2) as usize {
        let (vs, s) = m.face_node(f);
        for v in vs {
            os += &format!("{v} ");
        }
        os += &format!("s {s} fe");
        for e in m.face_edges(f) {
            os += &format!(" {e}");
        }
        if hier {
            let (info, nrs) = m.parent_faces(f);
            os += &format!(" pa {info} {} {} {} {}", nrs[0], nrs[1], nrs[2], nrs[3]);
        }
        os += "\n";
    }
    os += "parents";
    let nel = if dim == 3 { m.n_elements(3) } else { m.n_elements(2) };
    for i in 0..nel as usize {
        os += &format!(" {}", m.parent_element(i));
    }
    os += "\nsparents";
    for i in 0..m.n_elements(2) as usize {
        os += &format!(" {}", m.parent_selement(i));
    }
    os += "\ntrafo\n";
    if dim == 3 {
        for i in (0..m.n_elements(3) as usize).step_by(3) {
            for xi in [[0.2, 0.3, 0.1], [0.25, 0.25, 0.25], [0.6, 0.1, 0.2]] {
                let (x, dx) = m.element_transformation(i, xi);
                let ddx = m.element_hesse(3, i, &xi);
                for k in 0..3 {
                    os += &g(x[k]);
                }
                for v in dx.iter().flatten() {
                    os += &g(*v);
                }
                for v in ddx {
                    os += &g(v);
                }
                os += "\n";
            }
        }
    }
    for i in (0..m.n_elements(2) as usize).step_by(2) {
        for xi in [[0.2, 0.3], [0.5, 0.25]] {
            let (x, dx) = m.surface_transformation(i, xi);
            let ddx = m.element_hesse(2, i, &xi);
            let dimr = dim as usize;
            for k in 0..dimr {
                os += &g(x[k]);
            }
            for row in dx.iter().take(dimr) {
                for v in row {
                    os += &g(*v);
                }
            }
            for v in ddx {
                os += &g(v);
            }
            os += "\n";
        }
    }
    for i in (0..m.n_elements(1) as usize).step_by(2) {
        let (x, dx) = m.segment_transformation(i, 0.3);
        for k in 0..dim as usize {
            os += &g(x[k]);
        }
        for k in 0..dim as usize {
            os += &g(dx[k]);
        }
        os += "\n";
    }
    os += "multi\n";
    {
        let mxi3 = [[0.2, 0.3, 0.1], [0.25, 0.25, 0.25], [0.6, 0.1, 0.2]];
        if dim == 3 {
            for i in (0..m.n_elements(3) as usize).step_by(5) {
                let r = m.multi_element_transformation(i, &mxi3);
                for (x, _) in &r {
                    for k in 0..3 {
                        os += &g(x[k]);
                    }
                }
                for (_, dx) in &r {
                    for v in dx.iter().flatten() {
                        os += &g(*v);
                    }
                }
                os += "\n";
            }
        }
        let dimr = dim as usize;
        for i in (0..m.n_elements(2) as usize).step_by(3) {
            let r = m.multi_surface_transformation(i, &[[0.2, 0.3], [0.5, 0.25]]);
            for (x, _) in &r {
                for k in 0..dimr {
                    os += &g(x[k]);
                }
            }
            for (_, dx) in &r {
                for row in dx.iter().take(dimr) {
                    for v in row {
                        os += &g(*v);
                    }
                }
            }
            os += "\n";
        }
        for i in (0..m.n_elements(1) as usize).step_by(3) {
            let r = m.multi_segment_transformation(i, &[0.3, 0.8]);
            for (x, _) in &r {
                for k in 0..dimr {
                    os += &g(x[k]);
                }
            }
            for (_, dx) in &r {
                for k in 0..dimr {
                    os += &g(dx[k]);
                }
            }
            os += "\n";
        }
    }
    os += "find\n";
    {
        let (pmin, pmax) = m.mesh().get_box(-1);
        for i in 0..=4 {
            let t = 0.1 + 0.2 * f64::from(i);
            let p = [
                pmin[0] + t * (pmax[0] - pmin[0]),
                pmin[1] + (1.0 - t) * (pmax[1] - pmin[1]),
                pmin[2] + 0.5 * (pmax[2] - pmin[2]),
            ];
            let (e, lami) = m.find_element_of_point(if dim == 3 { 3 } else { 2 }, &p, true, None, 1e-4);
            let e = e.map_or(-1, |e| e as i64);
            os += &format!("{e}");
            for k in 0..dim as usize {
                os += " ";
                os += &g(lami[k]);
            }
            let e1 = m.find_element_of_point(1, &p, false, None, 1e-4).0.map_or(-1, |e| e as i64);
            os += &format!(" | {e1}\n");
        }
    }
    os += "ng\n";
    os += &format!("{} {}\n", m.ng_get_ne(), m.ng_get_nse());
    for i in 1..=m.ng_get_ne() {
        let (t, epi) = m.ng_get_element(i);
        os += &format!("{}", t as i32);
        for p in epi {
            os += &format!(" {p}");
        }
        os += &format!(" idx {} cv {} ed", m.ng_get_element_index(i), i32::from(m.ng_is_element_curved(i)));
        for (e, o) in m.ng_get_element_edges(i) {
            os += &format!(" {e}:{o}");
        }
        os += " fa";
        for (f, o) in m.ng_get_element_faces(i) {
            os += &format!(" {f}:{o}");
        }
        os += &format!(" o {}", m.element_order(i));
        if dim == 3 && i < m.ng_get_ne() {
            os += " cl";
            for (t, n) in m.ng_get_closure_nodes(i, 15) {
                os += &format!(" {t}:{n}");
            }
        }
        let pa = m.ng_get_parent_nodes(i);
        os += &format!(" pn {} {}\n", pa[0], pa[1]);
    }
    for i in 1..=m.ng_get_nse() {
        let (t, epi) = m.ng_get_surface_element(i);
        os += &format!("{}", t as i32);
        for p in epi {
            os += &format!(" {p}");
        }
        let (din, dout) = m.ng_neighbouring_domains(i);
        let (f, fo) = m.ng_get_surface_element_face(i);
        os += &format!(
            " idx {} dom {din} {dout} sn {} fd {} face {f}:{fo}",
            m.ng_get_surface_element_index(i),
            m.surface_element_surface_number(i),
            m.surface_element_fd_number(i)
        );
        if dim == 2 {
            os += &format!(" seg {}", m.ng_get_segment_index(i));
        }
        os += "\n";
    }
    os += "vse";
    for v in 1..=m.mesh().nv().min(30) {
        os += &format!(" {v}:");
        for e in m.ng_vertex_surface_elements(v) {
            os += &format!(" {e}");
        }
    }
    os += "\nclusters";
    for v in 1..=m.mesh().nv().min(20) {
        os += &format!(" {}", m.cluster_rep_vertex(v));
    }
    os += &format!("\nident {}", m.n_identifications());
    for id in 0..m.n_identifications() {
        os += &format!(" t {} pv", m.identification_type(id));
        for p in m.periodic_vertices(id) {
            os += &format!(" {}-{}", p[0], p[1]);
        }
        os += " pe";
        for p in m.ng_get_periodic_edges(id + 1) {
            os += &format!(" {}-{}", p[0], p[1]);
        }
    }
    os += "\n";
    os
}

fn sorder(m: &mut NgxMesh) -> String {
    if m.ng_get_nse() < 2 {
        return String::new();
    }
    m.set_surface_element_orders(1, 3, 2);
    m.set_surface_element_order(2, 4);
    let mut os = format!("sorder {} {}", m.surface_element_order(1), m.surface_element_order(2));
    for i in [1, 2] {
        let [ox, oy] = m.surface_element_orders(i);
        os += &format!(" {ox} {oy}");
    }
    os + "\n"
}

fn csg(path: &str, maxh: f64) -> (netgen_csg::csgeom::CsGeometry, Mesh) {
    let src = std::fs::read_to_string(crates(path)).expect("geo");
    let mut geom = load_geo(&src).expect("parse geo");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh, parallel_meshing: false, ..MeshingParameters::default() };
    generate_mesh(&mut geom, &mut mesh, &mp).expect("mesh");
    (geom, mesh)
}

#[test]
fn ngx_mesh_matches_cpp() {
    let mut failures = Vec::new();
    let mut cmp = |file: &str, got: String| {
        let expected = std::fs::read_to_string(data(file)).expect("golden");
        if let Some(d) = first_diff(file, &expected, &got) {
            failures.push(d);
        }
    };
    {
        let (geom, mesh) = csg("csg/tests/data/geo/sphere.geo", 1e10);
        let mut m = NgxMesh::new(mesh, Some(Box::new(geom)));
        m.curve(3);
        let mut s = dump(&m, false);
        s += &sorder(&mut m);
        cmp("sphere_curved.ngx.txt", s);
    }
    {
        let geo = SplineGeometry2d::load(crates("geom2d/tests/data/in2d/square.in2d")).expect("in2d");
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { quad: true, maxh: 0.25, ..MeshingParameters::default() };
        mesh_from_spline_2d(&geo, &mut mesh, &mp).expect("2d mesh");
        let mut m = NgxMesh::new(mesh, Some(Box::new(geo)));
        m.curve(2);
        let mut s = dump(&m, false);
        s += &sorder(&mut m);
        cmp("square_quad.ngx.txt", s);
    }
    {
        let (geom, mesh) = csg("nglib/tests/data/bisect/periodcube.geo", 0.5);
        let mut m = NgxMesh::new(mesh, Some(Box::new(geom)));
        let mut s = dump(&m, false);
        s += &sorder(&mut m);
        cmp("periodcube.ngx.txt", s);
    }
    {
        let (geom, mesh) = csg("csg/tests/data/geo/sphere.geo", 1e10);
        let mut m = NgxMesh::new(mesh, Some(Box::new(geom)));
        m.enable_table("parentedges", true);
        m.enable_table("parentfaces", true);
        for dim in [3, 2] {
            for i in 0..m.n_elements(dim) as usize {
                let el = m.element(dim, i);
                let c: f64 = el.vertices.iter().map(|&v| m.point(v)[0]).sum();
                m.set_refinement_flag(dim, i, c < 0.0);
            }
        }
        m.refine(RefinementType::H, false);
        let mut s = dump(&m, true);
        s += &sorder(&mut m);
        cmp("sphere_refined.ngx.txt", s);
    }
    {
        let (geom, mesh) = csg("nglib/tests/data/hp/lshape3d_hp.geo", 0.5);
        let mut m = NgxMesh::new(mesh, Some(Box::new(geom)));
        m.hp_refinement(1, 0.125, true, false);
        let mut os = String::new();
        for i in 0..m.n_elements(3) as usize {
            os += &format!("{}{}{} ", m.hp_element_level(i, 1), m.hp_element_level(i, 2), m.hp_element_level(i, 3));
        }
        os += "\n";
        cmp("lshape3d_hp.levels.txt", os);
        let mut s = dump(&m, false);
        s += &sorder(&mut m);
        cmp("lshape3d_hp.ngx.txt", s);
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
