//! The `MeshTopology` tables and queries on loaded meshes (tets, a 2D quad
//! mesh, a prism layer mesh) and on bisected CSG and 2D meshes with the
//! refinement hierarchy, compared with the C++ results
//! (`goldens/cpp/topology_golden.cpp`).

use netgen_csg::genmesh::generate_mesh;
use netgen_csg::parser::load_geo;
use netgen_geom2d::{mesh_from_spline_2d, SplineGeometry2d};
use netgen_gprim::Point3;
use netgen_mesh::index::{ElementIndex, SurfaceElementIndex};
use netgen_mesh::meshtopology::{MeshTopology, TopologyOptions};
use netgen_mesh::{ElementType, Mesh, PointIndex};
use netgen_meshing::bisect::{bisect, BisectionInfo, BisectionOptions};
use netgen_meshing::geometry::RefinementGeometry;
use netgen_meshing::params::MeshingParameters;

fn crates(f: &str) -> String {
    format!("{}/../{f}", env!("CARGO_MANIFEST_DIR"))
}

fn data(f: &str) -> String {
    format!("{}/tests/data/topology/{f}", env!("CARGO_MANIFEST_DIR"))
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

fn nr0(x: Option<usize>) -> i64 {
    x.map_or(-1, |v| v as i64)
}

fn dump(mesh: &Mesh, top: &MeshTopology, parents: bool) -> String {
    let mut os = format!("edges {}\n", top.n_edges());
    for e in 0..top.n_edges() {
        let v = top.edge_vertices(e);
        os += &format!(
            "{} {} seg {} ve {}",
            v[0].nr1(),
            v[1].nr1(),
            nr0(top.segment_of_edge(e)),
            nr0(top.vertices_edge(v[0], v[1]))
        );
        if parents {
            let (info, nrs) = top.parent_edges(e);
            os += &format!(" pa {info}");
            for n in nrs {
                os += &format!(" {}", nr0(n));
            }
        }
        os += "\n";
    }
    os += &format!("faces {}\n", top.n_faces());
    for f in 0..top.n_faces() {
        for v in top.face_vertices(f) {
            os += &format!("{} ", v.nr1());
        }
        os += &format!("surfel {} fe", nr0(top.face_to_surface_element(f)));
        for e in top.face_edges(mesh, f, false) {
            os += &format!(" {e}");
        }
        os += " feo";
        for e in top.face_edges(mesh, f, true) {
            os += &format!(" {e}");
        }
        if parents {
            let (info, nrs) = top.parent_faces(f);
            os += &format!(" pa {info}");
            for n in nrs {
                os += &format!(" {}", nr0(n));
            }
        }
        os += "\n";
    }
    os += &format!("elements {}\n", mesh.volume_elements().len());
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        for &e in top.element_edges(ei) {
            os += &format!("{} ", nr0(e));
        }
        os += "|";
        for &f in top.element_faces(ei) {
            os += &format!(" {}", nr0(f));
        }
        os += " | eo";
        for k in 0..el.typ().edges().len() {
            os += &format!(" {}", i32::from(MeshTopology::element_edge_orientation(mesh, ei, k)));
        }
        os += " fo";
        for k in 0..el.typ().faces().len() {
            os += &format!(" {}", MeshTopology::element_face_orientation(mesh, ei, k));
        }
        if el.typ() == ElementType::Tet {
            os += " fs";
            for f in top.element_faces_oriented(ei) {
                os += &format!(" {f}");
            }
        }
        os += "\n";
    }
    os += &format!("surfaceelements {}\n", mesh.surface_elements().len());
    for (sei, el) in mesh.surface_elements().iter().enumerate() {
        for &e in top.surface_element_edges(sei) {
            os += &format!("{} ", nr0(e));
        }
        os += &format!(
            "| {} fo {} eo",
            nr0(top.surface_element_face(sei)),
            MeshTopology::surface_element_face_orientation(mesh, sei)
        );
        for k in 0..el.typ().edges().len() {
            os += &format!(" {}", i32::from(MeshTopology::surface_element_edge_orientation(mesh, sei, k)));
        }
        if mesh.dimension() == 3 {
            let s2v = top.surface_to_volume_elements(sei);
            os += &format!(" vol {} {}", nr0(s2v[0]), nr0(s2v[1]));
        }
        os += "\n";
    }
    os += &format!("segments {}\n", mesh.segments().len());
    for si in 0..mesh.segments().len() {
        os += &format!(
            "{} {} vol",
            nr0(top.segment_edge(si)),
            i32::from(MeshTopology::segment_edge_orientation(mesh, si))
        );
        for e in top.segment_volume_elements(si) {
            os += &format!(" {e}");
        }
        os += " surf";
        for e in top.segment_surface_elements(si) {
            os += &format!(" {e}");
        }
        os += "\n";
    }
    os += &format!("vertices {}\n", mesh.points().len());
    for p in 0..mesh.points().len() {
        let pi = PointIndex::from_usize(p);
        for e in top.vertex_elements(pi) {
            os += &format!("{e} ");
        }
        os += "|";
        for e in top.vertex_surface_elements(pi) {
            os += &format!(" {e}");
        }
        os += " |";
        for e in top.vertex_segments(pi) {
            os += &format!(" {e}");
        }
        os += " |";
        for e in top.vertex_point_elements(pi) {
            os += &format!(" {e}");
        }
        os += "\n";
    }
    os
}

fn center(mesh: &Mesh, pnums: &[PointIndex]) -> Point3 {
    let mut c = Point3::new(0.0, 0.0, 0.0);
    let f = 1.0 / pnums.len() as f64;
    for p in pnums {
        c += f * mesh.points()[p.idx().expect("point")].point().to_vector();
    }
    c
}

fn mark(mesh: &mut Mesh, xmax: f64) {
    for i in 0..mesh.volume_elements().len() {
        let c = center(mesh, mesh.volume_elements()[i].pnums());
        mesh.volume_element_mut(ElementIndex::from_usize(i)).expect("element").set_refinement_flag(c[0] < xmax);
    }
    for i in 0..mesh.surface_elements().len() {
        let c = center(mesh, mesh.surface_elements()[i].pnums());
        mesh.surface_element_mut(SurfaceElementIndex::from_usize(i)).expect("element").set_refinement_flag(c[0] < xmax);
    }
}

fn hierarchy(mesh: &mut Mesh, geo: &dyn RefinementGeometry, xmax: f64) -> String {
    mesh.update_topology();
    let opt = BisectionOptions { usemarkedelements: true, ..BisectionOptions::default() };
    mark(mesh, xmax);
    bisect(mesh, geo, &opt, &mut BisectionInfo::default());
    mesh.update_topology();
    let top =
        mesh.build_topology(TopologyOptions { parent_edges: true, parent_faces: true, ..TopologyOptions::default() });
    dump(mesh, &top, true)
}

#[test]
fn topology_matches_cpp() {
    let mut failures = Vec::new();
    let mut cmp = |name: &str, got: String| {
        let file = format!("{name}.topology.txt");
        let expected = std::fs::read_to_string(data(&file)).expect("golden");
        if let Some(d) = first_diff(&file, &expected, &got) {
            failures.push(d);
        }
    };
    for (name, file) in [
        ("cube", crates("meshing/tests/data/fieldlines/cube.vol")),
        ("square_quad", crates("meshing/tests/data/fieldlines/square_quad.vol")),
        ("closelayer", data("closelayer.vol")),
    ] {
        let mut mesh = Mesh::load_vol(&file).expect("vol");
        let top = mesh.build_topology(TopologyOptions::default());
        cmp(name, dump(&mesh, &top, false));
    }
    {
        let src = std::fs::read_to_string(crates("csg/tests/data/geo/sphere.geo")).expect("geo");
        let mut geom = load_geo(&src).expect("parse geo");
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { maxh: 1e10, parallel_meshing: false, ..MeshingParameters::default() };
        generate_mesh(&mut geom, &mut mesh, &mp).expect("mesh");
        cmp("sphere_bisect", hierarchy(&mut mesh, &geom, 0.0));
    }
    {
        let geo = SplineGeometry2d::load(crates("geom2d/tests/data/in2d/squarehole.in2d")).expect("in2d");
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { maxh: 0.2, ..MeshingParameters::default() };
        mesh_from_spline_2d(&geo, &mut mesh, &mp).expect("2d mesh");
        cmp("squarehole_bisect", hierarchy(&mut mesh, &geo, 0.5));
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
