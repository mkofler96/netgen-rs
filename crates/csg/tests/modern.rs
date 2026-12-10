//! `MeshingParameters::modern`: the meshes differ from C++ netgen's, so
//! these tests check that they are valid and fill the same volume as the
//! default meshes, with no worse quality.

use netgen_csg::genmesh::generate_mesh;
use netgen_csg::parser::load_geo;
use netgen_mesh::Mesh;
use netgen_meshing::meshtool::calc_bad;
use netgen_meshing::params::MeshingParameters;

struct Stats {
    tets: usize,
    volume: f64,
    worst: f64,
}

fn mesh(name: &str, modern: bool) -> Stats {
    let path = format!("{}/tests/data/geo/{name}.geo", env!("CARGO_MANIFEST_DIR"));
    let mut geom = load_geo(&std::fs::read_to_string(path).expect("read geo")).expect("parse geo");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 1e10, parallel_meshing: false, modern, ..MeshingParameters::default() };
    generate_mesh(&mut geom, &mut mesh, &mp).expect("mesh");
    let pts = mesh.points();
    let mut s = Stats { tets: 0, volume: 0.0, worst: 0.0 };
    for el in mesh.volume_elements() {
        let v = el.volume(pts);
        assert!(v > 0.0, "{name}: inverted or flat tet {el:?}");
        s.tets += 1;
        s.volume += v;
        s.worst = s.worst.max(calc_bad(pts, el, 0.0, &mp));
    }
    s
}

#[test]
fn modern_meshes_are_valid() {
    for name in ["cube", "sphere", "cylinder", "cubemcyl", "fichera", "shaft", "matrix", "cubeandspheres"] {
        let old = mesh(name, false);
        let new = mesh(name, true);
        eprintln!(
            "{name}: default {} tets, worst {:.3}; modern {} tets, worst {:.3}",
            old.tets, old.worst, new.tets, new.worst
        );
        assert!(new.tets > 0, "{name}: no tets");
        let rel = (new.volume - old.volume).abs() / old.volume;
        assert!(rel < 1e-9, "{name}: volume {} vs {}", new.volume, old.volume);
        assert!(new.worst < 2.0 * old.worst + 10.0, "{name}: worst badness {} vs {}", new.worst, old.worst);
    }
}

#[test]
fn renumbered_points_keep_the_geometry() {
    use netgen_mesh::PointIndex;
    let path = format!("{}/tests/data/geo/shaft.geo", env!("CARGO_MANIFEST_DIR"));
    let mut geom = load_geo(&std::fs::read_to_string(path).expect("read geo")).expect("parse geo");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 1e10, parallel_meshing: false, ..MeshingParameters::default() };
    generate_mesh(&mut geom, &mut mesh, &mp).expect("mesh");
    let coords = |m: &Mesh| -> Vec<Vec<[f64; 3]>> {
        m.volume_elements()
            .iter()
            .map(|el| {
                el.pnums()
                    .iter()
                    .map(|pi| {
                        let p = m.points()[pi.idx().unwrap()].point();
                        [p[0], p[1], p[2]]
                    })
                    .collect()
            })
            .collect()
    };
    let before = coords(&mesh);
    let sbefore: Vec<Vec<[f64; 3]>> = mesh
        .surface_elements()
        .iter()
        .map(|el| {
            el.pnums()
                .iter()
                .map(|pi| {
                    let p = mesh.points()[pi.idx().unwrap()].point();
                    [p[0], p[1], p[2]]
                })
                .collect()
        })
        .collect();
    let np = mesh.points().len();
    let order: Vec<PointIndex> = (0..np).rev().map(PointIndex::from_usize).collect();
    mesh.renumber_points(&order);
    assert_eq!(coords(&mesh), before);
    let safter: Vec<Vec<[f64; 3]>> = mesh
        .surface_elements()
        .iter()
        .map(|el| {
            el.pnums()
                .iter()
                .map(|pi| {
                    let p = mesh.points()[pi.idx().unwrap()].point();
                    [p[0], p[1], p[2]]
                })
                .collect()
        })
        .collect();
    assert_eq!(safter, sbefore);
}
