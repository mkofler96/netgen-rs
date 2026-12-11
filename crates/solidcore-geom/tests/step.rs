//! Upstream's OCC geometry functions over solidcore: several solids in one
//! geometry, STEP files with names, colours, mesh sizes and periodic
//! identifications written and read back, the nglib OCC interface, and
//! second-order meshes and refinement on the geometry.

use netgen_gprim::{Transformation, Vec3 as NgVec3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::FaceRegionIndex;
use netgen_mesh::Mesh;
use netgen_meshing::basegeom::MESHCONST_MESHVOLUME;
use netgen_meshing::params::MeshingParameters;
use netgen_solidcore::{geometry_from_records, read_step_geometry, read_step_traced, SolidGeometry};
use solidcore::primitive::api_primitives as api;
use solidcore::{Kernel, Vec3};

fn record(make: impl Fn(&mut Kernel) -> solidcore::Brep) -> solidcore_record::brep::Brep {
    let mut k = Kernel::default();
    let mut body = make(&mut k);
    solidcore_convert::brep::to_record(&mut k, &mut body).expect("record").0
}

fn unit_box(x0: f64) -> solidcore_record::brep::Brep {
    record(|k| api::create_box(k, Vec3::new(x0, 0.0, 0.0), 1.0, 1.0, 1.0).expect("box"))
}

fn volume(mesh: &Mesh) -> f64 {
    mesh.volume_elements().iter().map(|e| e.volume(mesh.points())).sum()
}

/// The face whose centre is nearest to `c`.
fn face_at(sg: &SolidGeometry, c: [f64; 3]) -> usize {
    let c = netgen_gprim::Point3::new(c[0], c[1], c[2]);
    (0..sg.geometry.faces.len())
        .min_by(|&a, &b| {
            let da = (sg.geometry.faces[a].center() - c).length();
            let db = (sg.geometry.faces[b].center() - c).length();
            da.total_cmp(&db)
        })
        .expect("faces")
}

#[test]
fn two_solids_make_two_domains() {
    let geo = geometry_from_records(&[unit_box(0.0), unit_box(3.0)]).expect("geometry");
    assert_eq!(geo.solids.len(), 2);
    assert_eq!(geo.faces.len(), 12);
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.4, ..MeshingParameters::default() };
    assert_eq!(geo.generate_mesh(&mut mesh, &mp), 0);
    assert!((volume(&mesh) - 2.0).abs() < 1e-9, "volume {}", volume(&mesh));
    for el in mesh.volume_elements() {
        let x: f64 = el.pnums()[..4].iter().map(|p| mesh.points()[p.idx().expect("p")].point()[0]).sum::<f64>() / 4.0;
        assert_eq!(el.index().nr1(), if x < 2.0 { 1 } else { 2 }, "tet at x = {x}");
    }
}

#[test]
fn step_keeps_names_colours_and_sizes() {
    let mut sg = SolidGeometry::from_records(vec![unit_box(0.0)]).expect("geometry");
    let inlet = face_at(&sg, [0.0, 0.5, 0.5]);
    let top = face_at(&sg, [0.5, 0.5, 1.0]);
    sg.geometry.solids[0].name = Some("block".into());
    {
        let p = sg.geometry.faces[inlet].properties_mut();
        p.name = Some("inlet".into());
        p.col = Some([1.0, 0.0, 0.0, 0.5]);
        p.maxh = 0.1;
    }
    sg.geometry.faces[top].properties_mut().name = Some("top's lid".into());
    sg.geometry.faces[top].properties_mut().hpref = 1.0;
    {
        let p = sg.geometry.edges[0].properties_mut();
        p.name = Some("edge0".into());
        p.maxh = 0.2;
    }
    let text = sg.to_step().expect("write");
    let (back, failures) = read_step_geometry(&text).expect("read");
    assert!(failures.is_empty(), "{failures:?}");
    let g = &back.geometry;
    assert_eq!(g.faces.len(), 6);
    assert_eq!(g.solids[0].name.as_deref(), Some("block"));
    let (bi, bt) = (face_at(&back, [0.0, 0.5, 0.5]), face_at(&back, [0.5, 0.5, 1.0]));
    let p = g.faces[bi].properties();
    assert_eq!(p.name.as_deref(), Some("inlet"));
    assert_eq!(p.maxh, 0.1);
    let c = p.col.expect("colour");
    for (a, b) in c.iter().zip([1.0, 0.0, 0.0, 0.5]) {
        assert!((a - b).abs() < 1e-6, "colour {c:?}");
    }
    assert_eq!(g.faces[bt].properties().name.as_deref(), Some("top's lid"));
    assert_eq!(g.faces[bt].properties().hpref, 1.0);
    let named: Vec<usize> =
        (0..g.edges.len()).filter(|&e| g.edges[e].properties().name.as_deref() == Some("edge0")).collect();
    assert_eq!(named.len(), 1, "edge name");
    // the faces' sizes pass on to their edges, as upstream
    let expected = if g.faces[bi].edges().contains(&named[0]) { 0.1 } else { 0.2 };
    assert_eq!(g.edges[named[0]].properties().maxh, expected);
    for (k, f) in g.faces.iter().enumerate() {
        if k != bi && k != bt {
            assert!(f.properties().name.is_none() && f.properties().col.is_none(), "face {k} got properties");
        }
    }

    // the mesh carries them: boundary and domain names, colour, local size
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.5, ..MeshingParameters::default() };
    assert_eq!(back.generate_mesh(&mut mesh, &mp), 0);
    assert_eq!(mesh.material(1), "block");
    assert_eq!(mesh.bc_name(bi as i32), "inlet");
    assert_eq!(mesh.bc_name(bt as i32), "top's lid");
    let col = mesh.face_descriptor(FaceRegionIndex::from_usize(bi)).expect("face descriptor").surfcolour();
    assert!((col[0] - 1.0).abs() < 1e-6 && (col[3] - 0.5).abs() < 1e-6, "surface colour {col:?}");
    let count = |k: usize| mesh.surface_elements().iter().filter(|s| s.index().nr0() == k as i32).count();
    assert!(count(bi) > 3 * count(bt).max(1), "inlet {} vs top {} triangles", count(bi), count(bt));
}

#[test]
fn step_keeps_periodic_identifications() {
    let mut sg = SolidGeometry::from_records(vec![unit_box(0.0)]).expect("geometry");
    let (left, right) = (face_at(&sg, [0.0, 0.5, 0.5]), face_at(&sg, [1.0, 0.5, 0.5]));
    let shift = Transformation::translation(NgVec3::new(1.0, 0.0, 0.0));
    sg.geometry.identify_faces(left, right, Some(shift), IdType::PERIODIC, "px");
    sg.geometry.process_identifications();
    let text = sg.to_step().expect("write");
    assert!(text.contains("netgen_geometry_identification"));
    let (back, _) = read_step_geometry(&text).expect("read");
    let (bl, br) = (face_at(&back, [0.0, 0.5, 0.5]), face_at(&back, [1.0, 0.5, 0.5]));
    let ids = back.geometry.identifications.faces.of(bl);
    assert!(ids.iter().any(|i| i.from == bl && i.to == br && i.typ == IdType::PERIODIC && i.name == "px"), "{ids:?}");
    let t = ids.iter().find_map(|i| i.trafo).expect("transformation");
    assert_eq!(t.vector()[0], 1.0);

    // the right face's mesh is the left one's, shifted
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.3, ..MeshingParameters::default() };
    assert_eq!(back.generate_mesh(&mut mesh, &mp), 0);
    let pts_on = |x: f64| {
        let mut v: Vec<(i64, i64)> = mesh
            .points()
            .iter()
            .map(|p| *p.point())
            .filter(|p| (p[0] - x).abs() < 1e-9)
            .map(|p| ((p[1] * 1e8).round() as i64, (p[2] * 1e8).round() as i64))
            .collect();
        v.sort_unstable();
        v
    };
    assert_eq!(pts_on(0.0), pts_on(1.0), "periodic faces meshed alike");
    assert!(mesh.identifications().all_pairs().len() >= pts_on(0.0).len(), "identified points");
}

#[test]
fn nglib_occ_interface() {
    let mut sg = SolidGeometry::from_records(vec![record(|k| {
        api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), 1.0, 2.0).expect("cylinder")
    })])
    .expect("geometry");
    sg.geometry.solids[0].name = Some("cyl".into());
    let dir = std::env::var("CARGO_TARGET_TMPDIR").unwrap_or_else(|_| std::env::temp_dir().display().to_string());
    let path = format!("{dir}/cylinder.step");
    std::fs::write(&path, sg.to_step().expect("write")).expect("file");
    let geo = netgen_solidcore::load_step(&path).expect("load");
    assert_eq!(geo.n_faces(), sg.n_faces());
    let mp = MeshingParameters { maxh: 0.4, ..MeshingParameters::default() };
    let mut mesh = Mesh::new();
    geo.set_local_mesh_size(&mut mesh, &mp);
    assert!(geo.generate_edge_mesh(&mut mesh, &mp));
    assert!(geo.generate_surface_mesh(&mut mesh, &mp));
    let mpv = MeshingParameters { perfstepsstart: MESHCONST_MESHVOLUME, ..mp.clone() };
    assert_eq!(geo.generate_mesh(&mut mesh, &mpv), 0);
    let exact = 2.0 * std::f64::consts::PI;
    assert!((volume(&mesh) - exact).abs() / exact < 0.05, "volume {}", volume(&mesh));
    assert_eq!(mesh.material(1), "cyl");
}

/// The lateral face of a radius-1 cylinder: points on it have radius 1.
fn radius(p: &netgen_gprim::Point3) -> f64 {
    (p[0] * p[0] + p[1] * p[1]).sqrt()
}

#[test]
fn second_order_and_refinement_follow_the_surface() {
    let sg = SolidGeometry::from_records(vec![record(|k| {
        api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), 1.0, 2.0).expect("cylinder")
    })])
    .expect("geometry");
    let lateral = face_at(&sg, [1.0, 0.0, 1.0]).min(face_at(&sg, [-1.0, 0.0, 1.0]));
    let lateral_index = |mesh: &Mesh, sel: &netgen_mesh::Element2d| {
        let _ = mesh;
        sel.index().nr0() as usize == lateral
    };
    let mp = MeshingParameters { maxh: 0.5, ..MeshingParameters::default() };
    let mut mesh = Mesh::new();
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0);
    let coarse = volume(&mesh);
    let mut second = mesh.clone();
    sg.generate_second_order(&mut second);
    let mut checked = 0;
    for sel in second.surface_elements().iter().filter(|s| lateral_index(&second, s)) {
        assert_eq!(sel.np(), 6, "second-order triangles");
        for &p in &sel.pnums()[3..] {
            let r = radius(second.points()[p.idx().expect("p")].point());
            assert!((r - 1.0).abs() < 1e-8, "midpoint at radius {r}");
            checked += 1;
        }
    }
    assert!(checked > 30, "only {checked} midpoints");

    sg.uniform_refinement(&mut mesh);
    let mut on_surface = 0;
    for sel in mesh.surface_elements().iter().filter(|s| lateral_index(&mesh, s)) {
        for &p in sel.pnums() {
            let r = radius(mesh.points()[p.idx().expect("p")].point());
            assert!((r - 1.0).abs() < 1e-8, "refined point at radius {r}");
            on_surface += 1;
        }
    }
    assert!(on_surface > 100);
    let exact = 2.0 * std::f64::consts::PI;
    assert!((volume(&mesh) - exact).abs() < (coarse - exact).abs(), "refinement moves towards the cylinder");
}

/// A part used twice in an assembly: its body appears at both places, as
/// OpenCascade's reader puts it (translated, and turned a quarter about z).
#[test]
fn assemblies_place_their_parts() {
    use solidcore_step::write::product::{products, ExportBody, ExportProduct, Header};
    let part = unit_box(0.0);
    let body = ExportBody { name: "cube".into(), record: &part, color: None, faces: Vec::new(), layer: String::new() };
    // column-major: translation in the last column
    let shift = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [5., 0., 0., 1.]];
    let turn = [[0., 1., 0., 0.], [-1., 0., 0., 0.], [0., 0., 1., 0.], [0., 5., 0., 1.]];
    let prods = vec![
        ExportProduct {
            name: "assy".into(),
            bodies: Vec::new(),
            children: vec![(1, shift, "a".into()), (1, turn, "b".into())],
        },
        ExportProduct { name: "part".into(), bodies: vec![body], children: Vec::new() },
    ];
    let text = products(&prods, 0, &Header::default()).expect("write");
    let (sg, failures) = read_step_geometry(&text).expect("read");
    assert!(failures.is_empty(), "{failures:?}");
    assert_eq!(sg.geometry.solids.len(), 2, "one solid per use");
    let mut boxes: Vec<[f64; 6]> = sg
        .records
        .iter()
        .map(|r| {
            let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
            for v in &r.vertices {
                for c in 0..3 {
                    lo[c] = lo[c].min(v.point[c]);
                    hi[c] = hi[c].max(v.point[c]);
                }
            }
            [lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]]
        })
        .collect();
    boxes.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let want = [[-1., 5., 0., 0., 6., 1.], [5., 0., 0., 6., 1., 1.]];
    for (b, w) in boxes.iter().zip(want) {
        for (x, y) in b.iter().zip(w) {
            assert!((x - y).abs() < 1e-9, "placed box {b:?}, expected {w:?}");
        }
    }
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.5, ..MeshingParameters::default() };
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0);
    assert!((volume(&mesh) - 2.0).abs() < 1e-9, "volume {}", volume(&mesh));
}

/// Curving to order 3 (`BuildCurvedElements` on the geometry): inside the
/// curved lateral triangles the map stays close to the cylinder, much
/// closer than the straight triangles.
#[test]
fn curved_elements_follow_the_surface() {
    use netgen_meshing::curvedelems::{build_curved_elements, CurvedEvaluator};
    let sg = SolidGeometry::from_records(vec![record(|k| {
        api::create_cylinder(k, Vec3::new(0.0, 0.0, 0.0), 1.0, 2.0).expect("cylinder")
    })])
    .expect("geometry");
    let lateral = face_at(&sg, [1.0, 0.0, 1.0]).min(face_at(&sg, [-1.0, 0.0, 1.0]));
    let mp = MeshingParameters { maxh: 0.6, ..MeshingParameters::default() };
    let mut mesh = Mesh::new();
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0);
    let straight_error = |mesh: &Mesh| {
        let mut e = 0.0f64;
        for sel in mesh.surface_elements().iter().filter(|s| s.index().nr0() as usize == lateral) {
            let p: Vec<_> = sel.pnums()[..3].iter().map(|q| *mesh.points()[q.idx().expect("p")].point()).collect();
            let c = netgen_gprim::point::center3(&p[0], &p[1], &p[2]);
            e = e.max((radius(&c) - 1.0).abs());
        }
        e
    };
    let flat = straight_error(&mesh);
    build_curved_elements(&sg.geometry, &mut mesh, 3, false);
    let ev = CurvedEvaluator::new(&mesh);
    let mut curved = 0.0f64;
    for (sei, sel) in mesh.surface_elements().iter().enumerate() {
        if sel.index().nr0() as usize != lateral {
            continue;
        }
        for xi in [[1.0 / 3.0, 1.0 / 3.0], [0.2, 0.6], [0.6, 0.2]] {
            let (x, _) = ev.surface_transformation(sei, xi);
            curved = curved.max((radius(&x) - 1.0).abs());
        }
    }
    assert!(curved < flat / 20.0, "curved error {curved} vs straight {flat}");
}

fn boxr(x: [f64; 3], d: [f64; 3]) -> solidcore_record::brep::Brep {
    record(|k| api::create_box(k, Vec3::new(x[0], x[1], x[2]), d[0], d[1], d[2]).expect("box"))
}

/// A glued pair meshes conformingly: no point twice, two domains, the
/// common face between them.
fn check_glued(sg: &SolidGeometry, volume_exact: f64) {
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.3, ..MeshingParameters::default() };
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0, "meshing");
    assert!((volume(&mesh) - volume_exact).abs() < 1e-9, "volume {}", volume(&mesh));
    let mut keys: Vec<(i64, i64, i64)> = mesh
        .points()
        .iter()
        .map(|p| {
            let p = p.point();
            ((p[0] * 1e7).round() as i64, (p[1] * 1e7).round() as i64, (p[2] * 1e7).round() as i64)
        })
        .collect();
    keys.sort_unstable();
    let n = keys.len();
    keys.dedup();
    assert_eq!(keys.len(), n, "points at the same place: the interface is not shared");
    let interface = (0..mesh.nfd())
        .filter(|&k| {
            let fd = mesh.face_descriptor(FaceRegionIndex::from_usize(k)).expect("fd");
            fd.domain_in() > 0 && fd.domain_out() > 0
        })
        .count();
    assert!(interface >= 1, "no face between the two domains");
    let doms: std::collections::BTreeSet<i32> = mesh.volume_elements().iter().map(|e| e.index().nr1()).collect();
    assert_eq!(doms.len(), 2);
}

#[test]
fn glued_boxes_share_their_face() {
    let sg = SolidGeometry::glued(vec![boxr([0.; 3], [1.; 3]), boxr([1., 0., 0.], [1.; 3])]).expect("glue");
    assert_eq!(sg.geometry.solids.len(), 2);
    assert_eq!(sg.geometry.faces.len(), 11, "the common face once");
    check_glued(&sg, 2.0);
}

#[test]
fn glued_boxes_touching_partly() {
    let sg = SolidGeometry::glued(vec![boxr([0.; 3], [1.; 3]), boxr([1., 0.5, 0.], [1.; 3])]).expect("glue");
    check_glued(&sg, 2.0);
}

#[test]
fn sewing_and_healing_keep_a_good_solid() {
    let mut sg = SolidGeometry::from_records(vec![boxr([0.; 3], [1., 2., 3.])]).expect("geometry");
    assert!(sg.sew(1e-6).expect("sew"), "a box sews into a closed solid");
    assert_eq!(sg.heal().expect("heal"), 0, "nothing to heal");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.5, ..MeshingParameters::default() };
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0);
    assert!((volume(&mesh) - 6.0).abs() < 1e-9);
}

#[test]
fn glued_cylinder_on_a_box() {
    let cyl = record(|k| api::create_cylinder(k, Vec3::new(0.0, 0.0, 1.0), 0.5, 1.0).expect("cylinder"));
    let sg = SolidGeometry::glued(vec![boxr([-1., -1., 0.], [2., 2., 1.]), cyl]).expect("glue");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.3, ..MeshingParameters::default() };
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0, "meshing");
    let exact = 4.0 + std::f64::consts::PI * 0.25;
    assert!((volume(&mesh) - exact).abs() / exact < 0.02, "volume {}", volume(&mesh));
    check_glued(&sg, volume(&mesh));
}

/// 2D geometries of sheets: faces are domains, a sheet whose normal points
/// down is turned over, and the triangles run counterclockwise.
#[test]
fn sheets_mesh_in_2d() {
    let rect = record(|k| api::create_plane(k, Vec3::new(0.0, 0.0, 0.0), 2.0, 1.0).expect("plane"));
    let down = solidcore_ops::surface::reverse_sheet(&rect).expect("turn over").0;
    for (name, rec) in [("up", rect), ("down", down)] {
        let sg = SolidGeometry::from_records_2d(vec![rec]).expect("geometry");
        assert_eq!(sg.geometry.dimension, 2);
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { maxh: 0.2, ..MeshingParameters::default() };
        assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0, "{name}");
        assert_eq!(mesh.dimension(), 2, "{name}");
        let mut area = 0.0;
        for sel in mesh.surface_elements() {
            let p: Vec<_> = sel.pnums()[..3].iter().map(|q| *mesh.points()[q.idx().expect("p")].point()).collect();
            let a = 0.5 * ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]));
            assert!(a > 0.0, "{name}: clockwise triangle");
            area += a;
        }
        assert!((area - 2.0).abs() < 1e-9, "{name}: area {area}");
        for seg in mesh.segments() {
            let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
            assert!(ed.domain_in() == 1 || ed.domain_out() == 1, "{name}: boundary segment without the face");
        }
    }
    let disc = record(|k| api::create_planar_circle(k, Vec3::new(0.0, 0.0, 0.0), 1.0).expect("disc"));
    let sg = SolidGeometry::from_records_2d(vec![disc]).expect("geometry");
    let mut mesh = Mesh::new();
    let mp = MeshingParameters { maxh: 0.2, ..MeshingParameters::default() };
    assert_eq!(sg.generate_mesh(&mut mesh, &mp), 0, "disc");
    let n = mesh.surface_elements().len();
    assert!(n > 50, "disc triangles {n}");
}

/// The entity `#n` of a STEP file: its type name, e.g. `ADVANCED_FACE`.
fn entity_type(text: &str, n: u64) -> &str {
    let head = format!("#{n}");
    text.split(';')
        .map(str::trim)
        .find_map(|item| {
            let rest = item.strip_prefix(&head)?.trim_start();
            let rest = rest.strip_prefix('=')?.trim_start();
            rest.split('(').next()
        })
        .unwrap_or_else(|| panic!("no entity #{n}"))
        .trim()
}

/// Every face of a read part names the STEP face it was read from, once:
/// what a caller needs to match the faces to another reader's.
#[test]
fn step_faces_name_their_entities() {
    let text = SolidGeometry::from_records(vec![unit_box(0.0)]).expect("geometry").to_step().expect("write");
    let read = read_step_traced(&text).expect("read");
    assert!(read.failures.is_empty(), "{:?}", read.failures);
    assert_eq!(read.face_entities.len(), read.geometry.geometry.faces.len());
    let mut ids: Vec<u64> = read.face_entities.iter().map(|id| id.expect("face entity")).collect();
    for &id in &ids {
        assert_eq!(entity_type(&text, id), "ADVANCED_FACE", "#{id}");
    }
    ids.sort_unstable();
    ids.dedup();
    assert_eq!(ids.len(), 6, "one entity per face");
}

/// A part placed twice: each of its STEP faces becomes two faces of the
/// geometry, one per place.
#[test]
fn placed_parts_name_their_faces_once_per_place() {
    use solidcore_step::write::product::{products, ExportBody, ExportProduct, Header};
    let part = unit_box(0.0);
    let body = ExportBody { name: "cube".into(), record: &part, color: None, faces: Vec::new(), layer: String::new() };
    let shift = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [5., 0., 0., 1.]];
    let turn = [[0., 1., 0., 0.], [-1., 0., 0., 0.], [0., 0., 1., 0.], [0., 5., 0., 1.]];
    let prods = vec![
        ExportProduct {
            name: "assy".into(),
            bodies: Vec::new(),
            children: vec![(1, shift, "a".into()), (1, turn, "b".into())],
        },
        ExportProduct { name: "part".into(), bodies: vec![body], children: Vec::new() },
    ];
    let text = products(&prods, 0, &Header::default()).expect("write");
    let read = read_step_traced(&text).expect("read");
    assert_eq!(read.face_entities.len(), 12);
    let mut ids: Vec<u64> = read.face_entities.iter().map(|id| id.expect("face entity")).collect();
    ids.sort_unstable();
    for pair in ids.chunks(2) {
        assert_eq!(pair[0], pair[1], "each face entity twice: {ids:?}");
        assert_eq!(entity_type(&text, pair[0]), "ADVANCED_FACE");
    }
}
