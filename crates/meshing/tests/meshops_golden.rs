//! Mesh-wide analysis and editing (`meshclass.cpp`: `AverageH`,
//! `Pure*Mesh`, `CalcTotalBad`, `CalcMinMaxAngle`, `CheckVolumeMesh`,
//! `ElementError`, `Split2Tets`, `SurfaceMeshOrientation`,
//! `SplitIntoParts`, `GetSubMesh`, `IdentifyPeriodicBoundaries`,
//! `ConsistentIdentificationOrdering`, `GetRegionIncidence`) on a hand-built
//! hex/pyramid grid, a prism layer mesh and a tet mesh, compared with the
//! C++ results (`goldens/cpp/meshops_golden.cpp`).

use netgen_gprim::{Point3, Transformation, Vec3};
use netgen_mesh::cpp_io::format_general;
use netgen_mesh::index::{FaceRegionIndex, PointIndex, VolumeRegionIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::{vol, Element, Element2d, ElementType, Mesh};
use netgen_meshing::meshops::*;
use netgen_meshing::params::MeshingParameters;

fn crates(f: &str) -> String {
    format!("{}/../{f}", env!("CARGO_MANIFEST_DIR"))
}

fn data(f: &str) -> String {
    format!("{}/tests/data/meshops/{f}", env!("CARGO_MANIFEST_DIR"))
}

fn g(v: f64) -> String {
    format_general(v, 17, false)
}

fn p(i: i32, j: i32, k: i32) -> PointIndex {
    PointIndex::from_nr0(i + 3 * j + 9 * k)
}

fn build_grid() -> Mesh {
    let mut mesh = Mesh::new();
    mesh.set_dimension(3);
    for k in 0..=2 {
        for j in 0..=2 {
            for i in 0..=2 {
                mesh.add_point(Point3::new(
                    f64::from(i) + 0.05 * f64::from((j + 2 * k) % 3),
                    f64::from(j) + 0.04 * f64::from(k % 2),
                    f64::from(k) + 0.02 * f64::from(j % 2),
                ));
            }
        }
    }
    let center = mesh.add_point(Point3::new(1.5, 1.5, 1.5));
    const HEXFACES: [[usize; 4]; 6] =
        [[0, 1, 2, 3], [4, 7, 6, 5], [0, 4, 5, 1], [1, 5, 6, 2], [2, 6, 7, 3], [3, 7, 4, 0]];
    for ck in 0..2 {
        for cj in 0..2 {
            for ci in 0..2 {
                let q = [
                    p(ci, cj, ck),
                    p(ci + 1, cj, ck),
                    p(ci + 1, cj + 1, ck),
                    p(ci, cj + 1, ck),
                    p(ci, cj, ck + 1),
                    p(ci + 1, cj, ck + 1),
                    p(ci + 1, cj + 1, ck + 1),
                    p(ci, cj + 1, ck + 1),
                ];
                let index = VolumeRegionIndex::from_nr1(ck + 1);
                if (ci, cj, ck) == (1, 1, 1) {
                    for f in HEXFACES {
                        let mut el = Element::new(ElementType::Pyramid).expect("pyramid");
                        for l in 0..4 {
                            el.pnums_mut()[l] = q[f[l]];
                        }
                        el.pnums_mut()[4] = center;
                        el.set_index(index);
                        mesh.add_volume_element(el);
                    }
                } else {
                    let mut el = Element::new(ElementType::Hex).expect("hex");
                    el.pnums_mut().copy_from_slice(&q);
                    el.set_index(index);
                    mesh.add_volume_element(el);
                }
            }
        }
    }
    let names = ["left", "right", "front", "back", "bottom", "top", "interface"];
    let domin = [1, 1, 1, 1, 1, 2, 1];
    let domout = [0, 0, 0, 0, 0, 0, 2];
    for f in 0..7 {
        mesh.add_face_descriptor(FaceRegion::new(f as i32 + 1, domin[f], domout[f], 0));
        mesh.set_bc_name(f as i32, names[f]);
    }
    let mut quad = |a, b, c, d, fd: i32| {
        let mut el = Element2d::quad([a, b, c, d]);
        el.set_index(FaceRegionIndex::from_nr1(fd));
        mesh.add_surface_element(el);
    };
    for s in 0..2 {
        for t in 0..2 {
            quad(p(0, s, t), p(0, s, t + 1), p(0, s + 1, t + 1), p(0, s + 1, t), 1);
            quad(p(2, s, t), p(2, s + 1, t), p(2, s + 1, t + 1), p(2, s, t + 1), 2);
            quad(p(s, 0, t), p(s + 1, 0, t), p(s + 1, 0, t + 1), p(s, 0, t + 1), 3);
            quad(p(s, 2, t), p(s, 2, t + 1), p(s + 1, 2, t + 1), p(s + 1, 2, t), 4);
            quad(p(s, t, 0), p(s, t + 1, 0), p(s + 1, t + 1, 0), p(s + 1, t, 0), 5);
            quad(p(s, t, 2), p(s + 1, t, 2), p(s + 1, t + 1, 2), p(s, t + 1, 2), 6);
            quad(p(s, t, 1), p(s + 1, t, 1), p(s + 1, t + 1, 1), p(s, t + 1, 1), 7);
        }
    }
    mesh.set_material(1, "lower");
    mesh.set_material(2, "upper");
    mesh
}

fn incidence(os: &mut String, mesh: &mut Mesh) {
    mesh.update_topology();
    let inc = region_incidence(mesh);
    for i in 0..4 {
        for j in 0..4 {
            if i != j {
                *os += &format!("incidence {i} {j}\n");
                for row in &inc[i][j] {
                    for r in row {
                        *os += &format!("{r} ");
                    }
                    *os += "\n";
                }
            }
        }
    }
}

fn quality(os: &mut String, mesh: &mut Mesh) {
    let mut mp = MeshingParameters::default();
    *os += &format!(
        "puretet {} puretrig {} {}\n",
        i32::from(pure_tet_mesh(mesh)),
        i32::from(pure_trig_mesh(mesh, 0)),
        i32::from(pure_trig_mesh(mesh, 5))
    );
    *os += &format!("averageh {} {}\n", g(average_h(mesh, 0)), g(average_h(mesh, 5)));
    if mesh.volume_elements().is_empty() {
        return;
    }
    *os += &format!("totalbad {}\n", g(calc_total_bad(mesh, &mp).0));
    for mpow in [2, 3] {
        mp.opterrpow = f64::from(mpow);
        *os += &format!("totalbad{mpow} {}\n", g(calc_total_bad(mesh, &mp).0));
    }
    mp.opterrpow = 1.0;
    mesh.calc_surfaces_of_node();
    let ret = calc_min_max_angle(mesh, 150.0);
    *os += &format!("minmaxangle {} {} {} {}\nbad", g(ret[0]), g(ret[1]), g(ret[2]), g(ret[3]));
    let bad = |mesh: &Mesh| {
        mesh.volume_elements()
            .iter()
            .enumerate()
            .filter(|(_, el)| el.flags.badel)
            .map(|(i, _)| format!(" {i}"))
            .collect::<String>()
    };
    *os += &bad(mesh);
    check_volume_mesh(mesh);
    *os += "\nnegative";
    *os += &bad(mesh);
    *os += "\nelementerror";
    if pure_tet_mesh(mesh) {
        for i in 1..=mesh.volume_elements().len().min(5) {
            *os += &format!(" {}", g(element_error(mesh, i as i32, &mp)));
        }
    }
    *os += "\n";
}

struct Checker {
    version: String,
    failures: Vec<String>,
}

impl Checker {
    fn cmp(&mut self, file: &str, got: &str) {
        let expected = std::fs::read_to_string(data(file)).expect("golden");
        if expected == got {
            return;
        }
        let el: Vec<&str> = expected.lines().collect();
        let gl: Vec<&str> = got.lines().collect();
        let i = el.iter().zip(&gl).position(|(a, b)| a != b).unwrap_or(el.len().min(gl.len()));
        self.failures.push(format!(
            "{file}: {} vs {} lines, first diff at line {}:\n  cpp  {}\n  rust {}",
            el.len(),
            gl.len(),
            i + 1,
            el.get(i).unwrap_or(&"<eof>"),
            gl.get(i).unwrap_or(&"<eof>")
        ));
    }

    fn vol(&mut self, file: &str, mesh: &Mesh) {
        let got = vol::write(mesh, &self.version);
        self.cmp(file, &got);
    }
}

#[test]
fn meshops_match_cpp() {
    let expected = std::fs::read_to_string(data("grid.vol")).expect("golden");
    let version = expected.lines().next().and_then(|l| l.strip_prefix("# Generated by NETGEN ")).expect("header");
    let mut c = Checker { version: version.to_owned(), failures: Vec::new() };
    {
        let mut mesh = build_grid();
        c.vol("grid.vol", &mesh);
        let mut os = String::new();
        quality(&mut os, &mut mesh);
        incidence(&mut os, &mut mesh);
        c.cmp("grid.txt", &os);
    }
    {
        let mut mesh = build_grid();
        split2tets(&mut mesh);
        c.vol("grid_tets.vol", &mesh);
        let mut os = String::new();
        quality(&mut os, &mut mesh);
        c.cmp("grid_tets.txt", &os);
        for (i, el) in mesh.surface_elements_raw_mut().iter_mut().enumerate() {
            if i % 3 == 1 {
                el.pnums_mut().swap(1, 2);
            }
        }
        surface_mesh_orientation(&mut mesh);
        c.vol("grid_orient.vol", &mesh);
    }
    {
        let mut mesh = build_grid();
        split_into_parts(&mut mesh);
        c.vol("grid_parts.vol", &mesh);
    }
    {
        let mesh = build_grid();
        c.vol("grid_sub.vol", &get_sub_mesh(&mesh, "upper", "bottom|left").expect("regex"));
        c.vol("grid_sub2.vol", &get_sub_mesh(&mesh, "lower", "").expect("regex"));
    }
    {
        let mut mesh = build_grid();
        let trans = Transformation::translation(Vec3::new(2.0, 0.0, 0.0));
        let nr = identify_periodic_boundaries(&mut mesh, "periodic", "left", &trans, -1.0).expect("periodic");
        c.cmp("grid_periodic.txt", &format!("nr {nr}\n"));
        c.vol("grid_periodic.vol", &mesh);
        consistent_identification_ordering(&mut mesh);
        c.vol("grid_ordered.vol", &mesh);
    }
    {
        // periodic in x, close surfaces in z: points get renumbered
        use netgen_mesh::identifications::IdType;
        let mut mesh = build_grid();
        let id = mesh.identifications_mut();
        let (nrp, nrc) = (id.nr_of_name("px"), id.nr_of_name("cz"));
        id.set_type(nrp, IdType::PERIODIC);
        id.set_type(nrc, IdType::CLOSESURFACES);
        for s in 0..=2 {
            for t in 0..=2 {
                id.add(p(2, s, t), p(0, s, t), nrp);
                id.add(p(t, s, 2), p(t, s, 0), nrc);
            }
        }
        consistent_identification_ordering(&mut mesh);
        c.vol("grid_ordered2.vol", &mesh);
    }
    for (name, file) in [
        ("cube", crates("meshing/tests/data/fieldlines/cube.vol")),
        ("closelayer", crates("nglib/tests/data/topology/closelayer.vol")),
    ] {
        let mut mesh = Mesh::load_vol(&file).expect("vol");
        let mut os = String::new();
        quality(&mut os, &mut mesh);
        incidence(&mut os, &mut mesh);
        if !pure_tet_mesh(&mesh) {
            split2tets(&mut mesh);
            c.vol(&format!("{name}_tets.vol"), &mesh);
            quality(&mut os, &mut mesh);
        }
        c.cmp(&format!("{name}.txt"), &os);
    }
    {
        // second order by hand, boundary midpoints pushed out, then repaired
        use netgen_meshing::secondorder::validate_second_order;
        use std::collections::{BTreeSet, HashMap};
        let mut mesh = Mesh::load_vol(crates("meshing/tests/data/fieldlines/cube.vol")).expect("vol");
        let mut mids: HashMap<(i32, i32), PointIndex> = HashMap::new();
        let mut mid = |mesh: &mut Mesh, a: PointIndex, b: PointIndex| {
            let key = (a.nr0().min(b.nr0()), a.nr0().max(b.nr0()));
            if let Some(&pi) = mids.get(&key) {
                return pi;
            }
            let c = netgen_gprim::point::center2(
                mesh.points()[a.idx().expect("p")].point(),
                mesh.points()[b.idx().expect("p")].point(),
            );
            let pi = mesh.add_point(c);
            mids.insert(key, pi);
            pi
        };
        const TETEDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
        for i in 0..mesh.volume_elements().len() {
            let el = mesh.volume_elements()[i];
            let mut nel = Element::new(ElementType::Tet10).expect("tet10");
            nel.pnums_mut()[..4].copy_from_slice(&el.pnums()[..4]);
            for (j, e) in TETEDGES.iter().enumerate() {
                nel.pnums_mut()[4 + j] = mid(&mut mesh, el.pnums()[e[0]], el.pnums()[e[1]]);
            }
            nel.set_index(el.index());
            mesh.set_volume_element(netgen_mesh::index::ElementIndex::from_usize(i), nel);
        }
        const TRIGEDGES: [[usize; 2]; 3] = [[1, 2], [0, 2], [0, 1]];
        let mut boundmid = BTreeSet::new();
        for i in 0..mesh.surface_elements().len() {
            let el = mesh.surface_elements()[i];
            let mut nel = Element2d::from_np(6).expect("trig6");
            nel.pnums_mut()[..3].copy_from_slice(&el.pnums()[..3]);
            for (j, e) in TRIGEDGES.iter().enumerate() {
                let m = mid(&mut mesh, el.pnums()[e[0]], el.pnums()[e[1]]);
                nel.pnums_mut()[3 + j] = m;
                boundmid.insert(m.nr0());
            }
            nel.set_index(el.index());
            mesh.set_surface_element(netgen_mesh::index::SurfaceElementIndex::from_usize(i), nel);
        }
        let mut nbound = 0;
        for &pi in &boundmid {
            if pi % 3 == 0 {
                nbound += 1;
                let c = mesh.points_mut()[pi as usize].coords_mut();
                c[0] += 0.4;
                c[1] -= 0.25;
            }
        }
        mesh.compute_nvertices();
        let wrong = |mesh: &Mesh| {
            mesh.volume_elements().iter().filter(|el| el.calc_jacobian_badness(mesh.points()) > 1e10).count()
        };
        let mut os = format!("moved {nbound} wrong {}\n", wrong(&mesh));
        validate_second_order(&mut mesh);
        os += "bad";
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            if el.flags.badel {
                os += &format!(" {i}");
            }
        }
        os += &format!("\nwrong {}\n", wrong(&mesh));
        c.cmp("cube_second.txt", &os);
        c.vol("cube_second.vol", &mesh);
    }
    assert!(c.failures.is_empty(), "{} problems:\n{}", c.failures.len(), c.failures.join("\n"));
}
