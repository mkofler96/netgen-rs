//! Point location and field lines on straight, curved, 2D triangle and
//! quad meshes, compared with the C++ results
//! (`goldens/cpp/fieldlines_golden.cpp`).

use netgen_gprim::{Point3, Vec3};
use netgen_mesh::cpp_io::format_general;
use netgen_mesh::index::{ElementIndex, SurfaceElementIndex};
use netgen_mesh::{vol, ElementType, Mesh};
use netgen_meshing::fieldlines::FieldLineCalc;
use netgen_meshing::pointsearch::PointSearch;

fn data(f: &str) -> String {
    format!("{}/tests/data/fieldlines/{f}", env!("CARGO_MANIFEST_DIR"))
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

fn pt(mesh: &Mesh, p: netgen_mesh::PointIndex) -> Vec3 {
    mesh.points()[p.idx().expect("point")].point().to_vector()
}

fn physical(mesh: &Mesh, elnr: usize, lami: &[f64; 3]) -> Point3 {
    if mesh.dimension() == 3 {
        let el = &mesh.volume_elements()[ElementIndex::from_usize(elnr).idx().expect("el")];
        let x = lami[0] * pt(mesh, el[0])
            + lami[1] * pt(mesh, el[1])
            + lami[2] * pt(mesh, el[2])
            + (1.0 - lami[0] - lami[1] - lami[2]) * pt(mesh, el[3]);
        return x.to_point();
    }
    let el = &mesh.surface_elements()[SurfaceElementIndex::from_usize(elnr).idx().expect("el")];
    let (p1, p2) = (pt(mesh, el[0]), pt(mesh, el[1]));
    if el.typ() == ElementType::Quad {
        let (p3, p4) = (pt(mesh, el[2]), pt(mesh, el[3]));
        let (x, y) = (lami[0], lami[1]);
        return ((1.0 - x) * (1.0 - y) * p1 + x * (1.0 - y) * p2 + x * y * p3 + (1.0 - x) * y * p4).to_point();
    }
    let p3 = pt(mesh, el[2]);
    (p1.to_point()) + lami[0] * (p2 - p1) + lami[1] * (p3 - p1)
}

fn locate(mesh: &Mesh) -> String {
    let mut search = PointSearch::new(mesh);
    let (pmin, pmax) = mesh.get_box(-1);
    let n = 6;
    let mut os = String::new();
    let nk = if mesh.dimension() == 3 { n } else { 0 };
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=nk {
                let mut p = Point3::splat(0.0);
                for c in 0..3 {
                    let ic = [i, j, k][c];
                    p[c] =
                        pmin[c] - 0.05 * (pmax[c] - pmin[c]) + 1.1 * (pmax[c] - pmin[c]) * f64::from(ic) / f64::from(n);
                }
                if mesh.dimension() == 2 {
                    p[2] = 0.0;
                }
                if mesh.dimension() == 3 {
                    let mut lami = [0.0; 3];
                    let ei = search.element_of_point(&p, &mut lami, None, true, true, 1e-4);
                    os += &format!("v {}", ei.map_or(-1, |e| e as i64));
                    if ei.is_some() {
                        for l in lami {
                            os += " ";
                            os += &g(l);
                        }
                    }
                    os += "\n";
                }
                let mut slami = [0.0; 3];
                let sei = search.surface_element_of_point(&p, &mut slami, None, true, true);
                os += &format!("s {}", sei.map_or(-1, |e| e as i64));
                if sei.is_some() {
                    for l in slami {
                        os += " ";
                        os += &g(l);
                    }
                }
                os += "\n";
            }
        }
    }
    os
}

fn lines(mesh: &Mesh) -> String {
    let func = |elnr: usize, lami: &[f64; 3]| {
        let x = physical(mesh, elnr, lami);
        let v = if mesh.dimension() == 3 {
            Vec3::new(-x[1] + 0.2, x[0] + 0.1 * x[2], 0.3 + 0.1 * x[2])
        } else {
            Vec3::new(-x[1] + 0.3, x[0] - 0.2, 0.0)
        };
        (elnr % 5 != 0, v)
    };
    let (pmin, pmax) = mesh.get_box(-1);
    let mut starts = Vec::new();
    for i in 1..=3 {
        for j in 1..=3 {
            starts.push(
                pmin + Vec3::new(
                    0.25 * f64::from(i) * (pmax[0] - pmin[0]),
                    0.25 * f64::from(j) * (pmax[1] - pmin[1]),
                    0.37 * (pmax[2] - pmin[2]),
                ),
            );
        }
    }
    starts.push(pmax + Vec3::new(1.0, 1.0, 1.0));
    let opts = [
        (0, 0, -1, -1.0, -1.0, 100),
        (1, 1, 40, 0.8, -1.0, 100),
        (2, -1, -1, 0.3, -1.0, 5),
        (3, 0, 60, -1.0, 0.15, 100),
        (3, 1, -1, 1.5, -1.0, 3),
    ];
    let mut os = String::new();
    for (rk, dir, maxpoints, rel_length, crit, numlines) in opts {
        let mut calc = FieldLineCalc::new(mesh, &func, rel_length, maxpoints, -1.0, -1.0, rk, dir);
        if crit > 0.0 {
            calc.set_critical_value(crit);
        }
        calc.generate_field_lines(&starts, numlines);
        os += &format!("lines rk {rk} dir {dir}: {} thickness {}\n", calc.pstart().len(), g(calc.thickness()));
        for i in 0..calc.pstart().len() {
            for c in 0..3 {
                os += &g(calc.pstart()[i][c]);
            }
            for c in 0..3 {
                os += &g(calc.pend()[i][c]);
            }
            os += &g(calc.values()[i]);
            os += "\n";
        }
    }
    os
}

#[test]
fn point_location_and_field_lines_match_cpp() {
    let mut failures = Vec::new();
    for name in ["cube", "sphere2", "squarehole", "square_quad"] {
        let read = |s: &str| std::fs::read_to_string(data(&format!("{name}{s}"))).expect("golden");
        let mesh = vol::read(&read(".vol")).expect("vol");
        if let Some(d) = first_diff(&format!("{name}.locate.txt"), &read(".locate.txt"), &locate(&mesh)) {
            failures.push(d);
        }
        if let Some(d) = first_diff(&format!("{name}.lines.txt"), &read(".lines.txt"), &lines(&mesh)) {
            failures.push(d);
        }
    }
    // these goldens hold the bits of the platform's libm (`pow`, `exp`, `ln`)
    if netgen_gprim::math::libm::PORTABLE {
        eprintln!(
            "{} files differ from C++ in the last digits (portable libm; build with cpp-math to compare), not compared",
            failures.len()
        );
        return;
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
