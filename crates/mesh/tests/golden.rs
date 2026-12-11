//! Replays the `.vol` goldens written by `goldens/cpp/mesh_golden.cpp`.
//!
//! For each case `<case>.vol` the C++ build recorded the state of the loaded
//! mesh (`<case>.dump`) and what `Mesh::Save` writes for it
//! (`<case>.resave.vol`). The Rust port must reproduce both exactly.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use netgen_mesh::{vol, Mesh};

fn d(o: &mut String, x: f64) {
    let _ = write!(o, " {:016x}", x.to_bits());
}

fn i(o: &mut String, x: impl Into<i64>) {
    let _ = write!(o, " {}", x.into());
}

fn n(o: &mut String, s: &str) {
    let _ = write!(o, " {}:{}", s.len(), s);
}

/// The same dump as `Dump()` in the generator.
fn dump(mesh: &Mesh) -> String {
    let mut o = String::new();
    let o = &mut o;
    let _ = write!(o, "dimension");
    i(o, mesh.dimension());
    let _ = write!(o, " geomtype");
    i(o, mesh.geomtype.0);
    o.push('\n');

    let _ = write!(o, "points");
    i(o, mesh.points().len() as i64);
    o.push('\n');
    for p in mesh.points() {
        o.push('p');
        for k in 0..3 {
            d(o, p[k]);
        }
        i(o, p.layer());
        i(o, p.typ() as u8);
        d(o, p.singularity());
        o.push('\n');
    }

    let _ = write!(o, "facedescriptors");
    i(o, mesh.nfd() as i64);
    o.push('\n');
    for fd in mesh.face_descriptors() {
        o.push_str("fd");
        for v in [fd.surfnr(), fd.domain_in(), fd.domain_out(), fd.tlosurface(), fd.bcproperty()] {
            i(o, v);
        }
        for k in 0..4 {
            d(o, fd.surfcolour()[k]);
        }
        i(o, fd.name.is_set());
        n(o, fd.name.get());
        d(o, fd.domain_in_singular());
        d(o, fd.domain_out_singular());
        i(o, fd.first_element().nr0());
        o.push('\n');
    }

    let _ = write!(o, "surfaceelements");
    i(o, mesh.surface_elements().len() as i64);
    o.push('\n');
    for el in mesh.surface_elements() {
        o.push_str("se");
        i(o, el.typ() as u8);
        i(o, el.np() as i64);
        for p in el.pnums() {
            i(o, p.nr1());
        }
        i(o, el.index().nr1());
        i(o, el.is_curved());
        i(o, el.refinement_flag());
        i(o, el.flags.visible);
        i(o, el.flags.deleted);
        i(o, el.flags.badel);
        i(o, el.flags.strongrefflag);
        i(o, el.newest_vertex());
        i(o, el.next_element().nr0());
        for g in el.geominfo() {
            i(o, g.trignum);
            d(o, g.u);
            d(o, g.v);
        }
        o.push('\n');
    }

    let _ = write!(o, "volumeelements");
    i(o, mesh.volume_elements().len() as i64);
    o.push('\n');
    for el in mesh.volume_elements() {
        o.push_str("ve");
        i(o, el.typ() as u8);
        i(o, el.np() as i64);
        for p in el.pnums() {
            i(o, p.nr1());
        }
        i(o, el.index().nr1());
        i(o, el.is_curved());
        i(o, el.refinement_flag());
        i(o, el.newest_vertex());
        let f = el.flags;
        for b in [f.marked, f.badel, f.reverse, f.illegal, f.illegal_valid, f.strongrefflag, f.deleted, f.fixed] {
            i(o, b);
        }
        o.push('\n');
    }

    let _ = write!(o, "segments");
    i(o, mesh.segments().len() as i64);
    o.push('\n');
    for seg in mesh.segments() {
        o.push_str("seg");
        for k in 0..3 {
            i(o, seg[k].nr1());
        }
        i(o, seg.index().nr1());
        for k in 0..2 {
            let g = seg.epgeominfo(k);
            i(o, g.gi.trignum);
            d(o, g.gi.u);
            d(o, g.gi.v);
            d(o, g.dist);
        }
        o.push('\n');
    }

    let _ = write!(o, "pointelements");
    i(o, mesh.pointelements.len() as i64);
    o.push('\n');
    for pel in &mesh.pointelements {
        o.push_str("pe");
        i(o, pel.pnum.nr1());
        i(o, pel.index.nr1());
        n(o, &pel.name);
        o.push('\n');
    }

    let _ = write!(o, "edgedescriptors");
    i(o, mesh.edge_descriptors().len() as i64);
    o.push('\n');
    for ed in mesh.edge_descriptors() {
        o.push_str("ed");
        i(o, ed.edgenr());
        i(o, ed.surfnr(0));
        i(o, ed.surfnr(1));
        d(o, ed.sing_edge_left());
        d(o, ed.sing_edge_right());
        i(o, ed.tlosurface());
        i(o, ed.domain_in());
        i(o, ed.domain_out());
        i(o, ed.index().nr1());
        i(o, ed.name.is_set());
        n(o, ed.name.get());
        o.push('\n');
    }

    let _ = write!(o, "volumeregions");
    i(o, mesh.volume_regions().len() as i64);
    o.push('\n');
    for r in mesh.volume_regions() {
        o.push_str("vr");
        i(o, r.name.is_set());
        n(o, r.name.get());
        o.push('\n');
    }
    let _ = write!(o, "vertexregions");
    i(o, mesh.vertex_regions().len() as i64);
    o.push('\n');
    for r in mesh.vertex_regions() {
        o.push_str("pr");
        i(o, r.name.is_set());
        n(o, r.name.get());
        o.push('\n');
    }

    let ident = mesh.identifications();
    let _ = write!(o, "identifications");
    i(o, ident.max_nr());
    o.push('\n');
    for ([a, b], nr) in ident.pair_numbers() {
        o.push_str("ip");
        i(o, a.nr1());
        i(o, b.nr1());
        i(o, nr);
        o.push('\n');
    }
    for ([a, b], nr) in ident.all_pairs() {
        o.push_str("ipn");
        i(o, a.nr1());
        i(o, b.nr1());
        i(o, nr);
        i(o, 1); // the table's value is always 1
        o.push('\n');
    }
    for k in 1..=ident.max_nr() + 1 {
        o.push_str("it");
        i(o, k);
        i(o, ident.typ(k).0);
        n(o, ident.name(k));
        o.push('\n');
    }
    o.clone()
}

fn first_difference(what: &str, case: &str, expected: &str, actual: &str) -> Option<String> {
    if expected == actual {
        return None;
    }
    let (mut e, mut a) = (expected.lines(), actual.lines());
    for line in 1.. {
        match (e.next(), a.next()) {
            (Some(x), Some(y)) if x == y => continue,
            (x, y) => {
                return Some(format!(
                    "{case}: {what} differs at line {line}\n  C++:  {}\n  Rust: {}",
                    x.unwrap_or("<end>"),
                    y.unwrap_or("<end>")
                ))
            }
        }
    }
    unreachable!()
}

fn cases() -> Vec<PathBuf> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/vol");
    let mut v: Vec<PathBuf> = std::fs::read_dir(&dir)
        .expect("golden directory")
        .map(|e| e.expect("dir entry").path())
        .filter(|p| p.extension().is_some_and(|e| e == "vol") && !p.to_string_lossy().ends_with(".resave.vol"))
        .collect();
    v.sort();
    v
}

#[test]
fn vol_files_match_cpp() {
    let cases = cases();
    assert!(cases.len() >= 40, "only {} golden cases found", cases.len());
    let mut failures = Vec::new();
    for input in &cases {
        let case = input.file_stem().and_then(|s| s.to_str()).expect("case name").to_owned();
        let read = |ext: &str| std::fs::read_to_string(input.with_extension(ext)).expect("golden file");
        let (expected_dump, expected_vol) = (read("dump"), read("resave.vol"));

        let mesh = match Mesh::from_vol_str(&read("vol")) {
            Ok(m) => m,
            Err(e) => {
                failures.push(format!("{case}: load failed: {e}"));
                continue;
            }
        };
        failures.extend(first_difference("state after load", &case, &expected_dump, &dump(&mesh)));

        let version =
            expected_vol.lines().next().and_then(|l| l.strip_prefix("# Generated by NETGEN ")).expect("header");
        failures.extend(first_difference(".vol output", &case, &expected_vol, &vol::write(&mesh, version)));
    }
    assert!(failures.is_empty(), "{} of {} cases differ:\n{}", failures.len(), cases.len(), failures.join("\n"));
}

/// Edge descriptor and identification names are read as single tokens, so
/// upstream's format only round-trips meshes whose names are single words.
fn names_are_tokens(mesh: &Mesh) -> bool {
    let token = |s: &str| !s.is_empty() && !s.contains(char::is_whitespace);
    let ident = mesh.identifications();
    mesh.edge_descriptors().iter().all(|ed| token(ed.name.get()))
        && (1..=ident.max_nr()).all(|k| ident.name(k).is_empty() || token(ident.name(k)))
}

/// Our own output reads back to the same elements, and settles after one
/// more load/save. (Upstream's format is not idempotent after a single
/// round either: loading sets the name "default" on face descriptors with
/// elements, which changes whether `bcnames` are written.)
#[test]
fn own_output_round_trips() {
    let mut tested = 0;
    for input in cases() {
        let mesh = Mesh::from_vol_str(&std::fs::read_to_string(&input).expect("golden")).expect("load");
        if !names_are_tokens(&mesh) {
            continue;
        }
        let ctx = input.display();
        let t1 = mesh.to_vol_string();
        let m2 = Mesh::from_vol_str(&t1).unwrap_or_else(|e| panic!("reload {ctx}: {e}"));
        assert_eq!(m2.points().len(), mesh.points().len(), "{ctx}");
        let pn = |m: &Mesh| -> Vec<Vec<i32>> {
            let s = m.surface_elements().iter().map(|e| e.pnums().iter().map(|p| p.nr1()).collect());
            let v = m.volume_elements().iter().map(|e| e.pnums().iter().map(|p| p.nr1()).collect());
            let g = m.segments().iter().map(|e| e.pnums().iter().map(|p| p.nr1()).collect());
            s.chain(v).chain(g).collect()
        };
        assert_eq!(pn(&m2), pn(&mesh), "{ctx}");
        let t2 = m2.to_vol_string();
        let t3 = Mesh::from_vol_str(&t2).expect("reload").to_vol_string();
        assert_eq!(t3, t2, "{ctx}");
        tested += 1;
    }
    assert!(tested >= 20, "only {tested} cases round-tripped");
}
