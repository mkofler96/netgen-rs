//! Meshes written in each user format, compared with the files the C++
//! writers produce (`goldens/cpp/interface_golden.cpp`).

use std::path::{Path, PathBuf};

use netgen_interface::{quoted, write_formats, WriteOptions};
use netgen_mesh::Mesh;

fn data(f: &str) -> PathBuf {
    PathBuf::from(format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR")))
}

/// The directory name of a format, like the generator's `Slug`.
fn slug(format: &str) -> String {
    let mut s = String::new();
    for c in format.chars() {
        if c.is_ascii_alphanumeric() {
            s.push(c.to_ascii_lowercase());
        } else if !s.is_empty() && !s.ends_with('_') {
            s.push('_');
        }
    }
    while s.ends_with('_') {
        s.pop();
    }
    s
}

fn files(dir: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).expect("read dir") {
            let p = e.expect("entry").path();
            if p.is_dir() {
                stack.push(p);
            } else {
                out.push(p.strip_prefix(dir).expect("prefix").to_path_buf());
            }
        }
    }
    out.sort();
    out
}

fn first_diff(name: &str, expected: &str, got: &str) -> Option<String> {
    if expected == got {
        return None;
    }
    let el: Vec<&str> = expected.lines().collect();
    let gl: Vec<&str> = got.lines().collect();
    let i = el.iter().zip(&gl).position(|(a, b)| a != b).unwrap_or(el.len().min(gl.len()));
    Some(format!(
        "{name}: {} vs {} lines, first diff at line {}:\n  cpp  {:?}\n  rust {:?}",
        el.len(),
        gl.len(),
        i + 1,
        el.get(i).unwrap_or(&"<eof>"),
        gl.get(i).unwrap_or(&"<eof>")
    ))
}

#[test]
fn formats_match_cpp() {
    let tmp = std::env::temp_dir().join(format!("netgen-interface-{}", std::process::id()));
    let mut failures = Vec::new();
    let mut checked = 0;
    let mut vols: Vec<PathBuf> =
        std::fs::read_dir(data("vol")).expect("vol dir").map(|e| e.expect("e").path()).collect();
    vols.sort();
    for vol in vols {
        let name = vol.file_stem().and_then(|s| s.to_str()).expect("name").to_owned();
        let mesh = Mesh::load_vol(&vol).expect("load vol");
        for (format, ext, writer) in write_formats() {
            let golden = data("out").join(&name).join(slug(format));
            if !golden.exists() {
                continue;
            }
            let dir = tmp.join(&name).join(slug(format));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).expect("mkdir");
            let ext = if ext == "*" || ext == ".*" { "" } else { ext };
            let file = dir.join(format!("mesh{ext}"));
            if let Err(e) = writer(&mesh, &file, &WriteOptions::default()) {
                std::fs::write(dir.join("error.txt"), format!("{e}\n")).expect("write error");
            }
            checked += 1;
            let (gf, rf) = (files(&golden), files(&dir));
            let id = format!("{name}/{}", slug(format));
            if gf != rf {
                failures.push(format!("{id}: files {gf:?} vs {rf:?}"));
                continue;
            }
            for f in gf {
                let expected = std::fs::read(golden.join(&f)).expect("golden");
                // the C++ generator writes relative to the output directory
                let got = std::fs::read(dir.join(&f)).expect("output");
                let got = String::from_utf8_lossy(&got)
                    .replace(&quoted(&file), &quoted(Path::new(&format!("mesh{ext}"))))
                    .into_bytes();
                if expected != got {
                    let (e, g) = (String::from_utf8_lossy(&expected), String::from_utf8_lossy(&got));
                    failures.push(
                        first_diff(&format!("{id}/{}", f.display()), &e, &g).unwrap_or(format!("{id}: bytes differ")),
                    );
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&tmp);
    // every format the C++ side wrote has a writer here
    let slugs: Vec<String> = write_formats().iter().map(|(f, _, _)| slug(f)).collect();
    for m in std::fs::read_dir(data("out")).expect("out dir") {
        for f in std::fs::read_dir(m.expect("mesh").path()).expect("mesh dir") {
            let name = f.expect("format").file_name().to_string_lossy().into_owned();
            if !slugs.contains(&name) {
                failures.push(format!("no writer for {name}"));
            }
        }
    }
    assert!(checked > 0);
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}

/// The DOLFIN writer, which upstream does not register.
#[test]
fn dolfin_matches_cpp() {
    let mut failures = Vec::new();
    for m in ["twobricks", "closelayer", "squarecircle"] {
        let mesh = netgen_mesh::Mesh::load_vol(data(&format!("vol/{m}.vol"))).expect("mesh");
        let dir = std::env::temp_dir().join(format!("netgen-dolfin-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("temp dir");
        let out = dir.join(format!("{m}.xml"));
        netgen_interface::dolfin::write_dolfin_format(&mesh, &out).expect("write");
        let got = std::fs::read_to_string(&out).expect("read");
        let expected = std::fs::read_to_string(data(&format!("dolfin/{m}.xml"))).expect("golden");
        if let Some(d) = first_diff(m, &expected, &got) {
            failures.push(d);
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
