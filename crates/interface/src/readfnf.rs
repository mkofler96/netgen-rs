//! Reading Pro/ENGINEER neutral files (`read_fnf_mesh.cpp`): nodes,
//! tetrahedra, edges and surfaces of a `.fnf` mesh. Materials' mechanical
//! properties and loads, which upstream keeps as user data, are dropped.

use std::path::Path;

use netgen_gprim::Point3;
use netgen_mesh::element::{Element, Element2d, Segment};
use netgen_mesh::index::{ElementIndex, FaceRegionIndex, PointIndex, VolumeRegionIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::Mesh;

use crate::FormatError;

/// A `std::stringstream` over one line, with its `eof`/`fail` state:
/// reading a number that ends the line sets `eof`, so upstream's
/// `sbuf >> n; if (!sbuf.good()) break;` loops drop the last number.
struct LineStream<'a> {
    s: &'a [u8],
    pos: usize,
    eof: bool,
    fail: bool,
}

impl<'a> LineStream<'a> {
    fn new(s: &'a str) -> Self {
        Self { s: s.as_bytes(), pos: 0, eof: false, fail: false }
    }
    fn good(&self) -> bool {
        !self.eof && !self.fail
    }
    fn skip_ws(&mut self) -> bool {
        while self.pos < self.s.len() && self.s[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        if self.pos >= self.s.len() {
            self.eof = true;
            self.fail = true;
            return false;
        }
        true
    }
    fn token_end(&mut self, start: usize) -> &'a str {
        if self.pos >= self.s.len() {
            self.eof = true;
        }
        std::str::from_utf8(&self.s[start..self.pos]).unwrap_or("")
    }
    fn string(&mut self) -> String {
        if self.fail || !self.skip_ws() {
            return String::new();
        }
        let start = self.pos;
        while self.pos < self.s.len() && !self.s[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        self.token_end(start).to_owned()
    }
    fn ch(&mut self) -> u8 {
        if self.fail || !self.skip_ws() {
            return 0;
        }
        self.pos += 1;
        self.s[self.pos - 1]
    }
    fn number(&mut self, float: bool) -> Option<&'a str> {
        if self.fail || !self.skip_ws() {
            return None;
        }
        let start = self.pos;
        let accept =
            |c: u8| c.is_ascii_digit() || c == b'+' || c == b'-' || (float && (c == b'.' || c == b'e' || c == b'E'));
        while self.pos < self.s.len() && accept(self.s[self.pos]) {
            self.pos += 1;
        }
        let tok = self.token_end(start);
        if tok.is_empty() {
            self.fail = true;
            return None;
        }
        Some(tok)
    }
    fn int(&mut self) -> i32 {
        match self.number(false).and_then(|t| t.parse().ok()) {
            Some(v) => v,
            None => {
                self.fail = true;
                0
            }
        }
    }
    fn double(&mut self) -> f64 {
        match self.number(true).and_then(|t| t.parse().ok()) {
            Some(v) => v,
            None => {
                self.fail = true;
                0.0
            }
        }
    }
    /// Integers until the stream is no longer good, dropping the one that
    /// ended it, like upstream.
    fn ints(&mut self) -> Vec<i32> {
        let mut v = Vec::new();
        loop {
            let n = self.int();
            if !self.good() {
                break;
            }
            v.push(n);
        }
        v
    }
}

/// Upstream's `ReadLine`: the next non-empty line not starting with `#`,
/// `\` joining lines; `None` once the stream is exhausted (dropping a last
/// line without newline, like upstream).
fn read_line(text: &[u8], pos: &mut usize) -> Option<String> {
    loop {
        let mut buf = Vec::new();
        let mut good = true;
        loop {
            if *pos >= text.len() {
                good = false;
                break;
            }
            let ch = text[*pos];
            *pos += 1;
            if ch == b'\n' || ch == b'\r' {
                break;
            }
            if ch == b'\\' {
                *pos += 2;
            } else {
                buf.push(ch);
            }
        }
        let s = String::from_utf8_lossy(&buf).into_owned();
        if !good {
            return None;
        }
        if !(s.is_empty() || s.starts_with('#')) {
            return Some(s);
        }
    }
}

/// `ReadFNFFormat`
///
/// # Errors
///
/// If the file cannot be read.
pub fn read_fnf_format(mesh: &mut Mesh, path: &Path) -> Result<(), FormatError> {
    let text = std::fs::read(path)?;
    let mut pos = 0;
    mesh.set_dimension(3);
    while let Some(buf) = read_line(&text, &mut pos) {
        let mut sbuf = LineStream::new(&buf);
        if sbuf.string() != "%START_SECT" {
            continue;
        }
        sbuf.ch();
        let token = sbuf.string();
        // every section ends with %END_SECT
        // (upstream loops forever if the file ends inside a section)
        while let Some(line) = read_line(&text, &mut pos) {
            let mut s = LineStream::new(&line);
            let t = s.string();
            if t == "%END_SECT" {
                break;
            }
            match (token.as_str(), t.as_str()) {
                ("MATERIALS", "%MATERIAL") => {
                    let nr = s.int();
                    let prop = s.string();
                    s.ch();
                    if prop == "DEF" {
                        let name = s.string();
                        mesh.set_material(nr, &name);
                    }
                }
                ("MESH", "%NODE") => {
                    s.int();
                    s.string();
                    s.ch();
                    let (x, y, z) = (s.double(), s.double(), s.double());
                    mesh.add_point(Point3::new(x, y, z));
                }
                ("MESH", "%ELEM") => {
                    s.int();
                    s.string();
                    s.ch();
                    s.int();
                    let matid = s.int();
                    s.string();
                    let pnums = s.ints();
                    const PE2NG: [usize; 10] = [0, 1, 2, 3, 4, 7, 5, 6, 8, 9];
                    let mut el = Element::from_np(pnums.len())
                        .map_err(|_| FormatError::Unsupported(format!("element with {} nodes", pnums.len())))?;
                    for (j, &p) in pnums.iter().enumerate() {
                        el[PE2NG[j]] = PointIndex::from_nr1(p);
                    }
                    el.set_index(VolumeRegionIndex::from_nr1(matid));
                    mesh.add_volume_element(el);
                }
                ("MESH_TOPOLOGY", "%EDGE") => {
                    s.int();
                    let kw = s.string();
                    s.ch();
                    if kw == "NODES" {
                        let enums = s.ints();
                        let mut j = 0;
                        while j + 2 < enums.len() {
                            let mut seg =
                                Segment::new(PointIndex::from_nr1(enums[j]), PointIndex::from_nr1(enums[j + 2]));
                            seg[2] = PointIndex::from_nr1(enums[j + 1]);
                            mesh.add_segment(seg);
                            j += 2;
                        }
                    }
                }
                ("MESH_TOPOLOGY", "%SURFACE") => {
                    let nr = s.int();
                    let kw = s.string();
                    s.ch();
                    if kw == "FACES" {
                        let fnums = s.ints();
                        let mut fd = FaceRegion::new(-1, -1, -1, -1);
                        fd.set_bcproperty(nr);
                        mesh.add_face_descriptor(fd);
                        let mut j = 0;
                        while j < fnums.len() {
                            let elnr = fnums[j];
                            let fnr = fnums.get(j + 1).copied().unwrap_or(0);
                            let el = *mesh.volume_element(ElementIndex::from_nr1(elnr)).expect("element");
                            if j == 0 {
                                mesh.face_descriptor_mut(FaceRegionIndex::from_nr1(nr))
                                    .expect("face descriptor")
                                    .set_domain_in(el.index().nr1());
                            }
                            let mut el2d = Element2d::trig([PointIndex::INVALID; 3]);
                            el.get_face(fnr as usize, &mut el2d);
                            el2d.set_index(FaceRegionIndex::from_nr1(nr));
                            mesh.add_surface_element(el2d);
                            j += 2;
                        }
                    }
                }
                _ => {}
            }
        }
    }
    mesh.reconstruct_edge_descriptors(None, None);
    Ok(())
}
