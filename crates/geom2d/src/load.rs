//! The `.in2d` file formats (`SplineGeometry2d::Load`, `LoadData`,
//! `LoadDataNew`, `LoadDataV2`), parsed exactly like upstream's stream
//! reads.

use std::fmt;
use std::path::Path;

use netgen_gprim::spline::{CircleSeg, GeomPoint2, SplineSeg, SplineSeg3};
use netgen_gprim::Point2;

use crate::istream::{is_space, Flags, IStream};
use crate::{SplineGeometry2d, SplineSegExt};

/// A geometry file that could not be loaded.
#[derive(Debug)]
pub enum LoadError {
    /// The file could not be read.
    Io(std::io::Error),
    /// The contents are malformed (upstream's `NgException`s, and what
    /// would read out of bounds there).
    Format(String),
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "{e}"),
            Self::Format(s) => f.write_str(s),
        }
    }
}

impl std::error::Error for LoadError {}

fn err<T>(msg: impl Into<String>) -> Result<T, LoadError> {
    Err(LoadError::Format(msg.into()))
}

/// `TestComment`: skips whitespace and `#` comments.
fn test_comment(s: &mut IStream) {
    while !s.eof() {
        let Some(ch) = s.get() else { break };
        if ch == b'#' {
            while !s.eof() {
                match s.get() {
                    Some(b'\n') | None => break,
                    Some(_) => {}
                }
            }
        } else if !is_space(ch) {
            s.putback();
            break;
        }
    }
}

/// Reads `-flag` words after a point: characters up to the end of the line
/// with `get`, optionally a number (`with_ref`, the refinement factor of
/// newer formats).
fn point_flags(s: &mut IStream, mut hd: Option<&mut f64>) -> Flags {
    let mut flags = Flags::default();
    let mut ch;
    loop {
        let Some(c) = s.get() else { return flags };
        ch = c;
        if let Some(h) = hd.as_deref_mut() {
            if ch.is_ascii_digit() {
                s.putback();
                *h = s.read_f64();
                match s.get() {
                    Some(c) => ch = c,
                    None => return flags,
                }
            }
        }
        if !(is_space(ch) && ch != b'\n') {
            break;
        }
    }
    while ch == b'-' {
        let w = s.read_word().unwrap_or_default();
        flags.set_command_line_flag(&format!("-{w}"));
        loop {
            match s.get() {
                Some(c) => ch = c,
                None => return flags,
            }
            if !(is_space(ch) && ch != b'\n') {
                break;
            }
        }
    }
    if s.good() {
        s.putback();
    }
    flags
}

/// Reads `-flag` words with `>>` (skipping line ends), putting the first
/// other character back.
fn word_flags(s: &mut IStream, first: Option<u8>) -> Flags {
    let mut flags = Flags::default();
    let mut ch = first.unwrap_or(b'a');
    while ch == b'-' {
        let w = s.read_word().unwrap_or_default();
        flags.set_command_line_flag(&format!("-{w}"));
        ch = s.read_char().unwrap_or(b'a');
    }
    if s.good() {
        s.putback();
    }
    flags
}

/// The curve of type `buf` (`2`, `3`, `4`, `discretepoints`,
/// `bsplinepoints` (`allow_bspline`)) with its point numbers read from `s`.
fn read_curve(
    s: &mut IStream,
    buf: &str,
    geompoints: &[GeomPoint2],
    allow_bspline: bool,
) -> Result<SplineSeg, LoadError> {
    let pt = |s: &mut IStream| -> Result<GeomPoint2, LoadError> {
        let i = s.read_int();
        if i < 1 || i as usize > geompoints.len() {
            return err(format!("point number {i} out of range"));
        }
        Ok(geompoints[i as usize - 1].clone())
    };
    let read_pts = |s: &mut IStream, n: i32| -> Vec<Point2> {
        (0..n.max(0))
            .map(|_| {
                let x = s.read_f64();
                let y = s.read_f64();
                Point2::from([x, y])
            })
            .collect()
    };
    Ok(match buf {
        "2" => {
            let p1 = pt(s)?;
            let p2 = pt(s)?;
            SplineSeg::line(p1, p2)
        }
        "3" => {
            let p1 = pt(s)?;
            let p2 = pt(s)?;
            let p3 = pt(s)?;
            SplineSeg::Spline3(SplineSeg3::new(p1, p2, p3))
        }
        "4" => {
            let p1 = pt(s)?;
            let p2 = pt(s)?;
            let p3 = pt(s)?;
            SplineSeg::Circle(CircleSeg::new(p1, p2, p3))
        }
        "discretepoints" => {
            let n = s.read_int();
            let pts = read_pts(s, n);
            if pts.is_empty() {
                return err("discretepoints without points");
            }
            SplineSeg::discrete_points(pts)
        }
        "bsplinepoints" if allow_bspline => {
            let n = s.read_int();
            let order = s.read_int();
            let pts = read_pts(s, n);
            if !(2..=4).contains(&order) {
                return err(format!("B-spline order {order} not in 2..4"));
            }
            if pts.is_empty() {
                return err("bsplinepoints without points");
            }
            SplineSeg::bspline(pts, order as usize)
        }
        // upstream keeps the previous curve (or a null pointer)
        _ => return err(format!("unknown curve type '{buf}'")),
    })
}

/// The hp-refinement, copy and boundary condition flags of a curve.
fn curve_flags(spex: &mut SplineSegExt, flags: &Flags, default_bc: i32) {
    spex.bc = flags.num("bc", f64::from(default_bc)) as i32;
    let hp = flags.define("hpref");
    spex.hpref_left = f64::from(u8::from(hp || flags.define("hprefleft")));
    spex.hpref_right = f64::from(u8::from(hp || flags.define("hprefright")));
    spex.copyfrom = flags.num("copy", -1.0) as i32;
}

/// Sets `bcnames[bc-1]`, growing the list with `fill`.
fn set_bcname(bcnames: &mut Vec<Option<String>>, bc: i32, name: &str, fill: Option<String>) -> Result<(), LoadError> {
    if bc < 1 {
        return err(format!("boundary condition number {bc} out of range"));
    }
    if bc as usize > bcnames.len() {
        bcnames.resize(bc as usize, fill);
    }
    bcnames[bc as usize - 1] = Some(name.to_owned());
    Ok(())
}

fn is_letter(c: u8) -> bool {
    c.is_ascii_alphabetic()
}

/// Whether the next character is a letter (`get`, `putback`).
fn next_is_letter(s: &mut IStream) -> bool {
    match s.get() {
        Some(c) => {
            s.putback();
            is_letter(c)
        }
        // upstream tests the stale character
        None => true,
    }
}

impl SplineGeometry2d {
    /// Loads a `.in2d` file (`Load`).
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn load(path: impl AsRef<Path>) -> Result<Self, LoadError> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path)
            .map_err(|e| LoadError::Format(format!("Input file '{}' not available! ({e})", path.display())))?;
        Self::load_str(&text)
    }

    /// Loads the contents of a `.in2d` file (`Load`).
    ///
    /// # Errors
    ///
    /// If the contents are malformed.
    pub fn load_str(text: &str) -> Result<Self, LoadError> {
        let mut geo = Self::new();
        let mut s = IStream::new(text);
        test_comment(&mut s);
        let buf = s.read_word().unwrap_or_default();
        test_comment(&mut s);
        match buf.as_str() {
            "splinecurves2dnew" => geo.load_data_new(&mut s)?,
            "splinecurves2dv2" => geo.load_data_v2(&mut s)?,
            _ => geo.load_data(&mut s)?,
        }
        Ok(geo)
    }

    /// The original format (`LoadData`).
    fn load_data(&mut self, s: &mut IStream) -> Result<(), LoadError> {
        self.materials.clear();
        self.maxh.clear();
        self.elto0 = s.read_f64();
        test_comment(s);
        let nump = s.read_int();
        for _ in 0..nump {
            test_comment(s);
            let x = s.read_f64();
            let y = s.read_f64();
            let hd = s.read_f64();
            let flags = point_flags(s, None);
            let mut gp = GeomPoint2::new(Point2::from([x, y]), hd, 0.0);
            gp.hpref = f64::from(u8::from(flags.define("hpref")));
            gp.hmax = flags.num("hmax", 1e99);
            self.geompoints.push(gp);
        }
        test_comment(s);
        let numseg = s.read_int();
        self.bcnames = vec![None; numseg.max(0) as usize];
        for i in 0..numseg {
            test_comment(s);
            let leftdom = s.read_int();
            let rightdom = s.read_int();
            let buf = s.read_word().unwrap_or_default();
            let seg = read_curve(s, &buf, &self.geompoints, false)?;
            let mut spex = SplineSegExt::new(seg);
            spex.reffak = s.read_f64();
            spex.leftdom = leftdom;
            spex.rightdom = rightdom;
            let first = s.read_char();
            let flags = word_flags(s, first);
            curve_flags(&mut spex, &flags, i + 1);
            if let Some(name) = flags.string("bcname") {
                set_bcname(&mut self.bcnames, spex.bc, name, None)?;
            }
            spex.hmax = flags.num("hmax", 1e99);
            self.splines.push(spex);
        }
        Ok(())
    }

    /// `splinecurves2dnew` (`LoadDataNew`).
    fn load_data_new(&mut self, s: &mut IStream) -> Result<(), LoadError> {
        test_comment(s);
        self.elto0 = s.read_f64();
        test_comment(s);
        let nump = s.read_int();
        self.geompoints = vec![GeomPoint2::default(); nump.max(0) as usize];
        for _ in 0..nump {
            test_comment(s);
            let pointnr = s.read_int();
            if pointnr > nump {
                return err("Point number greater than total number of points");
            }
            if pointnr < 1 {
                return err(format!("point number {pointnr} out of range"));
            }
            let x = s.read_f64();
            let y = s.read_f64();
            let mut hd = 1.0;
            let flags = point_flags(s, Some(&mut hd));
            if hd == 1.0 {
                hd = flags.num("ref", 1.0);
            }
            let mut gp = GeomPoint2::new(Point2::from([x, y]), hd, 0.0);
            gp.hpref = f64::from(u8::from(flags.define("hpref")));
            self.geompoints[pointnr as usize - 1] = gp;
        }
        test_comment(s);
        let numseg = s.read_int();
        self.bcnames = vec![None; numseg.max(0) as usize];
        for i in 0..numseg {
            test_comment(s);
            let leftdom = s.read_int();
            let rightdom = s.read_int();
            let buf = s.read_word().unwrap_or_default();
            let seg = read_curve(s, &buf, &self.geompoints, false)?;
            let mut spex = SplineSegExt::new(seg);
            spex.leftdom = leftdom;
            spex.rightdom = rightdom;
            let mut hd = 1.0;
            let mut ch = s.read_char();
            if let Some(c) = ch {
                if c.is_ascii_digit() {
                    s.putback();
                    hd = s.read_f64();
                    ch = s.read_char();
                }
            }
            let flags = word_flags(s, ch);
            curve_flags(&mut spex, &flags, i + 1);
            spex.reffak = flags.num("ref", 1.0);
            spex.hmax = flags.num("maxh", 1e99);
            if let Some(name) = flags.string("bcname") {
                set_bcname(&mut self.bcnames, spex.bc, name, None)?;
            }
            if hd != 1.0 {
                spex.reffak = hd;
            }
            self.splines.push(spex);
        }
        if !s.good() {
            return Ok(());
        }
        test_comment(s);
        if !s.good() {
            return Ok(());
        }
        let numdomains = s.read_int();
        // upstream allocates a single char per name, then copies the name
        // over it
        self.materials = vec![Some(String::new()); numdomains.max(0) as usize];
        self.maxh = vec![1e99; numdomains.max(0) as usize];
        test_comment(s);
        let mut i = 0;
        while i < numdomains && s.good() {
            test_comment(s);
            let domainnr = s.read_int();
            let material = s.read_word().unwrap_or_default();
            if domainnr < 1 || domainnr > numdomains {
                return err(format!("domain number {domainnr} out of range"));
            }
            self.materials[domainnr as usize - 1] = Some(material);
            let first = s.read_char();
            let flags = word_flags(s, first);
            self.maxh[domainnr as usize - 1] = flags.num("maxh", 1e99);
            i += 1;
        }
        Ok(())
    }

    /// `splinecurves2dv2` with keyword sections (`LoadDataV2`).
    fn load_data_v2(&mut self, s: &mut IStream) -> Result<(), LoadError> {
        let mut nump = 0;
        let mut numdomains = 0;
        let mut infilepoints: Vec<GeomPoint2> = Vec::new();
        let mut pointnrs: Vec<i32> = Vec::new();
        test_comment(s);
        self.elto0 = s.read_f64();
        test_comment(s);
        while s.good() {
            let keyword = s.read_word().unwrap_or_default();
            match keyword.as_str() {
                "points" => {
                    let mut ischar = next_is_letter(s);
                    while !ischar {
                        test_comment(s);
                        let pointnr = s.read_int();
                        if pointnr > nump {
                            nump = pointnr;
                        }
                        pointnrs.push(pointnr);
                        let x = s.read_f64();
                        let y = s.read_f64();
                        let mut hd = 1.0;
                        let flags = point_flags(s, Some(&mut hd));
                        if hd == 1.0 {
                            hd = flags.num("ref", 1.0);
                        }
                        let mut gp = GeomPoint2::new(Point2::from([x, y]), hd, 0.0);
                        gp.hpref = f64::from(u8::from(flags.define("hpref")));
                        gp.hmax = flags.num("maxh", 1e99);
                        infilepoints.push(gp);
                        test_comment(s);
                        ischar = next_is_letter(s);
                    }
                    self.geompoints = vec![GeomPoint2::default(); nump.max(0) as usize];
                    for i in 0..nump as usize {
                        let Some(&nr) = pointnrs.get(i) else {
                            return err("point numbers are not 1..n");
                        };
                        if nr < 1 {
                            return err(format!("point number {nr} out of range"));
                        }
                        self.geompoints[nr as usize - 1] = infilepoints[i].clone();
                    }
                    test_comment(s);
                }
                "segments" => {
                    self.bcnames.clear();
                    let mut ischar = next_is_letter(s);
                    let mut i = 0;
                    while !ischar {
                        i += 1;
                        test_comment(s);
                        test_comment(s);
                        let leftdom = s.read_int();
                        let rightdom = s.read_int();
                        numdomains = numdomains.max(leftdom).max(rightdom);
                        let buf = s.read_word().unwrap_or_default();
                        let seg = read_curve(s, &buf, &self.geompoints, true)?;
                        let mut spex = SplineSegExt::new(seg);
                        spex.leftdom = leftdom;
                        spex.rightdom = rightdom;
                        let first = s.read_char();
                        let flags = word_flags(s, first);
                        // upstream counts from 1 here, so the default
                        // boundary condition of curve k is k+1
                        curve_flags(&mut spex, &flags, i + 1);
                        spex.reffak = flags.num("ref", 1.0);
                        spex.hmax = flags.num("maxh", 1e99);
                        if let Some(name) = flags.string("bcname") {
                            set_bcname(&mut self.bcnames, spex.bc, name, Some("default".to_owned()))?;
                        }
                        self.splines.push(spex);
                        test_comment(s);
                        ischar = next_is_letter(s);
                    }
                    if s.get().is_some() {
                        s.putback();
                    }
                }
                "materials" => {
                    test_comment(s);
                    if !s.good() {
                        return Ok(());
                    }
                    let n = numdomains.max(0) as usize;
                    // upstream leaves unlisted names uninitialized
                    self.materials = vec![Some(String::new()); n];
                    self.maxh = vec![1000.0; n];
                    self.quadmeshing = vec![false; n];
                    self.tensormeshing = vec![false; n];
                    self.layer = vec![1; n];
                    test_comment(s);
                    let mut i = 0;
                    while i < numdomains && s.good() {
                        test_comment(s);
                        let domainnr = s.read_int();
                        let material = s.read_word().unwrap_or_default();
                        if domainnr < 1 || domainnr > numdomains {
                            return err(format!("domain number {domainnr} out of range"));
                        }
                        let d = domainnr as usize - 1;
                        self.materials[d] = Some(material);
                        let first = s.read_char();
                        let flags = word_flags(s, first);
                        self.maxh[d] = flags.num("maxh", 1000.0);
                        if flags.define("quad") {
                            self.quadmeshing[d] = true;
                        }
                        if flags.define("tensor") {
                            self.tensormeshing[d] = true;
                        }
                        self.layer[d] = flags.num("layer", 1.0) as i32;
                        i += 1;
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }
}
