//! IGES files (the fixed 80-column ASCII form: Start, Global, Directory
//! Entry, Parameter Data and Terminate sections) read into solidcore
//! records, in place of upstream's `LoadOCC_IGES` (`Ng_OCC_Load_IGES`)
//! through OpenCascade's IGES reader.
//!
//! Read: manifold solid B-rep objects (186) with their shells (514), faces
//! (510), loops (508), edge lists (504) and vertex lists (502), each one a
//! record; independent shells as surface models; trimmed (144) and bounded
//! (143) surfaces with their boundaries (142, 141), each a sheet, all sewn
//! (`solidcore_ops::stitch::sew`) into a solid where they close. Curves:
//! circular arcs (100), composite curves (102, split into edges), ellipses
//! (104 form 1), copious data polylines (106 forms 1, 2, 11, 12), lines
//! (110), parametric splines (112), rational B-splines (126). Surfaces:
//! planes (108, 190), ruled surfaces between lines, translated curves or
//! compatible splines (118), surfaces of revolution (120), tabulated
//! cylinders (122), rational B-spline surfaces (128), cylinders (192),
//! cones (194), spheres (196) and tori (198). Transformation matrices (124)
//! place every entity, and the file's unit becomes millimetres. Face
//! colours of solids are read from the colour numbers and definitions
//! (314), as upstream reads them through XCAF.
//!
//! Not read: parabolas and hyperbolas (104 forms 2 and 3), parametric
//! spline surfaces (114), offset curves and surfaces (130, 140), boundaries
//! given only in parameter space, untrimmed surfaces on their own, and
//! compressed IGES.

// NaN-safe comparisons are written negated on purpose
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::HashMap;

use solidcore_record::brep::{Brep, Curve, Natural, Surface};
use solidcore_step::assembly::{spline_curve, spline_surface, Assembly, Bound, Kind, SweptSurface};

use crate::import::{
    self, clamp_tolerance, cross, dot, frame, norm, orthogonal, scale, sub, unit, Affine, FaceIn, FaceSurface,
    FitTrims, R,
};
use crate::{err, GeometryError, SolidGeometry};
use netgen_gprim::math::libm;

/// Most entities of a file.
const MAX_ENTITIES: usize = 10_000_000;

struct Entity {
    typ: i64,
    form: i64,
    transform: usize,
    color: i64,
    /// Subordinate entity switch (status digits 3 and 4).
    subordinate: i64,
    params: Vec<String>,
}

struct File {
    entities: Vec<Entity>,
    /// Millimetres per model unit.
    unit: f64,
    /// The file's resolution, mm.
    resolution: Option<f64>,
}

/// Fields of a parameter or global record: Hollerith strings unpacked,
/// up to the record delimiter.
fn fields(s: &str, pd: char, rd: char) -> R<Vec<String>> {
    let chars: Vec<char> = s.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    loop {
        while i < chars.len() && chars[i] == ' ' {
            i += 1;
        }
        // a Hollerith string: digits, 'H', then that many characters
        let mut j = i;
        while j < chars.len() && chars[j].is_ascii_digit() {
            j += 1;
        }
        let field = if j > i && j < chars.len() && chars[j] == 'H' {
            let n: usize = chars[i..j].iter().collect::<String>().parse().map_err(|_| "a string length")?;
            let end = j + 1 + n;
            if end > chars.len() {
                return Err("a string runs past its record".into());
            }
            let f: String = chars[j + 1..end].iter().collect();
            i = end;
            while i < chars.len() && chars[i] == ' ' {
                i += 1;
            }
            f
        } else {
            let start = i;
            while i < chars.len() && chars[i] != pd && chars[i] != rd {
                i += 1;
            }
            chars[start..i].iter().collect::<String>().trim().to_string()
        };
        out.push(field);
        if out.len() > 50_000_000 {
            return Err("a record too long".into());
        }
        match chars.get(i) {
            Some(&c) if c == pd => i += 1,
            Some(&c) if c == rd => return Ok(out),
            None => return Ok(out),
            Some(&c) => return Err(format!("a delimiter expected, found '{c}'")),
        }
    }
}

fn real_of(s: &str) -> R<f64> {
    if s.is_empty() {
        return Ok(0.0);
    }
    let t = s.replace(['D', 'd'], "E");
    let x: f64 = t.parse().map_err(|_| format!("a number expected, found '{s}'"))?;
    if x.is_finite() {
        Ok(x)
    } else {
        Err(format!("a number out of range: '{s}'"))
    }
}

fn int_of(s: &str) -> R<i64> {
    if s.is_empty() {
        return Ok(0);
    }
    if let Ok(i) = s.parse::<i64>() {
        return Ok(i);
    }
    let x = real_of(s)?;
    if x.fract() == 0.0 && x.abs() < 1e15 {
        Ok(x as i64)
    } else {
        Err(format!("an integer expected, found '{s}'"))
    }
}

fn unit_scale(flag: i64, name: &str) -> f64 {
    match flag {
        1 => 25.4,
        2 => 1.0,
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1e6,
        8 => 0.0254,
        9 => 0.001,
        10 => 10.0,
        11 => 2.54e-5,
        _ => match name.trim().to_ascii_uppercase().as_str() {
            "IN" | "INCH" => 25.4,
            "FT" => 304.8,
            "MI" => 1_609_344.0,
            "M" => 1000.0,
            "KM" => 1e6,
            "MIL" => 0.0254,
            "UM" => 0.001,
            "CM" => 10.0,
            "UIN" => 2.54e-5,
            _ => 1.0,
        },
    }
}

fn parse(text: &str) -> R<File> {
    // records of 80 columns, one per line (or run together)
    let mut lines: Vec<String> = text.lines().map(|l| l.trim_end_matches('\r').to_string()).collect();
    if lines.len() == 1 && lines[0].len() > 80 && lines[0].len().is_multiple_of(80) {
        let l = lines.remove(0);
        lines = l.as_bytes().chunks(80).map(|c| String::from_utf8_lossy(c).into_owned()).collect();
    }
    let mut sections: HashMap<char, Vec<String>> = HashMap::new();
    for l in &lines {
        if l.trim().is_empty() {
            continue;
        }
        let chars: Vec<char> = l.chars().collect();
        if chars.len() < 73 {
            return Err(format!("a record of {} columns, not 80", chars.len()));
        }
        let sec = chars[72];
        if !"SGDPTC".contains(sec) {
            return Err(format!("unknown section letter '{sec}'"));
        }
        let data: String = chars[..72].iter().collect();
        sections.entry(sec).or_default().push(data);
    }
    if sections.contains_key(&'C') {
        return Err("not supported: compressed IGES".into());
    }
    let global = sections.get(&'G').ok_or("no Global section")?.concat();
    let d = sections.get(&'D').ok_or("no Directory Entry section")?;
    let p = sections.get(&'P').ok_or("no Parameter Data section")?;
    if !sections.contains_key(&'T') {
        return Err("no Terminate section".into());
    }

    // global: delimiters, unit, resolution
    let g = global.trim_start();
    let (pd, rest) = match g.strip_prefix("1H") {
        Some(r) => {
            let c = r.chars().next().ok_or("an empty Global section")?;
            (c, &r[c.len_utf8()..])
        }
        None => (',', g),
    };
    let rest = rest.trim_start().strip_prefix(pd).unwrap_or(rest).trim_start();
    let rd = rest.strip_prefix("1H").and_then(|r| r.chars().next()).unwrap_or(';');
    let gf = fields(g, pd, rd)?;
    let gint = |i: usize| gf.get(i).map_or(Ok(0), |s| int_of(s));
    let greal = |i: usize| gf.get(i).map_or(Ok(0.0), |s| real_of(s));
    let flag = gint(13)?;
    let unit = unit_scale(if flag == 0 { 1 } else { flag }, gf.get(14).map_or("", String::as_str));
    let res = greal(18)?;
    let resolution = (res > 0.0).then_some(res * unit);

    // directory entries, two records each, nine fields of eight columns
    if d.len() % 2 != 0 {
        return Err("a Directory Entry section of an odd number of records".into());
    }
    if d.len() / 2 > MAX_ENTITIES {
        return Err("too many entities".into());
    }
    let field = |l: &str, k: usize| -> String { l.chars().skip(8 * k).take(8).collect::<String>().trim().to_string() };
    let mut entities = Vec::with_capacity(d.len() / 2);
    for (k, pair) in d.chunks(2).enumerate() {
        let (a, b) = (&pair[0], &pair[1]);
        let at = |m: String| format!("directory entry {}: {m}", 2 * k + 1);
        let typ = int_of(&field(a, 0)).map_err(at)?;
        let pptr = int_of(&field(a, 1)).map_err(at)?;
        let transform = int_of(&field(a, 6)).map_err(at)?;
        let status = format!("{:0>8}", field(a, 8));
        let subordinate = int_of(&status[2..4.min(status.len())]).unwrap_or(0);
        let color = int_of(&field(b, 2)).map_err(at)?;
        let count = int_of(&field(b, 3)).map_err(at)?;
        let form = int_of(&field(b, 4)).map_err(at)?;
        let mut params = Vec::new();
        if typ != 0 {
            let (s, n) = (usize::try_from(pptr).unwrap_or(0), usize::try_from(count).unwrap_or(0));
            if s == 0 || n == 0 || s - 1 + n > p.len() {
                return Err(at(format!("parameter data at {pptr} ({count} records) out of range")));
            }
            let data: String = p[s - 1..s - 1 + n].iter().map(|l| l.chars().take(64).collect::<String>()).collect();
            params = fields(&data, pd, rd).map_err(at)?;
            if params.first().map(|t| int_of(t)) != Some(Ok(typ)) {
                return Err(at(format!("parameter data of another entity than {typ}")));
            }
        }
        entities.push(Entity {
            typ,
            form,
            transform: usize::try_from(transform).unwrap_or(0),
            color,
            subordinate,
            params,
        });
    }
    Ok(File { entities, unit, resolution })
}

/// An entity's parameters, read by index (the entity type is field 0).
struct Params<'f> {
    de: usize,
    p: &'f [String],
}

impl Params<'_> {
    fn get(&self, i: usize) -> R<&str> {
        self.p.get(i).map(String::as_str).ok_or_else(|| format!("entity {}: parameter {i} missing", self.de))
    }

    fn real(&self, i: usize) -> R<f64> {
        real_of(self.get(i)?).map_err(|m| format!("entity {}: {m}", self.de))
    }

    fn int(&self, i: usize) -> R<i64> {
        int_of(self.get(i)?).map_err(|m| format!("entity {}: {m}", self.de))
    }

    fn count(&self, i: usize) -> R<usize> {
        let n = self.int(i)?;
        usize::try_from(n).ok().filter(|&n| n <= 50_000_000).ok_or_else(|| format!("entity {}: count {n}", self.de))
    }

    fn p3(&self, i: usize) -> R<[f64; 3]> {
        Ok([self.real(i)?, self.real(i + 1)?, self.real(i + 2)?])
    }
}

/// A segment of a model-space curve: a record curve over an interval,
/// running with the curve.
type Segment = (Curve, [f64; 2]);

fn curve_point(c: &Curve, t: f64) -> R<[f64; 3]> {
    let k = solidcore_convert::curve(c).map_err(|e| format!("{e:?}"))?;
    let e = solidcore::eval::CurveEval::new(&k).map_err(|e| e.to_string())?;
    let p = e.point(t).ok_or("a curve without a point there")?;
    Ok([p.x, p.y, p.z])
}

impl File {
    fn entity(&self, de: i64) -> R<&Entity> {
        let d = usize::try_from(de).map_err(|_| format!("entity pointer {de}"))?;
        if d % 2 == 0 || d == 0 {
            return Err(format!("entity pointer {de}"));
        }
        self.entities.get((d - 1) / 2).ok_or_else(|| format!("entity pointer {de} out of range"))
    }

    fn params(&self, de: i64, typ: &[i64]) -> R<(Params<'_>, &Entity)> {
        let e = self.entity(de)?;
        if !typ.contains(&e.typ) {
            return Err(format!("entity {de}: a {} where a {typ:?} is expected", e.typ));
        }
        Ok((Params { de: de as usize, p: &e.params }, e))
    }

    /// The entity's own placement: its transformation matrices, the
    /// innermost first.
    fn placement(&self, de: i64) -> R<Affine> {
        let mut t = self.entity(de)?.transform;
        let mut out = Affine::IDENTITY;
        let mut n = 0;
        while t != 0 {
            n += 1;
            if n > 64 {
                return Err(format!("entity {de}: transformations nested too deep"));
            }
            let (p, e) = self.params(t as i64, &[124])?;
            let mut m = [[0.0; 3]; 3];
            let mut tr = [0.0; 3];
            for r in 0..3 {
                for c in 0..3 {
                    m[r][c] = p.real(1 + 4 * r + c)?;
                }
                tr[r] = p.real(4 + 4 * r)?;
            }
            out = Affine { m, t: tr }.then_after(&out);
            t = e.transform;
        }
        Ok(out)
    }

    fn point(&self, de: i64) -> R<[f64; 3]> {
        let (p, _) = self.params(de, &[116])?;
        Ok(self.placement(de)?.point(p.p3(1)?))
    }

    fn direction(&self, de: i64) -> R<[f64; 3]> {
        let (p, _) = self.params(de, &[123])?;
        unit(self.placement(de)?.vector(p.p3(1)?))
    }

    /// The segments of curve `de`, placed by `place` after its own
    /// placement.
    fn curve(&self, de: i64, place: &Affine, depth: usize) -> R<Vec<Segment>> {
        if depth > 32 {
            return Err(format!("entity {de}: curves nested too deep"));
        }
        let place = place.then_after(&self.placement(de)?);
        let e = self.entity(de)?;
        let p = Params { de: de as usize, p: &e.params };
        let one = |c: Curve, i: [f64; 2]| -> R<Vec<Segment>> { Ok(vec![(place.curve(&c)?, i)]) };
        match e.typ {
            100 => {
                let zt = p.real(1)?;
                let c = [p.real(2)?, p.real(3)?, zt];
                let s = [p.real(4)? - c[0], p.real(5)? - c[1]];
                let t = [p.real(6)? - c[0], p.real(7)? - c[1]];
                let r = libm::hypot(s[0], s[1]);
                if !(r > 0.0) {
                    return Err(format!("entity {de}: an arc of no radius"));
                }
                let tau = std::f64::consts::TAU;
                let a0 = libm::atan2(s[1], s[0]).rem_euclid(tau);
                let mut sweep = (libm::atan2(t[1], t[0]) - libm::atan2(s[1], s[0])).rem_euclid(tau);
                if sweep <= 1e-12 * tau || libm::hypot(s[0] - t[0], s[1] - t[1]) <= 1e-9 * r {
                    sweep = tau;
                }
                let fr = frame(c, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])?;
                one(Curve::Circle { frame: fr, radius: r }, [a0, a0 + sweep])
            }
            102 => {
                let n = p.count(1)?;
                let mut out = Vec::new();
                for k in 0..n {
                    out.extend(self.curve(p.int(2 + k)?, &place, depth + 1)?);
                }
                if out.is_empty() {
                    return Err(format!("entity {de}: an empty composite curve"));
                }
                Ok(out)
            }
            104 => {
                if e.form != 1 {
                    return Err(format!("entity {de}: not supported: a parabola or hyperbola"));
                }
                let [a, b, c, d, ee, f] = [p.real(1)?, p.real(2)?, p.real(3)?, p.real(4)?, p.real(5)?, p.real(6)?];
                let zt = p.real(7)?;
                let (s, t) = ([p.real(8)?, p.real(9)?], [p.real(10)?, p.real(11)?]);
                let det = 4.0 * a * c - b * b;
                if !(det > 0.0) {
                    return Err(format!("entity {de}: not an ellipse"));
                }
                let x0 = (-2.0 * c * d + b * ee) / det;
                let y0 = (-2.0 * a * ee + b * d) / det;
                let f2 = f + 0.5 * (d * x0 + ee * y0);
                let th = 0.5 * libm::atan2(b, a - c);
                let (cs, sn) = (libm::cos(th), libm::sin(th));
                let a2 = a * cs * cs + b * cs * sn + c * sn * sn;
                let c2 = a * sn * sn - b * cs * sn + c * cs * cs;
                let (ra, rb) = ((-f2 / a2).sqrt(), (-f2 / c2).sqrt());
                if !(ra > 0.0 && rb > 0.0) {
                    return Err(format!("entity {de}: an ellipse of no size"));
                }
                let angle = |q: [f64; 2]| {
                    let (dx, dy) = (q[0] - x0, q[1] - y0);
                    let (lx, ly) = (cs * dx + sn * dy, -sn * dx + cs * dy);
                    libm::atan2(ly / rb, lx / ra)
                };
                let tau = std::f64::consts::TAU;
                let a0 = angle(s).rem_euclid(tau);
                let mut sweep = (angle(t) - angle(s)).rem_euclid(tau);
                if sweep <= 1e-12 * tau {
                    sweep = tau;
                }
                let fr = frame([x0, y0, zt], [cs, sn, 0.0], [-sn, cs, 0.0])?;
                one(Curve::Ellipse { frame: fr, radii: [ra, rb] }, [a0, a0 + sweep])
            }
            106 => {
                let ip = p.int(1)?;
                let n = p.count(2)?;
                let mut pts: Vec<[f64; 3]> = Vec::with_capacity(n.min(1 << 16));
                match (e.form, ip) {
                    (1 | 11, 1) => {
                        let zt = p.real(3)?;
                        for k in 0..n {
                            pts.push([p.real(4 + 2 * k)?, p.real(5 + 2 * k)?, zt]);
                        }
                    }
                    (2 | 12, 2) => {
                        for k in 0..n {
                            pts.push(p.p3(3 + 3 * k)?);
                        }
                    }
                    _ => return Err(format!("entity {de}: not supported: copious data form {}", e.form)),
                }
                pts.dedup();
                if pts.len() < 2 {
                    return Err(format!("entity {de}: a polyline of one point"));
                }
                let n = pts.len();
                if n == 2 {
                    return one(Curve::Line { start: pts[0], end: pts[1] }, [0.0, 1.0]);
                }
                one(Curve::Polyline { points: pts }, [0.0, (n - 1) as f64])
            }
            110 => {
                let (a, b) = (p.p3(1)?, p.p3(4)?);
                if a == b {
                    return Err(format!("entity {de}: a line of no length"));
                }
                one(Curve::Line { start: a, end: b }, [0.0, 1.0])
            }
            112 => {
                let n = p.count(4)?;
                if n == 0 || n > 100_000 {
                    return Err(format!("entity {de}: {n} spline segments"));
                }
                let t: Vec<f64> = (0..=n).map(|k| p.real(5 + k)).collect::<R<_>>()?;
                let base = 6 + n;
                let mut points = Vec::with_capacity(3 * n + 1);
                let mut knots = vec![t[0]; 4];
                for k in 0..n {
                    let h = t[k + 1] - t[k];
                    if !(h > 0.0) {
                        return Err(format!("entity {de}: spline breakpoints not increasing"));
                    }
                    let mut cf = [[0.0; 4]; 3];
                    for (dim, c) in cf.iter_mut().enumerate() {
                        for (j, x) in c.iter_mut().enumerate() {
                            *x = p.real(base + 12 * k + 4 * dim + j)?;
                        }
                    }
                    // power basis on [0, h] to Bezier control points
                    let bez = |c: &[f64; 4]| {
                        let (a, b, cc, d) = (c[0], c[1] * h, c[2] * h * h, c[3] * h * h * h);
                        [a, a + b / 3.0, a + 2.0 * b / 3.0 + cc / 3.0, a + b + cc + d]
                    };
                    let (bx, by, bz) = (bez(&cf[0]), bez(&cf[1]), bez(&cf[2]));
                    let start = usize::from(k > 0);
                    for j in start..4 {
                        points.push([bx[j], by[j], bz[j]]);
                    }
                    if k + 1 < n {
                        knots.extend([t[k + 1]; 3]);
                    }
                }
                knots.extend([t[n]; 4]);
                let c = spline_curve(3, knots, &points, None)?;
                one(c, [t[0], t[n]])
            }
            126 => {
                let k = p.count(1)?;
                let m = p.count(2)?;
                let rational = p.int(5)? == 0;
                let nk = k + m + 2;
                let knots: Vec<f64> = (0..nk).map(|i| p.real(7 + i)).collect::<R<_>>()?;
                let wb = 7 + nk;
                let weights: Vec<f64> = (0..=k).map(|i| p.real(wb + i)).collect::<R<_>>()?;
                let pb = wb + k + 1;
                let points: Vec<[f64; 3]> = (0..=k).map(|i| p.p3(pb + 3 * i)).collect::<R<_>>()?;
                let vb = pb + 3 * (k + 1);
                let (v0, v1) = (p.real(vb)?, p.real(vb + 1)?);
                let all_one = weights.iter().all(|w| (*w - weights[0]).abs() <= 1e-14 * weights[0].abs());
                let c = spline_curve(m, knots, &points, (rational && !all_one).then_some(weights.as_slice()))
                    .map_err(|m| format!("entity {de}: {m}"))?;
                let (lo, hi) = match c.natural() {
                    Natural::Range(a, b) => (v0.max(a), v1.min(b)),
                    Natural::Periodic => (v0, v1),
                };
                if !(lo < hi) {
                    return Err(format!("entity {de}: an empty parameter range"));
                }
                one(c, [lo, hi])
            }
            t => Err(format!("entity {de}: not supported: curve entity {t}")),
        }
    }

    /// One record curve of a curve that must be a single segment.
    fn single_curve(&self, de: i64) -> R<Segment> {
        let mut s = self.curve(de, &Affine::IDENTITY, 0)?;
        if s.len() != 1 {
            return Err(format!("entity {de}: not supported: a composite curve swept"));
        }
        Ok(s.remove(0))
    }

    /// Surface `de` in its own coordinates, whether the record's natural
    /// normal is opposite the file's, and its placement.
    fn surface(&self, de: i64) -> R<(FaceSurface, bool, Affine)> {
        let e = self.entity(de)?;
        let p = Params { de: de as usize, p: &e.params };
        let place = self.placement(de)?;
        let rec = |s: Surface| Ok((FaceSurface::Record(s), false, place));
        let axes = |n: [f64; 3], refdir: Option<[f64; 3]>| -> R<([f64; 3], [f64; 3])> {
            let n = unit(n)?;
            let x = match refdir {
                Some(r) => unit(sub(r, scale(n, dot(r, n))))?,
                None => orthogonal(n),
            };
            Ok((x, cross(n, x)))
        };
        let refdir = |i: usize| -> R<Option<[f64; 3]>> {
            if e.form == 1 {
                let d = p.int(i)?;
                if d != 0 {
                    return Ok(Some(self.direction(d)?));
                }
            }
            Ok(None)
        };
        match e.typ {
            108 => {
                let n = [p.real(1)?, p.real(2)?, p.real(3)?];
                let l = norm(n);
                let d = p.real(4)?;
                let n = unit(n)?;
                let (x, y) = axes(n, None)?;
                rec(Surface::Plane { origin: scale(n, d / l), u_axis: x, v_axis: y })
            }
            190 => {
                let o = self.point(p.int(1)?)?;
                let n = self.direction(p.int(2)?)?;
                let (x, y) = axes(n, refdir(3)?)?;
                rec(Surface::Plane { origin: o, u_axis: x, v_axis: y })
            }
            192 | 194 => {
                let o = self.point(p.int(1)?)?;
                let a = self.direction(p.int(2)?)?;
                let r = p.real(3)?;
                let (x, y) = axes(a, refdir(if e.typ == 192 { 4 } else { 5 })?)?;
                let fr = frame(o, x, y)?;
                if e.typ == 192 {
                    rec(Surface::Cylinder { frame: fr, radius: r })
                } else {
                    let half = p.real(4)?.to_radians();
                    Ok((
                        FaceSurface::Swept(SweptSurface::Cone { frame: fr, radius: r, half_angle: half }),
                        false,
                        place,
                    ))
                }
            }
            196 => {
                let o = self.point(p.int(1)?)?;
                let r = p.real(2)?;
                let (a, refd) =
                    if e.form == 1 { (self.direction(p.int(3)?)?, refdir(4)?) } else { ([0.0, 0.0, 1.0], None) };
                let (x, y) = axes(a, refd)?;
                rec(Surface::Sphere { frame: frame(o, x, y)?, radius: r })
            }
            198 => {
                let o = self.point(p.int(1)?)?;
                let a = self.direction(p.int(2)?)?;
                let (big, small) = (p.real(3)?, p.real(4)?);
                let (x, y) = axes(a, refdir(5)?)?;
                rec(Surface::Torus { frame: frame(o, x, y)?, major_radius: big, minor_radius: small, tube_start: 0.0 })
            }
            128 => {
                let (k1, k2) = (p.count(1)?, p.count(2)?);
                let (m1, m2) = (p.count(3)?, p.count(4)?);
                let rational = p.int(7)? == 0;
                if (k1 + 1).saturating_mul(k2 + 1) > 50_000_000 {
                    return Err(format!("entity {de}: a surface too large"));
                }
                let (nu, nv) = (k1 + m1 + 2, k2 + m2 + 2);
                let s: Vec<f64> = (0..nu).map(|i| p.real(10 + i)).collect::<R<_>>()?;
                let t: Vec<f64> = (0..nv).map(|i| p.real(10 + nu + i)).collect::<R<_>>()?;
                let wb = 10 + nu + nv;
                let n = (k1 + 1) * (k2 + 1);
                let pb = wb + n;
                let mut points = vec![vec![[0.0; 3]; k2 + 1]; k1 + 1];
                let mut weights = vec![vec![1.0; k2 + 1]; k1 + 1];
                for j in 0..=k2 {
                    for i in 0..=k1 {
                        let idx = j * (k1 + 1) + i;
                        weights[i][j] = p.real(wb + idx)?;
                        points[i][j] = p.p3(pb + 3 * idx)?;
                    }
                }
                let w0 = weights[0][0];
                let all_one = weights.iter().flatten().all(|w| (*w - w0).abs() <= 1e-14 * w0.abs());
                let s = spline_surface([m1, m2], [s, t], &points, (rational && !all_one).then_some(weights.as_slice()))
                    .map_err(|m| format!("entity {de}: {m}"))?;
                rec(s)
            }
            118 => {
                let (c1, c2) = (p.int(1)?, p.int(2)?);
                let dir = p.int(3)?;
                let (a, ia) = self.single_curve(c1)?;
                let (b, ib) = self.single_curve(c2)?;
                let pa = [curve_point(&a, ia[0])?, curve_point(&a, ia[1])?];
                let mut pb = [curve_point(&b, ib[0])?, curve_point(&b, ib[1])?];
                if dir == 1 {
                    pb.swap(0, 1);
                }
                // two lines: the bilinear patch
                if let (Curve::Line { .. }, Curve::Line { .. }) = (&a, &b) {
                    let points = vec![vec![pa[0], pb[0]], vec![pa[1], pb[1]]];
                    let s =
                        spline_surface([1, 1], [vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]], &points, None)?;
                    return rec(s);
                }
                // the second curve the first one moved: a linear sweep
                let d = sub(pb[0], pa[0]);
                let moved = (0..=8).all(|k| {
                    let s = k as f64 / 8.0;
                    let ta = ia[0] + s * (ia[1] - ia[0]);
                    let tb = if dir == 1 { ib[1] - s * (ib[1] - ib[0]) } else { ib[0] + s * (ib[1] - ib[0]) };
                    match (curve_point(&a, ta), curve_point(&b, tb)) {
                        (Ok(x), Ok(y)) => norm(sub(sub(y, x), d)) <= 1e-7 * (1.0 + norm(d)),
                        _ => false,
                    }
                });
                if moved && norm(d) > 0.0 {
                    return Ok((
                        FaceSurface::Swept(SweptSurface::LinearSweep { profile: a, direction: d }),
                        false,
                        place,
                    ));
                }
                Err(format!("entity {de}: not supported: a ruled surface between these curves"))
            }
            120 => {
                let (axis, gen) = (p.int(1)?, p.int(2)?);
                let (line, _) = self.single_curve(axis)?;
                let Curve::Line { start, end } = line else {
                    return Err(format!("entity {de}: an axis that is not a line"));
                };
                let (profile, _) = self.single_curve(gen)?;
                // the file's natural normal is ∂profile × ∂angle
                Ok((
                    FaceSurface::Swept(SweptSurface::Revolution { profile, origin: start, axis: sub(end, start) }),
                    true,
                    place,
                ))
            }
            122 => {
                let (profile, i) = self.single_curve(p.int(1)?)?;
                let l = p.p3(2)?;
                let d = sub(l, curve_point(&profile, i[0])?);
                Ok((FaceSurface::Swept(SweptSurface::LinearSweep { profile, direction: d }), false, place))
            }
            t => Err(format!("entity {de}: not supported: surface entity {t}")),
        }
    }

    /// The colour of an entity, as RGB in [0, 1].
    fn color(&self, e: &Entity) -> Option<[f64; 4]> {
        match e.color {
            1 => Some([0.0, 0.0, 0.0, 1.0]),
            2 => Some([1.0, 0.0, 0.0, 1.0]),
            3 => Some([0.0, 1.0, 0.0, 1.0]),
            4 => Some([0.0, 0.0, 1.0, 1.0]),
            5 => Some([1.0, 1.0, 0.0, 1.0]),
            6 => Some([1.0, 0.0, 1.0, 1.0]),
            7 => Some([0.0, 1.0, 1.0, 1.0]),
            8 => Some([1.0, 1.0, 1.0, 1.0]),
            c if c < 0 => {
                let (p, _) = self.params(-c, &[314]).ok()?;
                Some([p.real(1).ok()? / 100.0, p.real(2).ok()? / 100.0, p.real(3).ok()? / 100.0, 1.0])
            }
            _ => None,
        }
    }

    fn tolerance(&self) -> f64 {
        clamp_tolerance(self.resolution.unwrap_or(1e-4).max(1e-6))
    }
}

// ---------------------------------------------------------------------
// solids

struct Builder<'f, 't> {
    file: &'f File,
    asm: Assembly<'t>,
    root: Affine,
    vertices: HashMap<(i64, usize), u32>,
    edges: HashMap<(i64, usize), Result<Vec<u32>, u32>>,
}

impl Builder<'_, '_> {
    fn vertex(&mut self, list: i64, idx: usize) -> R<u32> {
        if let Some(v) = self.vertices.get(&(list, idx)) {
            return Ok(*v);
        }
        let (p, _) = self.file.params(list, &[502])?;
        let n = p.count(1)?;
        if idx == 0 || idx > n {
            return Err(format!("entity {list}: vertex {idx} of {n}"));
        }
        let place = self.root.then_after(&self.file.placement(list)?);
        let v = self.asm.add_vertex(place.point(p.p3(2 + 3 * (idx - 1))?))?;
        self.vertices.insert((list, idx), v);
        Ok(v)
    }

    /// Edge `idx` of edge list `list`: its record edges along its curve,
    /// or the vertex it collapses to.
    fn edge(&mut self, list: i64, idx: usize) -> R<Result<Vec<u32>, u32>> {
        if let Some(e) = self.edges.get(&(list, idx)) {
            return Ok(e.clone());
        }
        let (p, _) = self.file.params(list, &[504])?;
        let n = p.count(1)?;
        if idx == 0 || idx > n {
            return Err(format!("entity {list}: edge {idx} of {n}"));
        }
        let b = 2 + 5 * (idx - 1);
        let curve = p.int(b)?;
        let a = self.vertex(p.int(b + 1)?, p.count(b + 2)?)?;
        let z = self.vertex(p.int(b + 3)?, p.count(b + 4)?)?;
        let segs = self.file.curve(curve, &self.root, 0)?;
        let made = self.chain(curve as u64, segs, a, z)?;
        self.edges.insert((list, idx), made.clone());
        Ok(made)
    }

    /// Record edges of `segs` from vertex `a` to vertex `z`, new vertices
    /// between segments.
    fn chain(&mut self, origin: u64, segs: Vec<Segment>, a: u32, z: u32) -> R<Result<Vec<u32>, u32>> {
        let n = segs.len();
        let mut out = Vec::with_capacity(n);
        let mut from = a;
        for (k, (c, i)) in segs.into_iter().enumerate() {
            let to = if k + 1 == n { z } else { self.asm.add_vertex(curve_point(&c, i[1])?)? };
            let (e, _) = self.asm.add_edge(origin, c, i, [from, to])?;
            out.push(e);
            from = to;
        }
        Ok(Ok(out))
    }

    /// Face `de` (510) with side `side` relative to its surface's normal.
    fn face(&mut self, de: i64, side: bool) -> R<(u32, bool)> {
        let (p, _) = self.file.params(de, &[510])?;
        let (surface, flipped, splace) = self.file.surface(p.int(1)?)?;
        let n = p.count(2)?;
        let outer = p.int(3)? == 1;
        let mut bounds = Vec::new();
        for k in 0..n {
            let (lp, _) = self.file.params(p.int(4 + k)?, &[508])?;
            let m = lp.count(1)?;
            let mut uses = Vec::new();
            let mut pole = None;
            let mut at = 2;
            for _ in 0..m {
                let typ = lp.int(at)?;
                let list = lp.int(at + 1)?;
                let idx = lp.count(at + 2)?;
                let of = lp.int(at + 3)? != 0;
                let kk = lp.count(at + 4)?;
                at += 5 + 2 * kk;
                if typ == 1 {
                    pole = Some(self.vertex(list, idx)?);
                    continue;
                }
                match self.edge(list, idx)? {
                    Ok(chain) => {
                        if of {
                            uses.extend(chain.iter().map(|&e| (e, true)));
                        } else {
                            uses.extend(chain.iter().rev().map(|&e| (e, false)));
                        }
                    }
                    Err(v) => pole = Some(v),
                }
            }
            match (uses.is_empty(), pole) {
                (false, _) => bounds.push(Bound::Edges(uses)),
                (true, Some(v)) => bounds.push(Bound::Vertex(v)),
                (true, None) => {}
            }
        }
        let face =
            FaceIn { origin: de as u64, surface, flipped, bounds, outer: outer.then_some(0), side, pcurves: None };
        import::add_face(&mut self.asm, face, &self.root.then_after(&splace)).map_err(|m| format!("face {de}: {m}"))
    }

    fn shell(&mut self, de: i64, agrees: bool) -> R<Vec<(u32, bool)>> {
        let (p, _) = self.file.params(de, &[514])?;
        let n = p.count(1)?;
        let mut faces = Vec::with_capacity(n);
        for k in 0..n {
            let f = p.int(2 + 2 * k)?;
            let of = p.int(3 + 2 * k)? != 0;
            faces.push(self.face(f, of == agrees)?);
        }
        Ok(faces)
    }
}

/// A solidcore solid read from a 186 entity (or a lone 514 shell).
fn read_solid(file: &File, de: i64, unit: &Affine) -> R<(Brep, Vec<u64>)> {
    let trims = FitTrims;
    let e = file.entity(de)?;
    let root = unit.then_after(&file.placement(de)?);
    let mut b = Builder {
        file,
        asm: Assembly::new(file.tolerance(), Some(&trims)),
        root,
        vertices: HashMap::new(),
        edges: HashMap::new(),
    };
    let (shells, kind) = if e.typ == 186 {
        let (p, _) = file.params(de, &[186])?;
        let mut shells = vec![b.shell(p.int(1)?, p.int(2)? != 0)?];
        let n = p.count(3)?;
        for k in 0..n {
            shells.push(b.shell(p.int(4 + 2 * k)?, p.int(5 + 2 * k)? != 0)?);
        }
        let kind = if shells.len() > 1 { Kind::Voids } else { Kind::Solid };
        (shells, kind)
    } else {
        (vec![b.shell(de, true)?], Kind::Model)
    };
    let solid = b.asm.finish(de as u64, String::new(), shells, kind)?;
    Ok((solid.brep, solid.face_origin))
}

/// The boundary curves of a 142 or 141 entity as segments in the face's
/// loop direction.
fn boundary(file: &File, de: i64, place: &Affine) -> R<Vec<Segment>> {
    let (p, e) = file.params(de, &[141, 142])?;
    let place = place.then_after(&file.placement(de)?);
    if e.typ == 142 {
        let c = p.int(4)?;
        if c == 0 {
            return Err(format!("entity {de}: not supported: a boundary given only in parameter space"));
        }
        return file.curve(c, &place, 0);
    }
    let n = p.count(4)?;
    let mut out = Vec::new();
    let mut at = 5;
    for _ in 0..n {
        let c = p.int(at)?;
        let sense = p.int(at + 1)?;
        let k = p.count(at + 2)?;
        at += 3 + k;
        let mut segs = file.curve(c, &place, 0)?;
        if sense == 2 {
            segs.reverse();
            out.extend(segs.into_iter().map(|(c, i)| (c, [i[1], i[0]])));
        } else {
            out.extend(segs);
        }
    }
    Ok(out)
}

/// A clamped spline surface's natural boundary as segments, counter-
/// clockwise in its parameters.
fn natural_boundary(s: &Surface) -> R<Vec<Segment>> {
    type Net<'a> = (&'a Vec<f64>, &'a Vec<f64>, Vec<Vec<[f64; 4]>>);
    let (uk, vk, rows): Net<'_> = match s {
        Surface::Spline { u_knots, v_knots, points } => {
            (u_knots, v_knots, points.iter().map(|r| r.iter().map(|p| [p[0], p[1], p[2], 1.0]).collect()).collect())
        }
        Surface::RationalSpline { u_knots, v_knots, homogeneous } => (u_knots, v_knots, homogeneous.clone()),
        _ => return Err("not supported: a trimmed surface bounded by its natural boundary that is not a spline".into()),
    };
    let rational = matches!(s, Surface::RationalSpline { .. });
    let make = |knots: &Vec<f64>, pts: Vec<[f64; 4]>| -> R<Segment> {
        let n = pts.len();
        let c = if rational {
            Curve::RationalSpline { knots: knots.clone(), homogeneous: pts }
        } else {
            Curve::Spline { knots: knots.clone(), points: pts.iter().map(|h| [h[0], h[1], h[2]]).collect() }
        };
        let d = knots.len() - n - 1;
        Ok((c, [knots[d], knots[n]]))
    };
    let nu = rows.len();
    let nv = rows[0].len();
    let col = |j: usize| rows.iter().map(|r| r[j]).collect::<Vec<_>>();
    // v = v0 (u increasing), u = u1 (v increasing), v = v1 and u = u0 back
    let mut out = Vec::new();
    let segs = [
        (make(uk, col(0))?, false),
        (make(vk, rows[nu - 1].clone())?, false),
        (make(uk, col(nv - 1))?, true),
        (make(vk, rows[0].clone())?, true),
    ];
    for ((c, i), back) in segs {
        let a = curve_point(&c, i[0])?;
        let b = curve_point(&c, i[1])?;
        if norm(sub(a, b)) <= 1e-12 * (1.0 + norm(a)) {
            continue; // a collapsed side (a pole)
        }
        out.push((c, if back { [i[1], i[0]] } else { i }));
    }
    Ok(out)
}

/// A trimmed (144) or bounded (143) surface as a sheet of its own.
fn read_trimmed(file: &File, de: i64, unit: &Affine) -> R<Brep> {
    let (p, e) = file.params(de, &[143, 144])?;
    let place = unit.then_after(&file.placement(de)?);
    let (surf_de, outer_de, inner): (i64, Option<i64>, Vec<i64>) = if e.typ == 144 {
        let n1 = p.int(2)?;
        let n2 = p.count(3)?;
        let outer = (n1 != 0).then_some(p.int(4)?);
        let inner = (0..n2).map(|k| p.int(5 + k)).collect::<R<_>>()?;
        (p.int(1)?, outer, inner)
    } else {
        let n = p.count(3)?;
        let all: Vec<i64> = (0..n).map(|k| p.int(4 + k)).collect::<R<_>>()?;
        let (first, rest) = all.split_first().ok_or_else(|| format!("entity {de}: no boundary"))?;
        (p.int(2)?, Some(*first), rest.to_vec())
    };
    let (surface, flipped, splace) = file.surface(surf_de)?;
    let trims = FitTrims;
    let mut asm = Assembly::new(file.tolerance(), Some(&trims));
    let tol = file.tolerance();
    let mut verts: Vec<([f64; 3], u32)> = Vec::new();
    let mut vertex = |asm: &mut Assembly<'_>, p: [f64; 3]| -> R<u32> {
        if let Some((_, v)) = verts.iter().find(|(q, _)| norm(sub(*q, p)) <= 10.0 * tol) {
            return Ok(*v);
        }
        let v = asm.add_vertex(p)?;
        verts.push((p, v));
        Ok(v)
    };
    let mut loops = Vec::new();
    let outer_segs = match outer_de {
        Some(o) => boundary(file, o, &place)?,
        None => match &surface {
            FaceSurface::Record(s) => {
                let full = place.then_after(&splace);
                natural_boundary(s)?.into_iter().map(|(c, i)| Ok((full.curve(&c)?, i))).collect::<R<Vec<_>>>()?
            }
            FaceSurface::Swept(_) => return Err(format!("entity {de}: not supported: an untrimmed swept surface")),
        },
    };
    loops.push(outer_segs);
    for i in inner {
        loops.push(boundary(file, i, &place)?);
    }
    let mut bounds = Vec::new();
    for segs in loops {
        let mut uses = Vec::new();
        for (c, i) in segs {
            let (lo, hi, fwd) = if i[0] <= i[1] { (i[0], i[1], true) } else { (i[1], i[0], false) };
            let a = vertex(&mut asm, curve_point(&c, lo)?)?;
            let z = vertex(&mut asm, curve_point(&c, hi)?)?;
            let (e, _) = asm.add_edge(de as u64, c, [lo, hi], [a, z])?;
            uses.push((e, fwd));
        }
        if !uses.is_empty() {
            bounds.push(Bound::Edges(uses));
        }
    }
    let face = FaceIn { origin: de as u64, surface, flipped, bounds, outer: Some(0), side: true, pcurves: None };
    let f = import::add_face(&mut asm, face, &place.then_after(&splace)).map_err(|m| format!("face {de}: {m}"))?;
    Ok(asm.finish(de as u64, String::new(), vec![vec![f]], Kind::Model)?.brep)
}

/// Reads an IGES file into one geometry (upstream's `LoadOCC_IGES`): its
/// solids, and its trimmed surfaces sewn; also returns why entities could
/// not be read.
///
/// # Errors
///
/// If the file cannot be parsed or holds nothing readable.
pub fn read_iges_geometry(text: &str) -> Result<(SolidGeometry, Vec<String>), GeometryError> {
    let file = parse(text).map_err(|m| err(format!("IGES: {m}")))?;
    let unit = Affine { m: [[file.unit, 0.0, 0.0], [0.0, file.unit, 0.0], [0.0, 0.0, file.unit]], t: [0.0; 3] };
    let de_of = |k: usize| (2 * k + 1) as i64;
    let mut notes = Vec::new();
    let mut records = Vec::new();
    let mut colours: Vec<Vec<Option<[f64; 4]>>> = Vec::new();

    // solids: 186s; shells only where no solid refers to them
    let solids: Vec<usize> = (0..file.entities.len()).filter(|&k| file.entities[k].typ == 186).collect();
    let mut in_solid = std::collections::HashSet::new();
    for &k in &solids {
        let p = Params { de: de_of(k) as usize, p: &file.entities[k].params };
        if let Ok(s) = p.int(1) {
            in_solid.insert(s);
        }
        if let Ok(n) = p.count(3) {
            for j in 0..n {
                if let Ok(s) = p.int(4 + 2 * j) {
                    in_solid.insert(s);
                }
            }
        }
    }
    let shells: Vec<usize> = (0..file.entities.len())
        .filter(|&k| file.entities[k].typ == 514 && file.entities[k].subordinate == 0 && !in_solid.contains(&de_of(k)))
        .collect();
    for k in solids.into_iter().chain(shells) {
        let de = de_of(k);
        match read_solid(&file, de, &unit) {
            Ok((rec, origins)) => {
                let solid_colour = file.color(&file.entities[k]);
                let cols = origins
                    .iter()
                    .map(|&o| file.entity(o as i64).ok().and_then(|e| file.color(e)).or(solid_colour))
                    .collect();
                records.push(rec);
                colours.push(cols);
            }
            Err(m) => notes.push(format!("IGES solid {de}: {m}")),
        }
    }

    // trimmed and bounded surfaces that are not parts of something else
    let mut sheets = Vec::new();
    for (k, e) in file.entities.iter().enumerate() {
        if (e.typ == 144 || e.typ == 143) && e.subordinate == 0 {
            match read_trimmed(&file, de_of(k), &unit) {
                Ok(r) => sheets.push(r),
                Err(m) => notes.push(format!("IGES surface {}: {m}", de_of(k))),
            }
        }
    }
    if !sheets.is_empty() {
        let tol = (10.0 * file.tolerance()).max(1e-5);
        let n = sheets.len();
        let (sewn, note) = if n > 1 { import::sew_open(sheets, tol) } else { (sheets, None) };
        notes.extend(note.map(|m| format!("IGES surfaces: {m}")));
        for r in sewn {
            colours.push(vec![None; r.faces.len()]);
            records.push(r);
        }
    }
    if records.is_empty() {
        return Err(err(format!("IGES: no solid or surface read ({})", notes.join("; "))));
    }
    let mut sg = SolidGeometry::from_records(records)?;
    let mut offset = 0;
    for (rec, cols) in sg.records.iter().zip(&colours) {
        for (f, c) in cols.iter().enumerate() {
            if let (Some(c), Some(face)) = (c, sg.geometry.faces.get_mut(offset + f)) {
                face.properties_mut().col = Some(*c);
            }
        }
        offset += rec.faces.len();
    }
    Ok((sg, notes))
}

/// Reads an IGES file (`Ng_OCC_Load_IGES`), see [`read_iges_geometry`].
///
/// # Errors
///
/// If the file cannot be read or holds nothing readable.
pub fn load_iges(path: impl AsRef<std::path::Path>) -> Result<SolidGeometry, GeometryError> {
    let bytes = std::fs::read(path.as_ref()).map_err(|e| err(format!("{}: {e}", path.as_ref().display())))?;
    Ok(read_iges_geometry(&String::from_utf8_lossy(&bytes))?.0)
}
