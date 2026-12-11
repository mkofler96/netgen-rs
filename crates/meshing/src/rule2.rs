//! 2D meshing rules (`netrule` in `ruler2.hpp`, `netrule2.cpp`,
//! `parser2.cpp`): a local pattern of front lines in the plane, the points,
//! lines and triangles/quads it creates, and the free zone that must be
//! empty.
//!
//! Precision follows upstream: tolerances and the free zone's bounding box
//! are `float`, line errors are computed in `float`.

use netgen_gprim::point::ccw_eps;
use netgen_gprim::{Point2, Vec2};
use netgen_mesh::cpp_io::{Istream, ParseError};

use crate::index::RulePointIndex;
use crate::linalg::DenseMatrix;
use crate::mini::MiniElement2d;

/// An element in rule numbering (`RuleElement2d`).
pub type RuleElement2d = MiniElement2d<RulePointIndex>;

/// Three tolerance factors of a quadratic form (`threefloat`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ThreeFloat {
    /// `dx * dx` factor.
    pub f1: f32,
    /// `dx * dy` factor.
    pub f2: f32,
    /// `dy * dy` factor.
    pub f3: f32,
}

/// A 2D meshing rule (`netrule`).
#[derive(Clone, Debug)]
pub struct NetRule {
    quality: i32,
    name: String,
    points: Vec<Point2>,
    lines: Vec<[RulePointIndex; 2]>,
    freezone: Vec<Point2>,
    freezonelimit: Vec<Point2>,
    freezone_i: Vec<Vec<Point2>>,
    transfreezone: Vec<Point2>,
    dellines: Vec<i32>,
    elements: Vec<RuleElement2d>,
    tolerances: Vec<ThreeFloat>,
    linetolerances: Vec<ThreeFloat>,
    orientations: Vec<[RulePointIndex; 3]>,
    oldutonewu: DenseMatrix,
    oldutofreearea: DenseMatrix,
    oldutofreearealimit: DenseMatrix,
    oldutofreearea_i: Vec<DenseMatrix>,
    /// rows `(a, b, c)` with `a x + b y + c <= 0` inside the free zone
    freesetinequ: Vec<[f64; 3]>,
    linevecs: Vec<Vec2>,
    noldp: usize,
    noldl: usize,
    fzminx: f32,
    fzmaxx: f32,
    fzminy: f32,
    fzmaxy: f32,
    lnearness: Vec<i32>,
}

fn ch(is: &mut Istream<'_>) -> Result<u8, ParseError> {
    is.char().ok_or_else(|| is.error("unexpected end of rule"))
}

fn rpi(is: &mut Istream<'_>) -> Result<RulePointIndex, ParseError> {
    Ok(RulePointIndex::from_nr1(is.int()?))
}

/// `(x, y)` after the opening parenthesis, with the closing one.
fn point(is: &mut Istream<'_>) -> Result<Point2, ParseError> {
    let x = is.double()?;
    ch(is)?;
    let y = is.double()?;
    ch(is)?;
    Ok(Point2::new(x, y))
}

/// `(a, b)` after the opening parenthesis, with the closing one.
fn line(is: &mut Istream<'_>) -> Result<[RulePointIndex; 2], ParseError> {
    let a = rpi(is)?;
    ch(is)?;
    let b = rpi(is)?;
    ch(is)?;
    Ok([a, b])
}

/// `{ f1, f2, f3 }` after the opening brace, with the closing one.
fn three_float(is: &mut Istream<'_>) -> Result<ThreeFloat, ParseError> {
    let f1 = is.float()?;
    ch(is)?;
    let f2 = is.float()?;
    ch(is)?;
    let f3 = is.float()?;
    ch(is)?;
    Ok(ThreeFloat { f1, f2, f3 })
}

/// `LoadMatrixLine`: `{ f X1, f Y2, ... }` into row `line` (1-based) of
/// `m`; the opening brace is already consumed.
fn load_matrix_line(is: &mut Istream<'_>, m: &mut DenseMatrix, line: usize) -> Result<(), ParseError> {
    let mut c = ch(is)?;
    while c != b'}' {
        is.putback();
        let f = f64::from(is.float()?);
        c = ch(is)?;
        let pnum = is.int()? as usize;
        match c {
            b'x' | b'X' => m.set(line, 2 * pnum - 1, f),
            b'y' | b'Y' => m.set(line, 2 * pnum, f),
            _ => {}
        }
        c = ch(is)?;
        if c == b',' {
            c = ch(is)?;
        }
    }
    Ok(())
}

/// Two matrix rows in braces, as after a new point or free zone point.
fn two_matrix_lines(is: &mut Istream<'_>, m: &mut DenseMatrix, row: usize) -> Result<u8, ParseError> {
    let mut c = ch(is)?;
    while c != b';' {
        if c == b'{' {
            load_matrix_line(is, m, row - 1)?;
            ch(is)?;
            load_matrix_line(is, m, row)?;
        }
        c = ch(is)?;
    }
    ch(is)
}

/// Skips to the `;` ending an entry and reads the next character.
fn skip_entry(is: &mut Istream<'_>) -> Result<u8, ParseError> {
    let mut c = ch(is)?;
    while c != b';' {
        c = ch(is)?;
    }
    ch(is)
}

impl NetRule {
    fn empty() -> Self {
        Self {
            quality: 0,
            name: String::new(),
            points: Vec::new(),
            lines: Vec::new(),
            freezone: Vec::new(),
            freezonelimit: Vec::new(),
            freezone_i: Vec::new(),
            transfreezone: Vec::new(),
            dellines: Vec::new(),
            elements: Vec::new(),
            tolerances: Vec::new(),
            linetolerances: Vec::new(),
            orientations: Vec::new(),
            oldutonewu: DenseMatrix::new(0, 0),
            oldutofreearea: DenseMatrix::new(0, 0),
            oldutofreearealimit: DenseMatrix::new(0, 0),
            oldutofreearea_i: Vec::new(),
            freesetinequ: Vec::new(),
            linevecs: Vec::new(),
            noldp: 0,
            noldl: 0,
            fzminx: 0.0,
            fzmaxx: 0.0,
            fzminy: 0.0,
            fzmaxy: 0.0,
            lnearness: Vec::new(),
        }
    }

    /// Reads a rule after the keyword `rule` (`LoadRule`).
    pub fn load(is: &mut Istream<'_>) -> Result<Self, ParseError> {
        let mut r = Self::empty();
        let mut tempoldutonewu = DenseMatrix::new(20, 20);
        let mut tempoldutofreearea = DenseMatrix::new(20, 20);
        let mut tempoldutofreearealimit = DenseMatrix::new(20, 20);

        is.get_until(b'"');
        is.get_char();
        r.name = is.get_until(b'"').to_owned();
        is.get_char();

        while let Some(buf) = is.word() {
            match buf {
                "quality" => r.quality = is.int()?,
                "mappoints" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        r.points.push(point(is)?);
                        r.noldp += 1;
                        let mut tol = ThreeFloat { f1: 1.0, f2: 0.0, f3: 1.0 };
                        c = ch(is)?;
                        while c != b';' {
                            if c == b'{' {
                                tol = three_float(is)?;
                            } else if c == b'd' {
                                ch(is)?;
                                ch(is)?;
                            }
                            c = ch(is)?;
                        }
                        r.tolerances.push(tol);
                        c = ch(is)?;
                    }
                    is.putback();
                }
                "maplines" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let lin = line(is)?;
                        r.lines.push(lin);
                        r.linevecs.push(r.points[pt(lin[1])] - r.points[pt(lin[0])]);
                        r.noldl += 1;
                        let mut tol = ThreeFloat::default();
                        c = ch(is)?;
                        while c != b';' {
                            if c == b'{' {
                                tol = three_float(is)?;
                            } else if c == b'd' {
                                r.dellines.push(r.noldl as i32);
                                ch(is)?;
                                ch(is)?;
                            }
                            c = ch(is)?;
                        }
                        r.linetolerances.push(tol);
                        c = ch(is)?;
                    }
                    is.putback();
                }
                "newpoints" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        r.points.push(point(is)?);
                        let row = 2 * (r.points.len() - r.noldp);
                        c = two_matrix_lines(is, &mut tempoldutonewu, row)?;
                    }
                    is.putback();
                }
                "newlines" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let lin = line(is)?;
                        r.lines.push(lin);
                        r.linevecs.push(r.points[pt(lin[1])] - r.points[pt(lin[0])]);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "freearea" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let p = point(is)?;
                        r.freezone.push(p);
                        r.freezonelimit.push(p);
                        let row = 2 * r.freezone.len();
                        c = two_matrix_lines(is, &mut tempoldutofreearea, row)?;
                    }
                    tempoldutofreearealimit = tempoldutofreearea.clone();
                    is.putback();
                }
                "freearea2" => {
                    let mut c = ch(is)?;
                    let mut freepi = 0;
                    tempoldutofreearealimit.fill(0.0);
                    while c == b'(' {
                        freepi += 1;
                        r.freezonelimit[freepi - 1] = point(is)?;
                        c = two_matrix_lines(is, &mut tempoldutofreearealimit, 2 * freepi)?;
                    }
                    is.putback();
                }
                "elements" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let mut el = RuleElement2d::new(3);
                        el[0] = rpi(is)?;
                        c = ch(is)?;
                        if c == b',' {
                            el[1] = rpi(is)?;
                            c = ch(is)?;
                        }
                        if c == b',' {
                            el[2] = rpi(is)?;
                            c = ch(is)?;
                        }
                        if c == b',' {
                            el.set_np(4);
                            el[3] = rpi(is)?;
                            ch(is)?;
                        }
                        r.elements.push(el);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "orientations" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let a = rpi(is)?;
                        ch(is)?;
                        let b = rpi(is)?;
                        ch(is)?;
                        let d = rpi(is)?;
                        ch(is)?;
                        r.orientations.push([a, b, d]);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "endrule" => break,
                other => return Err(is.error(format!("unknown token {other} in rule {}", r.name))),
            }
        }

        let (np, noldp, nfz) = (r.points.len(), r.noldp, r.freezone.len());
        r.oldutonewu = DenseMatrix::new(2 * (np - noldp), 2 * noldp);
        r.oldutofreearea = DenseMatrix::new(2 * nfz, 2 * noldp);
        r.oldutofreearealimit = DenseMatrix::new(2 * nfz, 2 * noldp);
        for i in 1..=r.oldutonewu.height() {
            for j in 1..=r.oldutonewu.width() {
                r.oldutonewu.set(i, j, tempoldutonewu.get(i, j));
            }
        }
        for i in 1..=r.oldutofreearea.height() {
            for j in 1..=r.oldutofreearea.width() {
                r.oldutofreearea.set(i, j, tempoldutofreearea.get(i, j));
                r.oldutofreearealimit.set(i, j, tempoldutofreearealimit.get(i, j));
            }
        }
        r.freesetinequ = vec![[0.0; 3]; nfz];

        let mut pnearness = vec![1000; noldp];
        for j in 1..=2 {
            pnearness[pt(r.point_nr(1, j))] = 0;
        }
        loop {
            let mut ok = true;
            for i in 1..=r.noldl {
                let mut minn = 1000;
                for j in 1..=2 {
                    minn = minn.min(pnearness[pt(r.point_nr(i, j))]);
                }
                for j in 1..=2 {
                    let k = pt(r.point_nr(i, j));
                    if pnearness[k] > minn + 1 {
                        ok = false;
                        pnearness[k] = minn + 1;
                    }
                }
            }
            if ok {
                break;
            }
        }
        r.lnearness =
            (1..=r.noldl).map(|i| pnearness[pt(r.point_nr(i, 1))] + pnearness[pt(r.point_nr(i, 2))]).collect();

        for i in 0..10 {
            let lam1 = 1.0 / (i + 1) as f64;
            let (h, w) = (r.oldutofreearea.height(), r.oldutofreearea.width());
            let mut mati = DenseMatrix::new(h, w);
            for j in 0..h {
                for k in 0..w {
                    *mati.at_mut(j, k) =
                        lam1 * r.oldutofreearea.at(j, k) + (1.0 - lam1) * r.oldutofreearealimit.at(j, k);
                }
            }
            r.oldutofreearea_i.push(mati);
            r.freezone_i
                .push((0..nfz).map(|j| r.freezonelimit[j] + (r.freezone[j] - r.freezonelimit[j]) * lam1).collect());
        }
        Ok(r)
    }

    /// Name.
    pub fn name(&self) -> &str {
        &self.name
    }
    /// Quality class from which on the rule may be used.
    pub fn quality(&self) -> i32 {
        self.quality
    }
    /// Number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.points.len()
    }
    /// Number of lines (`GetNL`).
    pub fn nl(&self) -> usize {
        self.lines.len()
    }
    /// Number of elements (`GetNE`).
    pub fn ne(&self) -> usize {
        self.elements.len()
    }
    /// Number of mapped points (`GetNOldP`).
    pub fn noldp(&self) -> usize {
        self.noldp
    }
    /// Number of mapped lines (`GetNOldL`).
    pub fn noldl(&self) -> usize {
        self.noldl
    }
    /// Number of deleted lines (`GetNDelL`).
    pub fn ndell(&self) -> usize {
        self.dellines.len()
    }
    /// Number of orientation tests (`GetNOrientations`).
    pub fn norientations(&self) -> usize {
        self.orientations.len()
    }
    /// Nearness of mapped line `li` (1-based) to the base line.
    pub fn lnearness(&self, li: usize) -> i32 {
        self.lnearness[li - 1]
    }
    /// Point `pi`.
    pub fn point(&self, pi: RulePointIndex) -> &Point2 {
        &self.points[pt(pi)]
    }
    /// Line `i` (1-based).
    pub fn line(&self, i: usize) -> [RulePointIndex; 2] {
        self.lines[i - 1]
    }
    /// Element `i` (1-based).
    pub fn element(&self, i: usize) -> &RuleElement2d {
        &self.elements[i - 1]
    }
    /// Orientation test `i` (1-based).
    pub fn orientation(&self, i: usize) -> [RulePointIndex; 3] {
        self.orientations[i - 1]
    }
    /// Deleted line `i` (1-based), as a 1-based mapped line number.
    pub fn del_line(&self, i: usize) -> i32 {
        self.dellines[i - 1]
    }
    /// End point `endp` (1-based) of line `ln` (1-based) (`GetPointNr`).
    pub fn point_nr(&self, ln: usize, endp: usize) -> RulePointIndex {
        self.lines[ln - 1][endp - 1]
    }
    /// Map from the mapped points' displacements to the new points'.
    pub fn old_u_to_new_u(&self) -> &DenseMatrix {
        &self.oldutonewu
    }
    /// The transformed free zone of the last
    /// [`set_free_zone_transformation`](Self::set_free_zone_transformation).
    pub fn trans_free_zone(&self) -> &[Point2] {
        &self.transfreezone
    }

    /// Weighted squared distance of `p` from rule point `pi`
    /// (`CalcPointDist`).
    pub fn calc_point_dist(&self, pi: RulePointIndex, p: &Point2) -> f64 {
        let q = self.points[pt(pi)];
        let dx = p[0] - q[0];
        let dy = p[1] - q[1];
        let t = &self.tolerances[pt(pi)];
        f64::from(t.f1) * dx * dx + f64::from(t.f2) * dx * dy + f64::from(t.f3) * dy * dy
    }

    /// Weighted squared deviation of `v` from mapped line `li` (1-based),
    /// in `float` (`CalcLineError`).
    pub fn calc_line_error(&self, li: usize, v: &Vec2) -> f32 {
        let dx = (v[0] - self.linevecs[li - 1][0]) as f32;
        let dy = (v[1] - self.linevecs[li - 1][1]) as f32;
        let t = &self.linetolerances[li - 1];
        t.f1 * dx * dx + t.f2 * dx * dy + t.f3 * dy * dy
    }

    /// Moves the free zone by the displacements `devp` of the mapped
    /// points, shrunk towards the limit zone by tolerance class `tolclass`
    /// (`SetFreeZoneTransformation`).
    pub fn set_free_zone_transformation(&mut self, devp: &[f64], tolclass: i32) {
        let lam1 = 1.0 / f64::from(tolclass);
        let lam2 = 1.0 - lam1;
        let vs = self.oldutofreearea.height();
        let mut devfree = vec![0.0; vs];
        let fzs = self.freezone.len();
        self.transfreezone.resize(fzs, Point2::default());
        if tolclass as usize <= self.oldutofreearea_i.len() {
            self.oldutofreearea_i[tolclass as usize - 1].mult(devp, &mut devfree);
            let fzi = &self.freezone_i[tolclass as usize - 1];
            for i in 0..fzs {
                self.transfreezone[i] = Point2::new(fzi[i][0] + devfree[2 * i], fzi[i][1] + devfree[2 * i + 1]);
            }
        } else {
            let mut devfree1 = vec![0.0; vs];
            let mut devfree2 = vec![0.0; vs];
            self.oldutofreearea.mult(devp, &mut devfree1);
            self.oldutofreearealimit.mult(devp, &mut devfree2);
            for i in 0..vs {
                devfree[i] = lam1 * devfree1[i] + lam2 * devfree2[i];
            }
            for i in 0..fzs {
                let (fz, fzl) = (self.freezone[i], self.freezonelimit[i]);
                self.transfreezone[i] = Point2::new(
                    lam1 * fz[0] + lam2 * fzl[0] + devfree[2 * i],
                    lam1 * fz[1] + lam2 * fzl[1] + devfree[2 * i + 1],
                );
            }
        }

        if fzs > 0 {
            self.fzminx = self.transfreezone[0][0] as f32;
            self.fzmaxx = self.fzminx;
            self.fzminy = self.transfreezone[0][1] as f32;
            self.fzmaxy = self.fzminy;
        }
        for i in 1..fzs {
            let t = self.transfreezone[i];
            if t[0] > f64::from(self.fzmaxx) {
                self.fzmaxx = t[0] as f32;
            }
            if t[0] < f64::from(self.fzminx) {
                self.fzminx = t[0] as f32;
            }
            if t[1] > f64::from(self.fzmaxy) {
                self.fzmaxy = t[1] as f32;
            }
            if t[1] < f64::from(self.fzminy) {
                self.fzminy = t[1] as f32;
            }
        }

        for i in 0..fzs {
            let p1 = self.transfreezone[i];
            let p2 = self.transfreezone[(i + 1) % fzs];
            let mut vn = Vec2::new(p2[1] - p1[1], p1[0] - p2[0]);
            let len2 = vn.length2();
            if len2 < 1e-10 {
                self.freesetinequ[i] = [0.0, 0.0, -1.0];
            } else {
                vn /= len2.sqrt();
                self.freesetinequ[i] = [vn[0], vn[1], -(p1[0] * vn[0] + p1[1] * vn[1])];
            }
        }
    }

    /// Is `p` inside the transformed free zone? (`IsInFreeZone`)
    pub fn is_in_free_zone(&self, p: &Point2) -> bool {
        if p[0] < f64::from(self.fzminx)
            || p[0] > f64::from(self.fzmaxx)
            || p[1] < f64::from(self.fzminy)
            || p[1] > f64::from(self.fzmaxy)
        {
            return false;
        }
        for i in 0..self.transfreezone.len() {
            let q = &self.freesetinequ[i];
            if q[0] * p[0] + q[1] * p[1] + q[2] > 0.0 {
                return false;
            }
        }
        true
    }

    /// Does the segment `p1 p2` meet the transformed free zone?
    /// (`IsLineInFreeZone`)
    pub fn is_line_in_free_zone(&self, p1: &Point2, p2: &Point2) -> bool {
        let (minx, maxx, miny, maxy) =
            (f64::from(self.fzminx), f64::from(self.fzmaxx), f64::from(self.fzminy), f64::from(self.fzmaxy));
        if (p1[0] > maxx && p2[0] > maxx)
            || (p1[0] < minx && p2[0] < minx)
            || (p1[1] > maxy && p2[1] > maxy)
            || (p1[1] < miny && p2[1] < miny)
        {
            return false;
        }
        self.is_line_in_free_zone2(p1, p2)
    }

    /// `IsLineInFreeZone2`
    fn is_line_in_free_zone2(&self, p1: &Point2, p2: &Point2) -> bool {
        let (minx, maxx, miny, maxy) =
            (f64::from(self.fzminx), f64::from(self.fzmaxx), f64::from(self.fzminy), f64::from(self.fzmaxy));
        if (p1[0] > maxx && p2[0] > maxx)
            || (p1[0] < minx && p2[0] < minx)
            || (p1[1] > maxy && p2[1] > maxy)
            || (p1[1] < miny && p2[1] < miny)
        {
            return false;
        }
        for i in 0..self.transfreezone.len() {
            let q = &self.freesetinequ[i];
            if q[0] * p1[0] + q[1] * p1[1] + q[2] > -1e-8 && q[0] * p2[0] + q[1] * p2[1] + q[2] > -1e-8 {
                return false;
            }
        }
        let mut nx = p2[1] - p1[1];
        let mut ny = -(p2[0] - p1[0]);
        let nl = (nx * nx + ny * ny).sqrt();
        if nl > 1e-8 {
            nx /= nl;
            ny /= nl;
            let c = -(p1[0] * nx + p1[1] * ny);
            let mut allleft = true;
            let mut allright = true;
            for t in &self.transfreezone {
                let left = t[0] * nx + t[1] * ny + c < 1e-7;
                let right = t[0] * nx + t[1] * ny + c > -1e-7;
                if !left {
                    allleft = false;
                }
                if !right {
                    allright = false;
                }
            }
            if allleft || allright {
                return false;
            }
        }
        true
    }

    /// Is the transformed free zone convex (counter-clockwise)?
    /// (`ConvexFreeZone`)
    pub fn convex_free_zone(&self) -> bool {
        let t = &self.transfreezone;
        let n = t.len();
        for i in 1..=n {
            if !ccw_eps(&t[i - 1], &t[i % n], &t[(i + 1) % n], 1e-7) {
                return false;
            }
        }
        true
    }
}

#[inline]
fn pt(pi: RulePointIndex) -> usize {
    pi.idx().expect("invalid rule point")
}

/// Reads all rules of a rule file (`Meshing2::LoadRules`).
pub fn load_rules2(text: &str) -> Result<Vec<NetRule>, ParseError> {
    let is = &mut Istream::new(text);
    let mut rules = Vec::new();
    while let Some(buf) = is.word() {
        if buf == "rule" {
            rules.push(NetRule::load(is)?);
        }
    }
    Ok(rules)
}

/// The built-in 2D rule sets (`rules/*.rls`).
pub mod builtin {
    /// Triangles (`triarules`).
    pub const TRIARULES: &str = include_str!("../rules/triarules.rls");
    /// Quadrilaterals (`quadrules`).
    pub const QUADRULES: &str = include_str!("../rules/quadrules.rls");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builtin_rules_parse() {
        let tri = load_rules2(builtin::TRIARULES).expect("triangle rules");
        assert!(!tri.is_empty());
        assert_eq!(tri[0].name(), "Free Triangle (1)");
        assert_eq!(tri[0].noldp(), 2);
        assert_eq!(tri[0].np(), 3);
        let quad = load_rules2(builtin::QUADRULES).expect("quad rules");
        assert!(!quad.is_empty());
    }
}
