//! The `.geo` parser (`csgparser.hpp` / `csgparser.cpp`).

use std::rc::Rc;

use netgen_gprim::spline::{CircleSeg, GeomPoint2, SplineSeg, SplineSeg3};
use netgen_gprim::spline3d::{SplineSeg3d, SplineSeg3dEnum};
use netgen_gprim::{BBox, Point2, Point3, Transformation, Vec3};

use crate::algprim::{Cone, Cylinder, Ellipsoid, EllipticCone, EllipticCylinder, Plane, Sphere, Torus};
use crate::brick::Brick;
use crate::csgeom::{BcModification, CsGeometry, Flags, SingularEdgeSpec, SingularFaceSpec, SingularPointSpec};
use crate::extrusion::Extrusion;
use crate::identify::Identification;
use crate::polyhedra::Polyhedra;
use crate::revolution::Revolution;
use crate::solid::{Solid, SolidOp};
use crate::surface::Primitive;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Tok {
    Char(u8),
    Num,
    Str,
    Primitive(Prim),
    Or,
    And,
    Not,
    Singular,
    Edge,
    Point,
    Face,
    Identify,
    CloseSurfaces,
    CloseEdges,
    Periodic,
    Solid,
    Reco,
    Tlo,
    Curve2d,
    Curve3d,
    BoundingBox,
    BoundaryCondition,
    BoundaryConditionName,
    Define,
    Constant,
    End,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Prim {
    Sphere,
    Cylinder,
    Plane,
    EllipticCylinder,
    Ellipsoid,
    Cone,
    EllipticCone,
    OrthoBrick,
    Polyhedron,
    Torus,
    Tube,
    Gencyl,
    Extrusion,
    Revolution,
    Translate,
    MultiTranslate,
    Rotate,
    MultiRotate,
}

const KEYWORDS: &[(&str, Tok)] = &[
    ("algebraic3d", Tok::Reco),
    ("solid", Tok::Solid),
    ("tlo", Tok::Tlo),
    ("curve2d", Tok::Curve2d),
    ("curve3d", Tok::Curve3d),
    ("boundingbox", Tok::BoundingBox),
    ("or", Tok::Or),
    ("and", Tok::And),
    ("not", Tok::Not),
    ("singular", Tok::Singular),
    ("edge", Tok::Edge),
    ("face", Tok::Face),
    ("point", Tok::Point),
    ("identify", Tok::Identify),
    ("closesurfaces", Tok::CloseSurfaces),
    ("closeedges", Tok::CloseEdges),
    ("periodic", Tok::Periodic),
    ("boundarycondition", Tok::BoundaryCondition),
    ("boundaryconditionname", Tok::BoundaryConditionName),
    ("define", Tok::Define),
    ("constant", Tok::Constant),
];

const PRIMITIVES: &[(&str, Prim)] = &[
    ("plane", Prim::Plane),
    ("sphere", Prim::Sphere),
    ("cylinder", Prim::Cylinder),
    ("cone", Prim::Cone),
    ("ellipticcone", Prim::EllipticCone),
    ("ellipticcylinder", Prim::EllipticCylinder),
    ("ellipsoid", Prim::Ellipsoid),
    ("orthobrick", Prim::OrthoBrick),
    ("polyhedron", Prim::Polyhedron),
    ("torus", Prim::Torus),
    ("tube", Prim::Tube),
    ("gencyl", Prim::Gencyl),
    ("extrusion", Prim::Extrusion),
    ("revolution", Prim::Revolution),
    ("translate", Prim::Translate),
    ("multitranslate", Prim::MultiTranslate),
    ("rotate", Prim::Rotate),
    ("multirotate", Prim::MultiRotate),
];

/// A parse error.
#[derive(Debug, Clone)]
pub struct ParseError(pub String);

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ParseError {}

type PResult<T> = Result<T, ParseError>;

/// `CSGScanner`
struct Scanner<'a> {
    s: &'a [u8],
    pos: usize,
    token: Tok,
    num_value: f64,
    string_value: String,
    linenum: i32,
}

impl<'a> Scanner<'a> {
    fn new(s: &'a str) -> Self {
        Self { s: s.as_bytes(), pos: 0, token: Tok::End, num_value: 0.0, string_value: String::new(), linenum: 1 }
    }

    fn get(&mut self) -> Option<u8> {
        let c = self.s.get(self.pos).copied();
        self.pos += 1;
        c
    }

    /// Reads a number as `istream >> double` does.
    fn read_number(&mut self) -> f64 {
        let start = self.pos;
        let mut i = self.pos;
        while i < self.s.len() && (self.s[i].is_ascii_digit() || self.s[i] == b'.') {
            i += 1;
        }
        if i < self.s.len() && (self.s[i] == b'e' || self.s[i] == b'E') {
            let mut j = i + 1;
            if j < self.s.len() && (self.s[j] == b'+' || self.s[j] == b'-') {
                j += 1;
            }
            if j < self.s.len() && self.s[j].is_ascii_digit() {
                while j < self.s.len() && self.s[j].is_ascii_digit() {
                    j += 1;
                }
                i = j;
            }
        }
        self.pos = i;
        std::str::from_utf8(&self.s[start..i]).ok().and_then(|t| t.parse().ok()).unwrap_or(0.0)
    }

    /// `ReadNext`
    fn read_next(&mut self) {
        let mut ch;
        loop {
            let Some(c) = self.get() else {
                self.token = Tok::End;
                return;
            };
            ch = c;
            if ch == b'\n' {
                self.linenum += 1;
            }
            if ch == b'#' {
                while ch != b'\n' {
                    let Some(c) = self.get() else {
                        self.token = Tok::End;
                        return;
                    };
                    ch = c;
                }
                self.linenum += 1;
            }
            if !ch.is_ascii_whitespace() && ch != 0x0b {
                break;
            }
        }
        match ch {
            b'(' | b')' | b'[' | b']' | b'-' | b'=' | b',' | b';' => self.token = Tok::Char(ch),
            _ => {
                if ch.is_ascii_digit() || ch == b'.' {
                    self.pos -= 1;
                    self.num_value = self.read_number();
                    self.token = Tok::Num;
                    return;
                }
                if ch.is_ascii_alphabetic() {
                    self.string_value = String::from(ch as char);
                    loop {
                        match self.s.get(self.pos) {
                            Some(&c) if c.is_ascii_alphanumeric() || c == b'_' => {
                                self.string_value.push(c as char);
                                self.pos += 1;
                            }
                            _ => break,
                        }
                    }
                }
                if let Some((_, t)) = KEYWORDS.iter().find(|(n, _)| *n == self.string_value) {
                    self.token = *t;
                    return;
                }
                if let Some((_, p)) = PRIMITIVES.iter().find(|(n, _)| *n == self.string_value) {
                    self.token = Tok::Primitive(*p);
                    return;
                }
                self.token = Tok::Str;
            }
        }
    }

    fn error<T>(&self, err: &str) -> PResult<T> {
        Err(ParseError(format!("Parsing error in line {}: \n{}\n", self.linenum, err)))
    }

    fn parse_char(&mut self, ch: u8) -> PResult<()> {
        if self.token != Tok::Char(ch) {
            return self.error(&format!("token '{}' expected", ch as char));
        }
        self.read_next();
        Ok(())
    }

    fn parse_number(&mut self) -> PResult<f64> {
        if self.token == Tok::Char(b'-') {
            self.read_next();
            return Ok(-self.parse_number()?);
        }
        if self.token != Tok::Num {
            return self.error("number expected");
        }
        let v = self.num_value;
        self.read_next();
        Ok(v)
    }

    fn parse_int(&mut self) -> PResult<i32> {
        Ok(self.parse_number()? as i32)
    }

    fn parse_vec(&mut self) -> PResult<Vec3> {
        let x = self.parse_number()?;
        self.parse_char(b',')?;
        let y = self.parse_number()?;
        self.parse_char(b',')?;
        let z = self.parse_number()?;
        Ok(Vec3::new(x, y, z))
    }

    fn parse_point(&mut self) -> PResult<Point3> {
        let v = self.parse_vec()?;
        Ok(Point3::new(v[0], v[1], v[2]))
    }
}

struct Parser<'a> {
    scan: Scanner<'a>,
    geom: CsGeometry,
}

impl Parser<'_> {
    fn add(&mut self, prim: Box<dyn Primitive>) -> Rc<Solid> {
        let pi = self.geom.add_primitive(prim);
        Solid::term(&self.geom.prims, pi)
    }

    /// `Solid::Copy`
    fn copy_solid(&mut self, s: &Solid) -> Rc<Solid> {
        match &s.op {
            SolidOp::Term(p) | SolidOp::TermRef(p) => {
                let nprim = self.geom.prims[*p].copy_prim();
                self.add(nprim)
            }
            SolidOp::Section(a, b) => {
                let (a, b) = (self.copy_solid(a), self.copy_solid(b));
                Solid::new(SolidOp::Section(a, b))
            }
            SolidOp::Union(a, b) => {
                let (a, b) = (self.copy_solid(a), self.copy_solid(b));
                Solid::new(SolidOp::Union(a, b))
            }
            SolidOp::Sub(a) => {
                let a = self.copy_solid(a);
                Solid::new(SolidOp::Sub(a))
            }
            SolidOp::Root(a) => self.copy_solid(a),
        }
    }

    /// `Solid::Transform`
    fn transform_solid(&mut self, s: &Solid, trans: &Transformation<3>) {
        match &s.op {
            SolidOp::Term(p) | SolidOp::TermRef(p) => self.geom.prims[*p].transform(trans),
            SolidOp::Section(a, b) | SolidOp::Union(a, b) => {
                self.transform_solid(a, trans);
                self.transform_solid(b, trans);
            }
            SolidOp::Sub(a) | SolidOp::Root(a) => self.transform_solid(a, trans),
        }
    }

    fn expect(&mut self, ch: u8) -> PResult<()> {
        self.scan.parse_char(ch)
    }

    /// `ParsePrimary`
    fn parse_primary(&mut self) -> PResult<Rc<Solid>> {
        let s = &mut self.scan;
        match s.token {
            Tok::Primitive(Prim::Tube | Prim::Gencyl) => {
                // upstream's parser has no case for these keywords
                let name = s.string_value.clone();
                s.error(&format!("unknown primary {name}"))
            }
            Tok::Primitive(p) => {
                s.read_next();
                match p {
                    Prim::Plane => {
                        self.expect(b'(')?;
                        let p = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let v = self.scan.parse_vec()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Plane::new(p, v))))
                    }
                    Prim::Cylinder => {
                        self.expect(b'(')?;
                        let pa = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let pb = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let r = self.scan.parse_number()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Cylinder::new(pa, pb, r))))
                    }
                    Prim::EllipticCylinder => {
                        self.expect(b'(')?;
                        let pa = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let vl = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let vs = self.scan.parse_vec()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(EllipticCylinder::new(pa, vl, vs))))
                    }
                    Prim::Ellipsoid => {
                        self.expect(b'(')?;
                        let pa = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let v1 = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let v2 = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let v3 = self.scan.parse_vec()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Ellipsoid::new(pa, v1, v2, v3))))
                    }
                    Prim::Cone => {
                        self.expect(b'(')?;
                        let pa = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let ra = self.scan.parse_number()?;
                        self.expect(b';')?;
                        let pb = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let rb = self.scan.parse_number()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Cone::new(pa, pb, ra, rb))))
                    }
                    Prim::EllipticCone => {
                        self.expect(b'(')?;
                        let a = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let vl = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let vs = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let h = self.scan.parse_number()?;
                        self.expect(b';')?;
                        let vlr = self.scan.parse_number()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(EllipticCone::new(a, vl, vs, h, vlr))))
                    }
                    Prim::Sphere => {
                        self.expect(b'(')?;
                        let p = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let r = self.scan.parse_number()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Sphere::new(p, r))))
                    }
                    Prim::OrthoBrick => {
                        self.expect(b'(')?;
                        let pa = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let pb = self.scan.parse_point()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Brick::ortho(pa, pb))))
                    }
                    Prim::Torus => {
                        self.expect(b'(')?;
                        let pc = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let vn = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let big_r = self.scan.parse_number()?;
                        self.expect(b';')?;
                        let r = self.scan.parse_number()?;
                        self.expect(b')')?;
                        Ok(self.add(Box::new(Torus::new(pc, vn, big_r, r))))
                    }
                    Prim::Translate => {
                        self.expect(b'(')?;
                        let v = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let sol1 = self.parse_solid()?;
                        self.expect(b')')?;
                        let nsol = self.copy_solid(&sol1);
                        self.transform_solid(&nsol, &Transformation::translation(v));
                        Ok(nsol)
                    }
                    Prim::Rotate => {
                        self.expect(b'(')?;
                        let c = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let v = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let sol1 = self.parse_solid()?;
                        self.expect(b')')?;
                        let nsol = self.copy_solid(&sol1);
                        self.transform_solid(&nsol, &Transformation::euler_rotation(&c, v[0], v[1], v[2]));
                        Ok(nsol)
                    }
                    Prim::MultiTranslate => {
                        self.expect(b'(')?;
                        let v = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let n = self.scan.parse_int()?;
                        self.expect(b';')?;
                        let sol1 = self.parse_solid()?;
                        self.expect(b')')?;
                        let mut hsol = sol1.clone();
                        for i in 1..=n {
                            let nsol = self.copy_solid(&sol1);
                            self.transform_solid(&nsol, &Transformation::translation(f64::from(i) * v));
                            hsol = Solid::new(SolidOp::Union(hsol, nsol));
                        }
                        Ok(hsol)
                    }
                    Prim::MultiRotate => {
                        self.expect(b'(')?;
                        let c = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let v = self.scan.parse_vec()?;
                        self.expect(b';')?;
                        let n = self.scan.parse_int()?;
                        self.expect(b';')?;
                        let sol1 = self.parse_solid()?;
                        self.expect(b')')?;
                        let trans = Transformation::euler_rotation(&c, v[0], v[1], v[2]);
                        let mut multi = Transformation::translation(Vec3::new(0., 0., 0.));
                        let mut hsol = sol1.clone();
                        for _ in 0..n {
                            let nsol = self.copy_solid(&sol1);
                            self.transform_solid(&nsol, &multi);
                            hsol = Solid::new(SolidOp::Union(hsol, nsol));
                            let ht = multi;
                            multi = Transformation::combine(&trans, &ht);
                        }
                        Ok(hsol)
                    }
                    Prim::Revolution => {
                        self.expect(b'(')?;
                        let p0 = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let p1 = self.scan.parse_point()?;
                        self.expect(b';')?;
                        let spline = self.scan.string_value.clone();
                        self.scan.read_next();
                        self.expect(b')')?;
                        let Some(spl) = self.geom.spline_curve2d(&spline) else {
                            return self.scan.error(&format!("2D Spline curve not found: {spline}"));
                        };
                        Ok(self.add(Box::new(Revolution::new(p0, p1, &spl))))
                    }
                    Prim::Extrusion => {
                        self.expect(b'(')?;
                        let epath = self.scan.string_value.clone();
                        self.scan.read_next();
                        self.expect(b';')?;
                        let profile = self.scan.string_value.clone();
                        self.scan.read_next();
                        self.expect(b';')?;
                        let z_dir = self.scan.parse_vec()?;
                        self.expect(b')')?;
                        let Some(prof) = self.geom.spline_curve2d(&profile) else {
                            return self.scan.error(&format!("2D Spline curve not found: {profile}"));
                        };
                        let Some(path) = self.geom.spline_curve3d(&epath) else {
                            return self.scan.error(&format!("2D Spline curve not found: {epath}"));
                        };
                        Ok(self.add(Box::new(Extrusion::new(path, &prof, z_dir))))
                    }
                    Prim::Polyhedron => {
                        self.expect(b'(')?;
                        let mut polyhedron = Polyhedra::new();
                        loop {
                            let p = self.scan.parse_point()?;
                            self.expect(b';')?;
                            polyhedron.add_point(p);
                            if self.scan.token == Tok::Char(b';') {
                                self.scan.read_next();
                                break;
                            }
                        }
                        let mut inputface = 0;
                        loop {
                            let mut pnums = Vec::new();
                            for i in 0..3 {
                                pnums.push(self.scan.parse_number()? as i32);
                                if i < 2 {
                                    self.expect(b',')?;
                                }
                            }
                            if self.scan.token == Tok::Char(b',') {
                                self.expect(b',')?;
                                pnums.push(self.scan.parse_number()? as i32);
                            }
                            let mut cleaned: Vec<i32> = Vec::new();
                            for &q in &pnums {
                                if !cleaned.contains(&q) {
                                    cleaned.push(q);
                                }
                            }
                            let c = |i: usize| (cleaned[i] - 1) as usize;
                            let res = match cleaned.len() {
                                3 => polyhedron.add_face(c(0), c(1), c(2), inputface).map(|_| ()),
                                4 => polyhedron
                                    .add_face(c(0), c(1), c(2), inputface)
                                    .and_then(|_| polyhedron.add_face(c(0), c(2), c(3), inputface))
                                    .map(|_| ()),
                                _ => Err(format!(
                                    "Something wrong with polyhedron face:{}",
                                    pnums.iter().map(|q| format!(" {q}")).collect::<String>()
                                )),
                            };
                            if let Err(e) = res {
                                return Err(ParseError(e));
                            }
                            if self.scan.token == Tok::Char(b')') {
                                self.scan.read_next();
                                break;
                            }
                            self.scan.read_next();
                            inputface += 1;
                        }
                        Ok(self.add(Box::new(polyhedron)))
                    }
                    Prim::Tube | Prim::Gencyl => unreachable!(),
                }
            }
            Tok::Str if self.geom.solid(&s.string_value).is_some() => {
                let sol = self.geom.solid(&s.string_value).cloned().unwrap_or_else(|| unreachable!());
                self.scan.read_next();
                Ok(sol)
            }
            Tok::Not => {
                s.read_next();
                let sol1 = self.parse_primary()?;
                Ok(Solid::new(SolidOp::Sub(sol1)))
            }
            Tok::Char(b'(') => {
                s.read_next();
                let sol1 = self.parse_solid()?;
                self.scan.read_next();
                Ok(sol1)
            }
            _ => {
                let name = s.string_value.clone();
                s.error(&format!("not a primary, name = {name}"))
            }
        }
    }

    /// `ParseTerm`
    fn parse_term(&mut self) -> PResult<Rc<Solid>> {
        let mut sol = self.parse_primary()?;
        while self.scan.token == Tok::And {
            self.scan.read_next();
            let sol2 = self.parse_primary()?;
            sol = Solid::new(SolidOp::Section(sol, sol2));
        }
        Ok(sol)
    }

    /// `ParseSolid`
    fn parse_solid(&mut self) -> PResult<Rc<Solid>> {
        let mut sol = self.parse_term()?;
        while self.scan.token == Tok::Or {
            self.scan.read_next();
            let sol2 = self.parse_term()?;
            sol = Solid::new(SolidOp::Union(sol, sol2));
        }
        Ok(sol)
    }

    /// `LoadSpline<2>`
    fn load_spline2d(&mut self) -> PResult<Vec<SplineSeg>> {
        let nump = self.scan.parse_int()?;
        self.expect(b';')?;
        let mut geompoints = Vec::new();
        for _ in 0..nump {
            let x = self.scan.parse_number()?;
            self.expect(b',')?;
            let y = self.scan.parse_number()?;
            self.expect(b';')?;
            geompoints.push(GeomPoint2::new(Point2::new(x, y), 1.0, 0.0));
        }
        let numseg = self.scan.parse_int()?;
        let mut splines = Vec::new();
        for _ in 0..numseg {
            self.expect(b';')?;
            let pnums = self.scan.parse_int()?;
            self.expect(b',')?;
            let gp = |i: i32| geompoints[(i - 1) as usize].clone();
            if pnums == 2 {
                let pnum1 = self.scan.parse_int()?;
                self.expect(b',')?;
                let pnum2 = self.scan.parse_int()?;
                splines.push(SplineSeg::line(gp(pnum1), gp(pnum2)));
            } else if pnums == 3 || pnums == 4 {
                let pnum1 = self.scan.parse_int()?;
                self.expect(b',')?;
                let pnum2 = self.scan.parse_int()?;
                self.expect(b',')?;
                let pnum3 = self.scan.parse_int()?;
                if pnums == 3 {
                    splines.push(SplineSeg::Spline3(SplineSeg3::new(gp(pnum1), gp(pnum2), gp(pnum3))));
                } else {
                    splines.push(SplineSeg::Circle(CircleSeg::new(gp(pnum1), gp(pnum2), gp(pnum3))));
                }
            } else {
                return self.scan.error("spline segments have 2, 3 or 4 points");
            }
        }
        Ok(splines)
    }

    /// `LoadSpline<3>`
    fn load_spline3d(&mut self) -> PResult<Vec<SplineSeg3dEnum>> {
        let nump = self.scan.parse_int()?;
        self.expect(b';')?;
        let mut pts = Vec::new();
        for _ in 0..nump {
            let x = self.scan.parse_number()?;
            self.expect(b',')?;
            let y = self.scan.parse_number()?;
            self.expect(b',')?;
            let z = self.scan.parse_number()?;
            self.expect(b';')?;
            pts.push(Point3::new(x, y, z));
        }
        let numseg = self.scan.parse_int()?;
        let mut splines = Vec::new();
        for _ in 0..numseg {
            self.expect(b';')?;
            let pnums = self.scan.parse_int()?;
            self.expect(b',')?;
            let gp = |i: i32| pts[(i - 1) as usize];
            if pnums == 2 {
                let pnum1 = self.scan.parse_int()?;
                self.expect(b',')?;
                let pnum2 = self.scan.parse_int()?;
                splines.push(SplineSeg3dEnum::Line { p1: gp(pnum1), p2: gp(pnum2) });
            } else if pnums == 3 {
                let pnum1 = self.scan.parse_int()?;
                self.expect(b',')?;
                let pnum2 = self.scan.parse_int()?;
                self.expect(b',')?;
                let pnum3 = self.scan.parse_int()?;
                splines.push(SplineSeg3dEnum::Spline3(SplineSeg3d::new(gp(pnum1), gp(pnum2), gp(pnum3))));
            } else {
                return self.scan.error("3D spline segments have 2 or 3 points");
            }
        }
        Ok(splines)
    }

    /// `ParseFlags`
    fn parse_flags(&mut self) -> PResult<Flags> {
        let mut flags = Flags::default();
        let s = &mut self.scan;
        while s.token == Tok::Char(b'-') {
            s.read_next();
            let name = s.string_value.clone();
            s.read_next();
            if s.token == Tok::Char(b'=') {
                s.read_next();
                if s.token == Tok::Str {
                    flags.set_string(&name, &s.string_value);
                    s.read_next();
                } else if s.token == Tok::Char(b'[') {
                    s.read_next();
                    if s.token == Tok::Char(b'-') || s.token == Tok::Num {
                        let mut vals = vec![s.parse_number()?];
                        while s.token == Tok::Char(b',') {
                            s.read_next();
                            vals.push(s.parse_number()?);
                        }
                        s.parse_char(b']')?;
                        flags.set_num_list(&name, vals);
                    } else {
                        let mut vals = vec![s.string_value.clone()];
                        s.read_next();
                        while s.token == Tok::Char(b',') {
                            s.read_next();
                            vals.push(s.string_value.clone());
                            s.read_next();
                        }
                        s.parse_char(b']')?;
                        flags.set_string_list(&name, vals);
                    }
                } else if s.token == Tok::Num {
                    flags.set_num(&name, s.num_value);
                    s.read_next();
                }
            } else {
                flags.set_define(&name);
            }
        }
        Ok(flags)
    }

    fn name(&mut self) -> String {
        let n = self.scan.string_value.clone();
        self.scan.read_next();
        n
    }

    fn solid_named(&self, name: &str) -> PResult<Rc<Solid>> {
        match self.geom.solid(name) {
            Some(s) => Ok(s.clone()),
            None => self.scan.error(&format!("unknown solid {name}")),
        }
    }

    fn tlo_by_name(&self, name: &str) -> Option<usize> {
        self.geom.toplevelobjects.iter().position(|t| t.solid.name.as_deref() == Some(name))
    }

    fn statement(&mut self) -> PResult<()> {
        match self.scan.token {
            Tok::Solid => {
                self.scan.read_next();
                if self.scan.token != Tok::Str {
                    return self.scan.error("name identifier expected");
                }
                let solidname = self.name();
                self.expect(b'=')?;
                let solid = self.parse_solid()?;
                let flags = self.parse_flags()?;
                self.geom.set_solid(&solidname, solid);
                self.geom.set_flags(&solidname, &flags);
                self.expect(b';')?;
            }
            Tok::Tlo => {
                self.scan.read_next();
                let name = self.name();
                if self.scan.token != Tok::Str {
                    let flags = self.parse_flags()?;
                    self.expect(b';')?;
                    let Some(sol) = self.geom.solid(&name).cloned() else {
                        return self.scan.error(&format!("Top-Level-Object {name} not defined"));
                    };
                    let tlonr = self.geom.set_top_level_object(sol, None);
                    let tlo = &mut self.geom.toplevelobjects[tlonr];
                    if let Some(col) = flags.num_list("col") {
                        tlo.rgb = [col[0], col[1], col[2]];
                    }
                    if flags.define("transparent") {
                        tlo.transp = true;
                    }
                    tlo.material = flags.string("material").unwrap_or("").to_owned();
                    tlo.layer = flags.num("layer", 1.0) as i32;
                    if flags.num_defined("maxh") {
                        tlo.maxh = flags.num("maxh", 1e10);
                    }
                } else {
                    let surfname = self.name();
                    let flags = self.parse_flags()?;
                    self.expect(b';')?;
                    let si = self.solid_named(&surfname)?.surface_indices(&self.geom.prims);
                    let sol = self.solid_named(&name)?;
                    let tlonr = self.geom.set_top_level_object(sol, Some(si[0] as usize));
                    let tlo = &mut self.geom.toplevelobjects[tlonr];
                    if let Some(col) = flags.num_list("col") {
                        tlo.rgb = [col[0], col[1], col[2]];
                    }
                    if flags.define("transparent") {
                        tlo.transp = true;
                    }
                    if flags.num_defined("maxh") {
                        tlo.maxh = flags.num("maxh", 1e10);
                    }
                    tlo.layer = flags.num("layer", 1.0) as i32;
                    tlo.bc = flags.num("bc", -1.0) as i32;
                    if let Some(bcn) = flags.string("bcname") {
                        tlo.bcname = bcn.to_owned();
                    }
                }
            }
            Tok::Identify => {
                self.scan.read_next();
                match self.scan.token {
                    Tok::CloseSurfaces => {
                        self.scan.read_next();
                        let name1 = self.name();
                        let name2 = self.name();
                        let flags = self.parse_flags()?;
                        self.expect(b';')?;
                        let si1 = self.solid_named(&name1)?.surface_indices(&self.geom.prims);
                        let si2 = self.solid_named(&name2)?.surface_indices(&self.geom.prims);
                        let mut domain = None;
                        if let Some(tlo) = flags.string("tlo") {
                            let sol = self.geom.solid(tlo).cloned();
                            domain = sol.and_then(|s| {
                                self.geom
                                    .toplevelobjects
                                    .iter()
                                    .position(|t| Rc::ptr_eq(&t.solid, &s) && t.surface.is_none())
                            });
                            if domain.is_none() {
                                return self.scan.error("identification needs undefined tlo");
                            }
                        }
                        let nr = self.geom.identifications.len() as i32 + 1;
                        let ident =
                            Identification::close_surfaces(nr, si1[0] as usize, si2[0] as usize, domain, &flags)
                                .map_err(ParseError)?;
                        self.geom.identifications.push(ident);
                    }
                    Tok::Periodic => {
                        self.scan.read_next();
                        let name1 = self.name();
                        let name2 = self.name();
                        self.expect(b';')?;
                        let si1 = self.solid_named(&name1)?.surface_indices(&self.geom.prims);
                        let si2 = self.solid_named(&name2)?.surface_indices(&self.geom.prims);
                        let nr = self.geom.identifications.len() as i32 + 1;
                        self.geom.identifications.push(Identification::periodic(nr, si1[0] as usize, si2[0] as usize));
                    }
                    _ => return self.scan.error("keyword 'closesurfaces' or 'periodic' expected"),
                }
            }
            Tok::Singular => {
                self.scan.read_next();
                match self.scan.token {
                    Tok::Face => {
                        self.scan.read_next();
                        let name1 = self.name();
                        let name2 = self.name();
                        let flags = self.parse_flags()?;
                        let factor = f64::from(flags.num("factor", 1.0) as i32);
                        self.expect(b';')?;
                        let Some(sol) = self.geom.solid(&name2).cloned() else {
                            return self.scan.error("unknown solid in singular face definition");
                        };
                        for i in 0..self.geom.toplevelobjects.len() {
                            if self.geom.toplevelobjects[i].solid.name.as_deref() == Some(name1.as_str()) {
                                self.geom.singfaces.push(SingularFaceSpec {
                                    domnr: i as i32 + 1,
                                    sol: sol.clone(),
                                    factor,
                                });
                            }
                        }
                    }
                    Tok::Edge => {
                        self.scan.read_next();
                        let name1 = self.name();
                        let name2 = self.name();
                        let flags = self.parse_flags()?;
                        let factor = f64::from(flags.num("factor", 1.0) as i32);
                        let maxhinit = flags.num("maxh", -1.0);
                        self.expect(b';')?;
                        let s1 = self.geom.solid(&name1).cloned();
                        let s2 = self.geom.solid(&name2).cloned();
                        let mut domnr = -1;
                        if let Some(tlo) = flags.string("tlo") {
                            if let Some(sol) = self.geom.solid(tlo) {
                                for (i, t) in self.geom.toplevelobjects.iter().enumerate() {
                                    if Rc::ptr_eq(&t.solid, sol) {
                                        domnr = i as i32;
                                    }
                                }
                            }
                        }
                        let (Some(sol1), Some(sol2)) = (s1, s2) else {
                            return self.scan.error("unknown solid ins singular edge definition");
                        };
                        self.geom.singedges.push(SingularEdgeSpec { domnr, sol1, sol2, factor, maxhinit });
                    }
                    Tok::Point => {
                        self.scan.read_next();
                        let name1 = self.name();
                        let name2 = self.name();
                        let name3 = self.name();
                        let flags = self.parse_flags()?;
                        let factor = f64::from(flags.num("factor", 1.0) as i32);
                        self.expect(b';')?;
                        let sols = [self.solid_named(&name1)?, self.solid_named(&name2)?, self.solid_named(&name3)?];
                        self.geom.singpoints.push(SingularPointSpec { sols, factor });
                    }
                    _ => return self.scan.error("keyword 'face' or 'edge' or 'point' expected"),
                }
            }
            Tok::Point => {
                self.scan.read_next();
                self.expect(b'(')?;
                let p = self.scan.parse_point()?;
                self.expect(b')')?;
                let flags = self.parse_flags()?;
                let factor = f64::from(flags.num("factor", 0.0) as i32);
                self.expect(b';')?;
                self.geom.add_user_point(p, factor);
            }
            Tok::BoundingBox => {
                self.scan.read_next();
                self.expect(b'(')?;
                let p1 = self.scan.parse_point()?;
                self.expect(b';')?;
                let p2 = self.scan.parse_point()?;
                self.expect(b')')?;
                self.expect(b';')?;
                self.geom.set_bounding_box(BBox::new(p1, p2));
            }
            Tok::Curve2d => {
                self.scan.read_next();
                if self.scan.token != Tok::Str {
                    return self.scan.error("name identifier expected");
                }
                let curvename = self.name();
                self.expect(b'=')?;
                self.expect(b'(')?;
                let spl = self.load_spline2d()?;
                self.expect(b')')?;
                self.expect(b';')?;
                self.geom.set_spline_curve2d(&curvename, spl);
            }
            Tok::Curve3d => {
                self.scan.read_next();
                if self.scan.token != Tok::Str {
                    return self.scan.error("name identifier expected");
                }
                let curvename = self.name();
                self.expect(b'=')?;
                self.expect(b'(')?;
                let spl = self.load_spline3d()?;
                self.expect(b')')?;
                self.expect(b';')?;
                self.geom.set_spline_curve3d(&curvename, spl);
            }
            Tok::BoundaryCondition | Tok::BoundaryConditionName => {
                let named = self.scan.token == Tok::BoundaryConditionName;
                self.scan.read_next();
                let name1 = self.name();
                let name2 = self.name();
                let (bcnr, bcname) = if named {
                    let n = self.name();
                    self.expect(b';')?;
                    (-1, Some(n))
                } else {
                    let num = self.scan.parse_int()?;
                    self.expect(b';')?;
                    (num, None)
                };
                let si = self.solid_named(&name1)?.surface_indices(&self.geom.prims);
                if si.is_empty() {
                    return self.scan.error(&format!("solid \"{name1}\" has no surfaces"));
                }
                let Some(tlonr) = self.tlo_by_name(&name2) else {
                    return self.scan.error(&format!("tlo \"{name2}\" not found"));
                };
                for s in si {
                    self.geom.bcmodifications.push(BcModification {
                        si: s,
                        tlonr: tlonr as i32,
                        bcnr,
                        bcname: bcname.clone(),
                    });
                }
            }
            Tok::Define => {
                self.scan.read_next();
                match self.scan.token {
                    Tok::Constant => {
                        self.scan.read_next();
                        let name = self.name();
                        self.expect(b'=')?;
                        let val = self.scan.parse_number()?;
                        if name == "identprec" {
                            self.geom.set_id_eps(val);
                        }
                    }
                    _ => return self.scan.error("keyword 'constant' expected"),
                }
            }
            _ => self.scan.read_next(),
        }
        Ok(())
    }
}

/// Parses a `.geo` file (`ParseCSG`); `Ok(None)` if it does not start
/// with `algebraic3d`.
pub fn parse_csg(input: &str) -> Result<Option<CsGeometry>, ParseError> {
    let mut p = Parser { scan: Scanner::new(input), geom: CsGeometry::new() };
    p.scan.read_next();
    if p.scan.token != Tok::Reco {
        return Ok(None);
    }
    p.scan.read_next();
    while p.scan.token != Tok::End {
        p.statement()?;
    }
    Ok(Some(p.geom))
}

/// Loads a `.geo` file like netgen's geometry loader: parses it and finds
/// identic surfaces.
pub fn load_geo(input: &str) -> Result<CsGeometry, ParseError> {
    let mut geom = parse_csg(input)?.ok_or_else(|| ParseError("geo-file should start with 'algebraic3d'".into()))?;
    let eps = 1e-8 * geom.max_size();
    geom.find_identic_surfaces(eps);
    Ok(geom)
}
