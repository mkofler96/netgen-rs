//! OpenCascade's BREP text format (`BRepTools::Write`/`BRepTools::Read`,
//! "CASCADE Topology V1" to "V3"), read into solidcore records and written
//! from them, in place of upstream's `LoadOCC_BREP` (`Ng_OCC_Load_BREP`)
//! through OpenCascade.
//!
//! Read: the locations (elementary and composite), the 3D curves (lines,
//! conics, Bézier and B-spline curves, periodic ones too, trimmed curves),
//! the surfaces (planes, cylinders, cones, spheres, tori, linear extrusions,
//! revolutions, Bézier and B-spline surfaces, trimmed surfaces), the 2D
//! curves (lines and B-splines are handed to the assembly as the faces'
//! pcurves, the others are made again), and the shapes: every solid becomes
//! a record; shells and faces outside solids become one surface model whose
//! closed shells bound solids, and whose open faces are sewn
//! (`solidcore_ops::stitch::sew`) into a solid where they close. Polygons
//! and triangulations are skipped. Degenerate edges (a sphere's poles) are
//! left out of their loops. Not read: offset curves and surfaces, edges
//! without a 3D curve that are not degenerate, binary BREP files.
//!
//! Written ([`SolidGeometry::to_brep`]): a version 1 file of every record
//! (one solid, or a compound of them), planes and lines as such, every
//! other surface and curve as its record NURBS form (the parameters the
//! record's pcurves are on), the pcurves as 2D B-splines, and a degenerate
//! edge wherever a loop jumps in the parameters at a vertex (a pole).

// NaN-safe comparisons are written negated on purpose
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::HashMap;
use std::fmt::Write as _;

use solidcore_record::brep::{Brep, Curve, Curve2, Loop, Surface};
use solidcore_step::assembly::{hyperbola_curve, parabola_curve, periodic_edge, spline_curve, spline_surface};
use solidcore_step::assembly::{Assembly, Bound, Kind, SweptSurface};

use crate::import::{
    self, add, clamp_tolerance, cross, dot, flat_knots, frame, norm, scale, sub, unit, Affine, FaceIn, FaceSurface,
    FitTrims, R,
};
use crate::{err, GeometryError, SolidGeometry};

// ---------------------------------------------------------------------
// tokens

struct Tokens<'a> {
    toks: Vec<&'a str>,
    pos: usize,
}

impl<'a> Tokens<'a> {
    fn next(&mut self) -> R<&'a str> {
        let t = self.toks.get(self.pos).copied().ok_or("unexpected end of file")?;
        self.pos += 1;
        Ok(t)
    }

    fn peek(&self) -> Option<&'a str> {
        self.toks.get(self.pos).copied()
    }

    fn real(&mut self) -> R<f64> {
        let t = self.next()?;
        let x: f64 = t.parse().map_err(|_| format!("a number expected, found '{t}'"))?;
        if x.is_finite() {
            Ok(x)
        } else {
            Err(format!("a number out of range: '{t}'"))
        }
    }

    fn int(&mut self) -> R<i64> {
        let t = self.next()?;
        t.parse().map_err(|_| format!("an integer expected, found '{t}'"))
    }

    fn count(&mut self, max: usize) -> R<usize> {
        let n = self.int()?;
        usize::try_from(n).ok().filter(|&n| n <= max).ok_or_else(|| format!("a count out of range: {n}"))
    }

    fn index(&mut self) -> R<usize> {
        self.count(100_000_000)
    }

    fn p3(&mut self) -> R<[f64; 3]> {
        Ok([self.real()?, self.real()?, self.real()?])
    }

    fn p2(&mut self) -> R<[f64; 2]> {
        Ok([self.real()?, self.real()?])
    }

    fn keyword(&mut self, k: &str) -> R<()> {
        let t = self.next()?;
        if t == k {
            Ok(())
        } else {
            Err(format!("'{k}' expected, found '{t}'"))
        }
    }
}

/// Most entries of one table.
const MAX_ENTRIES: usize = 50_000_000;

// ---------------------------------------------------------------------
// geometry

/// An OpenCascade axis placement as written: origin, main direction, x and
/// y directions.
#[derive(Clone, Copy)]
struct Ax3 {
    p: [f64; 3],
    n: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
}

impl Ax3 {
    fn read(t: &mut Tokens<'_>) -> R<Self> {
        Ok(Ax3 { p: t.p3()?, n: t.p3()?, x: t.p3()?, y: t.p3()? })
    }

    /// Whether the main direction is `x × y` (a right-handed placement).
    fn direct(&self) -> bool {
        dot(cross(self.x, self.y), self.n) >= 0.0
    }

    fn frame(&self) -> R<solidcore_record::brep::Frame> {
        frame(self.p, self.x, self.y)
    }
}

/// A 3D curve of the file as the record takes it.
#[derive(Clone)]
enum C3 {
    Record(Curve),
    /// `vertex + t²/(4f) x + t y`, made a spline for an edge's interval.
    Parabola {
        ax: Ax3,
        focal: f64,
    },
    /// `center + a cosh t x + b sinh t y`.
    Hyperbola {
        ax: Ax3,
        radii: [f64; 2],
    },
    Unsupported(String),
}

/// Poles and, for a rational curve, weights.
type Poles<const N: usize> = (Vec<[f64; N]>, Option<Vec<f64>>);

fn read_poles3(t: &mut Tokens<'_>, n: usize, rational: bool) -> R<Poles<3>> {
    let mut poles = Vec::with_capacity(n.min(1 << 16));
    let mut weights = Vec::new();
    for _ in 0..n {
        poles.push(t.p3()?);
        if rational {
            weights.push(t.real()?);
        }
    }
    Ok((poles, rational.then_some(weights)))
}

fn read_knots(t: &mut Tokens<'_>, n: usize) -> R<(Vec<f64>, Vec<usize>)> {
    let mut k = Vec::with_capacity(n.min(1 << 16));
    let mut m = Vec::with_capacity(n.min(1 << 16));
    for _ in 0..n {
        k.push(t.real()?);
        m.push(t.count(64)?);
    }
    Ok((k, m))
}

fn bezier_knots(degree: usize) -> Vec<f64> {
    let mut k = vec![0.0; degree + 1];
    k.extend(std::iter::repeat_n(1.0, degree + 1));
    k
}

fn read_curve3(t: &mut Tokens<'_>, depth: usize) -> R<C3> {
    if depth > 32 {
        return Err("curves nested too deep".into());
    }
    let typ = t.int()?;
    Ok(match typ {
        1 => {
            let p = t.p3()?;
            let d = t.p3()?;
            C3::Record(Curve::Line { start: p, end: add(p, unit(d)?) })
        }
        2 => {
            let ax = Ax3::read(t)?;
            let r = t.real()?;
            C3::Record(Curve::Circle { frame: ax.frame()?, radius: r })
        }
        3 => {
            let ax = Ax3::read(t)?;
            let (a, b) = (t.real()?, t.real()?);
            C3::Record(Curve::Ellipse { frame: ax.frame()?, radii: [a, b] })
        }
        4 => {
            let ax = Ax3::read(t)?;
            C3::Parabola { ax, focal: t.real()? }
        }
        5 => {
            let ax = Ax3::read(t)?;
            let (a, b) = (t.real()?, t.real()?);
            C3::Hyperbola { ax, radii: [a, b] }
        }
        6 => {
            let rational = t.int()? != 0;
            let degree = t.count(25)?;
            let (poles, w) = read_poles3(t, degree + 1, rational)?;
            match spline_curve(degree, bezier_knots(degree), &poles, w.as_deref()) {
                Ok(c) => C3::Record(c),
                Err(m) => C3::Unsupported(m),
            }
        }
        7 => {
            let rational = t.int()? != 0;
            let periodic = t.int()? != 0;
            let degree = t.count(25)?;
            let np = t.count(MAX_ENTRIES)?;
            let nk = t.count(MAX_ENTRIES)?;
            let (poles, w) = read_poles3(t, np, rational)?;
            let (k, m) = read_knots(t, nk)?;
            let made = flat_knots(degree, &k, &m, periodic, poles).and_then(|(flat, poles)| {
                let w = match w {
                    Some(w) => Some(flat_knots(degree, &k, &m, periodic, w)?.1),
                    None => None,
                };
                spline_curve(degree, flat, &poles, w.as_deref())
            });
            match made {
                Ok(c) => C3::Record(c),
                Err(m) => C3::Unsupported(m),
            }
        }
        8 => {
            let _first = t.real()?;
            let _last = t.real()?;
            read_curve3(t, depth + 1)?
        }
        9 => {
            let _offset = t.real()?;
            let _dir = t.p3()?;
            let _ = read_curve3(t, depth + 1)?;
            C3::Unsupported("not supported: an offset curve".into())
        }
        _ => return Err(format!("unknown curve type {typ}")),
    })
}

/// A 2D curve of the file: lines and B-splines are kept as pcurves.
#[derive(Clone)]
enum C2 {
    Line { p: [f64; 2], d: [f64; 2] },
    Spline { degree: usize, knots: Vec<f64>, poles: Vec<[f64; 2]>, weights: Option<Vec<f64>> },
    Other,
}

fn read_poles2(t: &mut Tokens<'_>, n: usize, rational: bool) -> R<Poles<2>> {
    let mut poles = Vec::with_capacity(n.min(1 << 16));
    let mut weights = Vec::new();
    for _ in 0..n {
        poles.push(t.p2()?);
        if rational {
            weights.push(t.real()?);
        }
    }
    Ok((poles, rational.then_some(weights)))
}

fn read_curve2(t: &mut Tokens<'_>, depth: usize) -> R<C2> {
    if depth > 32 {
        return Err("curves nested too deep".into());
    }
    let typ = t.int()?;
    Ok(match typ {
        1 => C2::Line { p: t.p2()?, d: t.p2()? },
        2 => {
            for _ in 0..7 {
                t.real()?;
            }
            C2::Other
        }
        3 | 5 => {
            for _ in 0..8 {
                t.real()?;
            }
            C2::Other
        }
        4 => {
            for _ in 0..7 {
                t.real()?;
            }
            C2::Other
        }
        6 => {
            let rational = t.int()? != 0;
            let degree = t.count(25)?;
            let (poles, weights) = read_poles2(t, degree + 1, rational)?;
            C2::Spline { degree, knots: bezier_knots(degree), poles, weights }
        }
        7 => {
            let rational = t.int()? != 0;
            let periodic = t.int()? != 0;
            let degree = t.count(25)?;
            let np = t.count(MAX_ENTRIES)?;
            let nk = t.count(MAX_ENTRIES)?;
            let (poles, weights) = read_poles2(t, np, rational)?;
            let (k, m) = read_knots(t, nk)?;
            if periodic {
                C2::Other
            } else {
                match flat_knots(degree, &k, &m, false, poles) {
                    Ok((knots, poles)) => C2::Spline { degree, knots, poles, weights },
                    Err(_) => C2::Other,
                }
            }
        }
        8 => {
            t.real()?;
            t.real()?;
            read_curve2(t, depth + 1)?
        }
        9 => {
            t.real()?;
            let _ = read_curve2(t, depth + 1)?;
            C2::Other
        }
        _ => return Err(format!("unknown 2D curve type {typ}")),
    })
}

impl C2 {
    /// The record pcurve over `[first, last]`, where it is exact.
    fn pcurve(&self, first: f64, last: f64) -> Option<Curve2> {
        match self {
            C2::Line { p, d } => Some(Curve2::Spline {
                knots: vec![first, first, last, last],
                points: vec![[p[0] + first * d[0], p[1] + first * d[1]], [p[0] + last * d[0], p[1] + last * d[1]]],
            }),
            C2::Spline { degree, knots, poles, weights } => {
                let (a, b) = (knots[*degree], knots[poles.len()]);
                let eps = 1e-9 * (1.0 + a.abs().max(b.abs()));
                if (a - first).abs() > eps || (b - last).abs() > eps {
                    return None;
                }
                Some(match weights {
                    None => Curve2::Spline { knots: knots.clone(), points: poles.clone() },
                    Some(w) => Curve2::RationalSpline {
                        knots: knots.clone(),
                        homogeneous: poles.iter().zip(w).map(|(p, w)| [p[0] * w, p[1] * w, *w]).collect(),
                    },
                })
            }
            C2::Other => None,
        }
    }
}

/// A surface of the file as the record takes it, and whether the record's
/// natural normal is opposite the file's.
#[derive(Clone)]
enum S {
    Ok(FaceSurface, bool),
    Unsupported(String),
}

fn swept_profile(c: C3) -> R<Curve> {
    match c {
        C3::Record(c) => Ok(c),
        C3::Unsupported(m) => Err(m),
        _ => Err("not supported: a surface swept along a parabola or hyperbola".into()),
    }
}

fn read_surface(t: &mut Tokens<'_>, depth: usize) -> R<S> {
    if depth > 32 {
        return Err("surfaces nested too deep".into());
    }
    let typ = t.int()?;
    let rec = |s: Surface, flip: bool| S::Ok(FaceSurface::Record(s), flip);
    let made = |r: R<S>| r.unwrap_or_else(S::Unsupported);
    Ok(match typ {
        1 => {
            let ax = Ax3::read(t)?;
            made((|| Ok(rec(Surface::Plane { origin: ax.p, u_axis: unit(ax.x)?, v_axis: unit(ax.y)? }, false)))())
        }
        2 => {
            let ax = Ax3::read(t)?;
            let r = t.real()?;
            made((|| Ok(rec(Surface::Cylinder { frame: ax.frame()?, radius: r }, !ax.direct())))())
        }
        3 => {
            let ax = Ax3::read(t)?;
            let (r, a) = (t.real()?, t.real()?);
            let half = if ax.direct() { a } else { -a };
            made((|| {
                Ok(S::Ok(
                    FaceSurface::Swept(SweptSurface::Cone { frame: ax.frame()?, radius: r, half_angle: half }),
                    !ax.direct(),
                ))
            })())
        }
        4 => {
            let ax = Ax3::read(t)?;
            let r = t.real()?;
            made((|| Ok(rec(Surface::Sphere { frame: ax.frame()?, radius: r }, !ax.direct())))())
        }
        5 => {
            let ax = Ax3::read(t)?;
            let (a, b) = (t.real()?, t.real()?);
            made((|| {
                Ok(rec(
                    Surface::Torus { frame: ax.frame()?, major_radius: a, minor_radius: b, tube_start: 0.0 },
                    !ax.direct(),
                ))
            })())
        }
        6 => {
            let d = t.p3()?;
            let c = read_curve3(t, depth + 1)?;
            made((|| {
                Ok(S::Ok(
                    FaceSurface::Swept(SweptSurface::LinearSweep { profile: swept_profile(c)?, direction: d }),
                    false,
                ))
            })())
        }
        7 => {
            let p = t.p3()?;
            let d = t.p3()?;
            let c = read_curve3(t, depth + 1)?;
            made((|| {
                Ok(S::Ok(
                    FaceSurface::Swept(SweptSurface::Revolution { profile: swept_profile(c)?, origin: p, axis: d }),
                    false,
                ))
            })())
        }
        8 => {
            let ur = t.int()? != 0;
            let vr = t.int()? != 0;
            let du = t.count(25)?;
            let dv = t.count(25)?;
            let (poles, weights) = read_grid(t, du + 1, dv + 1, ur || vr)?;
            made(
                spline_surface([du, dv], [bezier_knots(du), bezier_knots(dv)], &poles, weights.as_deref())
                    .map(|s| rec(s, false)),
            )
        }
        9 => {
            let ur = t.int()? != 0;
            let vr = t.int()? != 0;
            let up = t.int()? != 0;
            let vp = t.int()? != 0;
            let du = t.count(25)?;
            let dv = t.count(25)?;
            let nu = t.count(MAX_ENTRIES)?;
            let nv = t.count(MAX_ENTRIES)?;
            let nku = t.count(MAX_ENTRIES)?;
            let nkv = t.count(MAX_ENTRIES)?;
            if nu.saturating_mul(nv) > MAX_ENTRIES {
                return Err("a B-spline surface too large".into());
            }
            let (poles, weights) = read_grid(t, nu, nv, ur || vr)?;
            let (ku, mu) = read_knots(t, nku)?;
            let (kv, mv) = read_knots(t, nkv)?;
            made(bspline_surface([du, dv], [up, vp], [(&ku, &mu), (&kv, &mv)], poles, weights).map(|s| rec(s, false)))
        }
        10 => {
            for _ in 0..4 {
                t.real()?;
            }
            read_surface(t, depth + 1)?
        }
        11 => {
            t.real()?;
            let _ = read_surface(t, depth + 1)?;
            S::Unsupported("not supported: an offset surface".into())
        }
        _ => return Err(format!("unknown surface type {typ}")),
    })
}

type Grid = (Vec<Vec<[f64; 3]>>, Option<Vec<Vec<f64>>>);

fn read_grid(t: &mut Tokens<'_>, nu: usize, nv: usize, rational: bool) -> R<Grid> {
    let mut poles = Vec::with_capacity(nu.min(1 << 12));
    let mut weights = Vec::new();
    for _ in 0..nu {
        let (row, w) = read_poles3(t, nv, rational)?;
        poles.push(row);
        if let Some(w) = w {
            weights.push(w);
        }
    }
    Ok((poles, rational.then_some(weights)))
}

/// A B-spline surface from distinct knots and multiplicities, periodic
/// directions unwrapped.
fn bspline_surface(
    degrees: [usize; 2],
    periodic: [bool; 2],
    knots: [(&[f64], &[usize]); 2],
    poles: Vec<Vec<[f64; 3]>>,
    weights: Option<Vec<Vec<f64>>>,
) -> R<Surface> {
    let [(ku, mu), (kv, mv)] = knots;
    // u: whole rows
    let (fu, poles) = flat_knots(degrees[0], ku, mu, periodic[0], poles)?;
    let weights = match weights {
        Some(w) => Some(flat_knots(degrees[0], ku, mu, periodic[0], w)?.1),
        None => None,
    };
    let mut fv = Vec::new();
    let mut rows = Vec::with_capacity(poles.len());
    for r in poles {
        let (f, r) = flat_knots(degrees[1], kv, mv, periodic[1], r)?;
        fv = f;
        rows.push(r);
    }
    let weights = match weights {
        Some(w) => Some(
            w.into_iter()
                .map(|r| flat_knots(degrees[1], kv, mv, periodic[1], r).map(|x| x.1))
                .collect::<R<Vec<_>>>()?,
        ),
        None => None,
    };
    spline_surface(degrees, [fu, fv], &rows, weights.as_deref())
}

// ---------------------------------------------------------------------
// shapes

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Orient {
    Forward,
    Reversed,
    Internal,
    External,
}

impl Orient {
    fn compose(self, parent: Orient) -> Orient {
        match (parent, self) {
            (Orient::Reversed, Orient::Forward) => Orient::Reversed,
            (Orient::Reversed, Orient::Reversed) => Orient::Forward,
            (_, o) => o,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ShapeKind {
    Vertex,
    Edge,
    Wire,
    Face,
    Shell,
    Solid,
    CompSolid,
    Compound,
}

struct PRep {
    pc: [usize; 2],
    closed: bool,
    surface: usize,
    loc: usize,
    range: [f64; 2],
}

#[derive(Default)]
struct EdgeData {
    tol: f64,
    degenerate: bool,
    curve: Option<(usize, usize, [f64; 2])>,
    pcurves: Vec<PRep>,
}

struct TShape {
    kind: ShapeKind,
    tol: f64,
    point: [f64; 3],
    edge: EdgeData,
    /// A face's surface and its location.
    surface: (usize, usize),
    children: Vec<(Orient, usize, usize)>,
}

struct File {
    version: u32,
    locations: Vec<Affine>,
    curves2: Vec<C2>,
    curves: Vec<C3>,
    surfaces: Vec<S>,
    shapes: Vec<TShape>,
    root: Option<(Orient, usize, usize)>,
}

fn read_locations(t: &mut Tokens<'_>) -> R<Vec<Affine>> {
    t.keyword("Locations")?;
    let n = t.count(MAX_ENTRIES)?;
    let mut locs = vec![Affine::IDENTITY];
    for i in 1..=n {
        let typ = t.int()?;
        let l = match typ {
            1 => {
                let mut m = [[0.0; 3]; 3];
                let mut tr = [0.0; 3];
                for r in 0..3 {
                    for c in 0..3 {
                        m[r][c] = t.real()?;
                    }
                    tr[r] = t.real()?;
                }
                Affine { m, t: tr }
            }
            2 => {
                let mut l = Affine::IDENTITY;
                loop {
                    let k = t.index()?;
                    if k == 0 {
                        break;
                    }
                    let p = t.int()?;
                    let base =
                        locs.get(k).filter(|_| k < i).ok_or_else(|| format!("location {i}: location {k} unknown"))?;
                    l = base.powered(p)?.then_after(&l);
                }
                l
            }
            _ => return Err(format!("unknown location type {typ}")),
        };
        locs.push(l);
    }
    Ok(locs)
}

fn read_section<T>(t: &mut Tokens<'_>, name: &str, mut item: impl FnMut(&mut Tokens<'_>) -> R<T>) -> R<Vec<T>> {
    t.keyword(name)?;
    let n = t.count(MAX_ENTRIES)?;
    let mut out = Vec::with_capacity(n.min(1 << 16));
    for i in 1..=n {
        out.push(item(t).map_err(|m| format!("{name} {i}: {m}"))?);
    }
    Ok(out)
}

fn skip_polygon3d(t: &mut Tokens<'_>) -> R<()> {
    let n = t.count(MAX_ENTRIES)?;
    let params = t.int()? != 0;
    t.real()?;
    for _ in 0..3 * n + if params { n } else { 0 } {
        t.real()?;
    }
    Ok(())
}

fn skip_polygon_on_triangulation(t: &mut Tokens<'_>) -> R<()> {
    let n = t.count(MAX_ENTRIES)?;
    for _ in 0..n {
        t.int()?;
    }
    t.keyword("p")?;
    t.real()?;
    if t.int()? != 0 {
        for _ in 0..n {
            t.real()?;
        }
    }
    Ok(())
}

fn skip_triangulation(t: &mut Tokens<'_>, version: u32) -> R<()> {
    let nodes = t.count(MAX_ENTRIES)?;
    let trigs = t.count(MAX_ENTRIES)?;
    let uv = t.int()? != 0;
    let normals = version >= 3 && t.int()? != 0;
    t.real()?;
    let mut n = 3 * nodes;
    if uv {
        n += 2 * nodes;
    }
    for _ in 0..n {
        t.real()?;
    }
    for _ in 0..3 * trigs {
        t.int()?;
    }
    if normals {
        for _ in 0..3 * nodes {
            t.real()?;
        }
    }
    Ok(())
}

fn flags_token(s: &str) -> bool {
    !s.is_empty() && s.len() <= 9 && s.bytes().all(|b| b == b'0' || b == b'1') && s.len() >= 5
}

/// A shape reference: orientation, file position (0-based) and location.
fn read_ref(t: &mut Tokens<'_>, n_shapes: usize, upto: usize) -> R<Option<(Orient, usize, usize)>> {
    let tok = t.next()?;
    if tok == "*" {
        return Ok(None);
    }
    let (o, num) = match tok.as_bytes().first() {
        Some(b'+') => (Orient::Forward, &tok[1..]),
        Some(b'-') => (Orient::Reversed, &tok[1..]),
        Some(b'i') => (Orient::Internal, &tok[1..]),
        Some(b'e') => (Orient::External, &tok[1..]),
        _ => return Err(format!("a shape reference expected, found '{tok}'")),
    };
    let k: usize = num.parse().map_err(|_| format!("a shape reference expected, found '{tok}'"))?;
    if k == 0 || k > n_shapes {
        return Err(format!("shape reference {k} out of range"));
    }
    let pos = n_shapes - k;
    if pos >= upto {
        return Err(format!("shape reference {k} to a shape not read yet"));
    }
    let loc = t.index()?;
    Ok(Some((o, pos, loc)))
}

fn read_tshape(t: &mut Tokens<'_>, version: u32, n_shapes: usize, pos: usize) -> R<TShape> {
    let key = t.next()?;
    let kind = match key {
        "Ve" => ShapeKind::Vertex,
        "Ed" => ShapeKind::Edge,
        "Wi" => ShapeKind::Wire,
        "Fa" => ShapeKind::Face,
        "Sh" => ShapeKind::Shell,
        "So" => ShapeKind::Solid,
        "CS" => ShapeKind::CompSolid,
        "Co" => ShapeKind::Compound,
        _ => return Err(format!("unknown shape type '{key}'")),
    };
    let mut s =
        TShape { kind, tol: 0.0, point: [0.0; 3], edge: EdgeData::default(), surface: (0, 0), children: Vec::new() };
    match kind {
        ShapeKind::Vertex => {
            s.tol = t.real()?;
            s.point = t.p3()?;
            loop {
                t.real()?;
                let val = t.int()?;
                match val {
                    0 => break,
                    1 => {
                        t.index()?;
                    }
                    2 => {
                        t.index()?;
                        t.index()?;
                    }
                    3 => {
                        t.real()?;
                        t.index()?;
                    }
                    _ => return Err(format!("unknown vertex representation {val}")),
                }
                t.index()?;
            }
        }
        ShapeKind::Edge => {
            let e = &mut s.edge;
            e.tol = t.real()?;
            s.tol = e.tol;
            t.int()?;
            t.int()?;
            e.degenerate = t.int()? != 0;
            loop {
                let val = t.int()?;
                match val {
                    0 => break,
                    1 => {
                        let c = t.index()?;
                        let l = t.index()?;
                        let range = [t.real()?, t.real()?];
                        e.curve = Some((c, l, range));
                    }
                    2 | 3 => {
                        let closed = val == 3;
                        let pc1 = t.index()?;
                        let pc2 = if closed {
                            let p = t.index()?;
                            t.next()?; // regularity
                            p
                        } else {
                            0
                        };
                        let surface = t.index()?;
                        let loc = t.index()?;
                        let range = [t.real()?, t.real()?];
                        if version >= 2 {
                            for _ in 0..4 {
                                t.real()?;
                            }
                        }
                        e.pcurves.push(PRep { pc: [pc1, pc2], closed, surface, loc, range });
                    }
                    4 => {
                        t.next()?;
                        for _ in 0..4 {
                            t.index()?;
                        }
                    }
                    5 => {
                        t.index()?;
                        t.index()?;
                    }
                    6 => {
                        for _ in 0..3 {
                            t.index()?;
                        }
                    }
                    7 => {
                        for _ in 0..4 {
                            t.index()?;
                        }
                    }
                    _ => return Err(format!("unknown edge representation {val}")),
                }
            }
        }
        ShapeKind::Face => {
            t.int()?;
            s.tol = t.real()?;
            let surface = t.index()?;
            let loc = t.index()?;
            s.surface = (surface, loc);
            if t.peek().is_some_and(|x| !flags_token(x)) {
                // a triangulation: "2 index"
                t.int()?;
                t.index()?;
            }
        }
        _ => {}
    }
    let flags = t.next()?;
    if !flags_token(flags) {
        return Err(format!("shape flags expected, found '{flags}'"));
    }
    while let Some(r) = read_ref(t, n_shapes, pos)? {
        s.children.push(r);
    }
    Ok(s)
}

fn parse(text: &str) -> R<File> {
    let start = text.find("CASCADE Topology V").ok_or("not a BREP file (no 'CASCADE Topology' header)")?;
    let rest = &text[start + "CASCADE Topology V".len()..];
    let version: u32 = rest
        .chars()
        .take_while(char::is_ascii_digit)
        .collect::<String>()
        .parse()
        .map_err(|_| "a BREP format version expected")?;
    if !(1..=3).contains(&version) {
        return Err(format!("not supported: BREP format version {version}"));
    }
    let body = rest.split_once('\n').map_or("", |x| x.1);
    let mut t = Tokens { toks: body.split_whitespace().collect(), pos: 0 };
    let locations = read_locations(&mut t)?;
    let curves2 = read_section(&mut t, "Curve2ds", |t| read_curve2(t, 0))?;
    let curves = read_section(&mut t, "Curves", |t| read_curve3(t, 0))?;
    if t.peek() == Some("Polygon3D") {
        read_section(&mut t, "Polygon3D", skip_polygon3d)?;
    }
    if t.peek() == Some("PolygonOnTriangulations") {
        read_section(&mut t, "PolygonOnTriangulations", skip_polygon_on_triangulation)?;
    }
    let surfaces = read_section(&mut t, "Surfaces", |t| read_surface(t, 0))?;
    if t.peek() == Some("Triangulations") {
        read_section(&mut t, "Triangulations", |t| skip_triangulation(t, version))?;
    }
    t.keyword("TShapes")?;
    let n = t.count(MAX_ENTRIES)?;
    let mut shapes = Vec::with_capacity(n.min(1 << 16));
    for pos in 0..n {
        shapes.push(read_tshape(&mut t, version, n, pos).map_err(|m| format!("TShape {}: {m}", n - pos))?);
    }
    let root = if t.peek().is_some() { read_ref(&mut t, n, n)? } else { None };
    let file = File { version, locations, curves2, curves, surfaces, shapes, root };
    file.check()?;
    Ok(file)
}

impl File {
    /// Every index into the tables in range, and children of the right kinds.
    fn check(&self) -> R<()> {
        let nl = self.locations.len();
        for (i, s) in self.shapes.iter().enumerate() {
            let name = format!("TShape {}", self.shapes.len() - i);
            for &(_, c, l) in &s.children {
                if l >= nl {
                    return Err(format!("{name}: location {l} unknown"));
                }
                let ck = self.shapes[c].kind;
                let ok = match s.kind {
                    ShapeKind::Vertex => false,
                    ShapeKind::Edge => ck == ShapeKind::Vertex,
                    ShapeKind::Wire => ck == ShapeKind::Edge,
                    ShapeKind::Face => ck == ShapeKind::Wire || ck == ShapeKind::Edge || ck == ShapeKind::Vertex,
                    ShapeKind::Shell => ck == ShapeKind::Face || ck == ShapeKind::Wire || ck == ShapeKind::Edge,
                    ShapeKind::Solid => ck == ShapeKind::Shell || ck == ShapeKind::Edge || ck == ShapeKind::Vertex,
                    ShapeKind::CompSolid => ck == ShapeKind::Solid,
                    ShapeKind::Compound => true,
                };
                if !ok {
                    return Err(format!("{name}: a {ck:?} in a {:?}", s.kind));
                }
            }
            match s.kind {
                ShapeKind::Edge => {
                    if let Some((c, l, _)) = s.edge.curve {
                        if c == 0 || c > self.curves.len() || l >= nl {
                            return Err(format!("{name}: curve {c} or location {l} unknown"));
                        }
                    }
                    for p in &s.edge.pcurves {
                        let n2 = self.curves2.len();
                        if p.pc[0] == 0
                            || p.pc[0] > n2
                            || (p.closed && (p.pc[1] == 0 || p.pc[1] > n2))
                            || p.surface == 0
                            || p.surface > self.surfaces.len()
                            || p.loc >= nl
                        {
                            return Err(format!("{name}: a pcurve's curve, surface or location unknown"));
                        }
                    }
                }
                ShapeKind::Face => {
                    let (sf, l) = s.surface;
                    if sf == 0 || sf > self.surfaces.len() || l >= nl {
                        return Err(format!("{name}: surface {sf} or location {l} unknown"));
                    }
                }
                _ => {}
            }
        }
        if let Some((_, _, l)) = self.root {
            if l >= nl {
                return Err(format!("the shape's location {l} unknown"));
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------
// shapes into records

/// A shape instance: its file position and absolute placement.
type Key = (usize, [u64; 12]);

fn key(pos: usize, l: &Affine) -> Key {
    let mut k = [0u64; 12];
    for r in 0..3 {
        for c in 0..3 {
            k[r * 4 + c] = round_bits(l.m[r][c]);
        }
        k[r * 4 + 3] = round_bits(l.t[r]);
    }
    (pos, k)
}

fn round_bits(x: f64) -> u64 {
    let r = (x * 1e9).round() / 1e9;
    (r + 0.0).to_bits()
}

fn same_affine(a: &Affine, b: &Affine) -> bool {
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-9 * (1.0 + x.abs().max(y.abs()));
    (0..3).all(|r| (0..3).all(|c| close(a.m[r][c], b.m[r][c])) && close(a.t[r], b.t[r]))
}

struct Builder<'f, 't> {
    file: &'f File,
    asm: Assembly<'t>,
    vertices: HashMap<Key, u32>,
    edges: HashMap<Key, Result<u32, u32>>,
}

impl Builder<'_, '_> {
    fn loc(&self, l: usize) -> Affine {
        self.file.locations[l]
    }

    fn vertex(&mut self, pos: usize, place: &Affine) -> R<u32> {
        let k = key(pos, place);
        if let Some(v) = self.vertices.get(&k) {
            return Ok(*v);
        }
        let v = self.asm.add_vertex(place.point(self.file.shapes[pos].point))?;
        self.vertices.insert(k, v);
        Ok(v)
    }

    /// The edge at `pos` placed by `place`, or the vertex it collapses to.
    fn edge(&mut self, pos: usize, place: &Affine) -> R<Result<u32, u32>> {
        let k = key(pos, place);
        if let Some(e) = self.edges.get(&k) {
            return Ok(*e);
        }
        let file = self.file;
        let sh = &file.shapes[pos];
        let name = file.shapes.len() - pos;
        let mut ends = [None, None];
        for &(o, c, l) in &sh.children {
            let slot = match o {
                Orient::Forward => 0,
                Orient::Reversed => 1,
                _ => continue,
            };
            let at = place.then_after(&self.loc(l));
            ends[slot] = Some(self.vertex(c, &at)?);
        }
        let made = match (ends, sh.edge.curve) {
            ([Some(a), _], _) | ([None, Some(a)], _) if sh.edge.degenerate || sh.edge.curve.is_none() => {
                let b = ends[1].unwrap_or(a);
                if a != b {
                    let (pa, pb) = (self.asm.vertex_point(a), self.asm.vertex_point(b));
                    let apart = match (pa, pb) {
                        (Some(p), Some(q)) => norm(sub(p, q)) > sh.tol.max(self.asm.tolerance()) * 10.0,
                        _ => true,
                    };
                    if apart {
                        return Err(format!("edge {name}: not supported: an edge without a 3D curve"));
                    }
                }
                Err(a)
            }
            ([Some(a), Some(b)], Some((c, l, range))) => {
                let at = place.then_after(&self.loc(l));
                let (curve, interval) =
                    edge_curve(&file.curves[c - 1], &at, range).map_err(|m| format!("edge {name}: {m}"))?;
                let (e, _) = self.asm.add_edge(name as u64, curve, interval, [a, b])?;
                if sh.edge.tol > self.asm.tolerance() {
                    self.asm.hold_deviation(&Bound::Edges(vec![(e, true)]), sh.edge.tol.min(1.0))?;
                }
                Ok(e)
            }
            _ => return Err(format!("edge {name}: without its two vertices")),
        };
        self.edges.insert(k, made);
        Ok(made)
    }

    /// The face at `pos` placed by `place` with side `orient`: its index in
    /// the assembly and side.
    fn face(&mut self, pos: usize, place: &Affine, orient: Orient) -> R<(u32, bool)> {
        let file = self.file;
        let sh = &file.shapes[pos];
        let name = file.shapes.len() - pos;
        let (si, sl) = sh.surface;
        let (surface, flipped) = match &file.surfaces[si - 1] {
            S::Ok(s, f) => (s.clone(), *f),
            S::Unsupported(m) => return Err(format!("face {name}: {m}")),
        };
        let face_loc = place.then_after(&self.loc(sl));
        let mut bounds = Vec::new();
        let mut pcurves = Vec::new();
        for &(wo, w, wl) in &sh.children {
            if file.shapes[w].kind != ShapeKind::Wire || matches!(wo, Orient::Internal | Orient::External) {
                continue;
            }
            let wire_loc = place.then_after(&self.loc(wl));
            let mut uses = Vec::new();
            let mut pcs = Vec::new();
            let mut pole = None;
            for &(eo, e, el) in &file.shapes[w].children {
                if matches!(eo, Orient::Internal | Orient::External) {
                    continue;
                }
                let edge_loc = wire_loc.then_after(&self.loc(el));
                let forward = (eo == Orient::Forward) != (wo == Orient::Reversed);
                match self.edge(e, &edge_loc).map_err(|m| format!("face {name}: {m}"))? {
                    Ok(id) => {
                        uses.push((id, forward));
                        pcs.push(self.pcurve(e, &edge_loc, si, &face_loc, forward));
                    }
                    Err(v) => pole = Some(v),
                }
            }
            match (uses.is_empty(), pole) {
                (false, _) => {
                    bounds.push(Bound::Edges(uses));
                    pcurves.push(pcs);
                }
                (true, Some(v)) => bounds.push(Bound::Vertex(v)),
                (true, None) => {}
            }
        }
        let face = FaceIn {
            origin: name as u64,
            surface,
            flipped,
            bounds,
            outer: None,
            side: orient != Orient::Reversed,
            pcurves: Some(pcurves),
        };
        import::add_face(&mut self.asm, face, &face_loc).map_err(|m| format!("face {name}: {m}"))
    }

    /// The file's pcurve of edge `e` on surface `s` where it is exact.
    fn pcurve(&self, e: usize, edge_loc: &Affine, s: usize, face_loc: &Affine, forward: bool) -> Option<Curve2> {
        let edge = &self.file.shapes[e].edge;
        let (_, _, range) = edge.curve?;
        let p = edge
            .pcurves
            .iter()
            .find(|p| p.surface == s && same_affine(&edge_loc.then_after(&self.loc(p.loc)), face_loc))?;
        if (p.range[0] - range[0]).abs() > 1e-12 || (p.range[1] - range[1]).abs() > 1e-12 {
            return None;
        }
        let c = if p.closed && !forward { p.pc[1] } else { p.pc[0] };
        self.file.curves2.get(c - 1)?.pcurve(p.range[0], p.range[1])
    }
}

/// An edge's record curve and interval from the file's curve over `range`.
fn edge_curve(c: &C3, place: &Affine, range: [f64; 2]) -> R<(Curve, [f64; 2])> {
    let [t0, t1] = range;
    if !(t0 < t1) {
        return Err(format!("an empty parameter range [{t0}, {t1}]"));
    }
    match c {
        C3::Unsupported(m) => Err(m.clone()),
        C3::Parabola { ax, focal } => {
            let f = *focal;
            if !(f > 0.0) {
                return Err("a parabola of no focal length".into());
            }
            let interval = [t0 / (2.0 * f), t1 / (2.0 * f)];
            let curve = parabola_curve(ax.p, cross(ax.x, ax.y), ax.x, f, interval);
            Ok((place.curve(&curve)?, interval))
        }
        C3::Hyperbola { ax, radii } => {
            let curve = hyperbola_curve(ax.p, cross(ax.x, ax.y), ax.x, *radii, range);
            Ok((place.curve(&curve)?, range))
        }
        C3::Record(curve) => {
            let curve = place.curve(curve)?;
            match &curve {
                Curve::Circle { .. } | Curve::Ellipse { .. } => {
                    let tau = std::f64::consts::TAU;
                    if t1 - t0 > tau * (1.0 + 1e-12) {
                        return Err("an edge longer than its closed curve".into());
                    }
                    let shift = (t0 / tau).floor() * tau;
                    let (a, b) = (t0 - shift, t1 - shift);
                    Ok((curve, [a, b.min(a + tau)]))
                }
                Curve::Spline { .. } | Curve::RationalSpline { .. } => {
                    let solidcore_record::brep::Natural::Range(a, b) = curve.natural() else {
                        return Ok((curve, range));
                    };
                    let eps = 1e-9 * (b - a).abs().max(1e-300);
                    if t0 >= a - eps && t1 <= b + eps {
                        Ok((curve, [t0.max(a), t1.min(b)]))
                    } else {
                        periodic_edge(curve, range)
                    }
                }
                _ => Ok((curve, range)),
            }
        }
    }
}

/// What the shape tree holds: solids (each with its placement and side),
/// and faces outside solids.
#[derive(Default)]
struct Collected {
    solids: Vec<(usize, Affine, Orient)>,
    faces: Vec<(usize, Affine, Orient)>,
}

fn collect(file: &File, pos: usize, place: Affine, orient: Orient, out: &mut Collected, depth: usize) -> R<()> {
    if depth > 64 {
        return Err("shapes nested too deep".into());
    }
    let sh = &file.shapes[pos];
    match sh.kind {
        ShapeKind::Solid => out.solids.push((pos, place, orient)),
        ShapeKind::Face => out.faces.push((pos, place, orient)),
        ShapeKind::Shell | ShapeKind::CompSolid | ShapeKind::Compound => {
            for &(o, c, l) in &sh.children {
                collect(file, c, place.then_after(&file.locations[l]), o.compose(orient), out, depth + 1)?;
            }
        }
        _ => {}
    }
    Ok(())
}

fn tolerance_of(file: &File, positions: impl Iterator<Item = usize>) -> f64 {
    let mut tol: f64 = 0.0;
    let mut seen = std::collections::HashSet::new();
    let mut stack: Vec<usize> = positions.collect();
    while let Some(p) = stack.pop() {
        if !seen.insert(p) {
            continue;
        }
        let s = &file.shapes[p];
        tol = tol.max(s.tol);
        stack.extend(s.children.iter().map(|c| c.1));
    }
    clamp_tolerance(tol)
}

fn read_solid(file: &File, pos: usize, place: &Affine, orient: Orient) -> R<Brep> {
    let tol = tolerance_of(file, std::iter::once(pos));
    let trims = FitTrims;
    let mut b =
        Builder { file, asm: Assembly::new(tol, Some(&trims)), vertices: HashMap::new(), edges: HashMap::new() };
    let mut shells = Vec::new();
    for &(so, s, sl) in &file.shapes[pos].children {
        if file.shapes[s].kind != ShapeKind::Shell {
            continue;
        }
        let shell_loc = place.then_after(&file.locations[sl]);
        let shell_or = so.compose(orient);
        let mut faces = Vec::new();
        for &(fo, f, fl) in &file.shapes[s].children {
            if file.shapes[f].kind != ShapeKind::Face || matches!(fo, Orient::Internal | Orient::External) {
                continue;
            }
            faces.push(b.face(f, &shell_loc.then_after(&file.locations[fl]), fo.compose(shell_or))?);
        }
        if !faces.is_empty() {
            shells.push(faces);
        }
    }
    if shells.is_empty() {
        return Err("a solid without faces".into());
    }
    let kind = if shells.len() > 1 { Kind::Voids } else { Kind::Solid };
    Ok(b.asm.finish(pos as u64, String::new(), shells, kind)?.brep)
}

/// The faces in groups connected by shared edges.
fn connected(file: &File, faces: &[(usize, Affine, Orient)]) -> Vec<Vec<(usize, Affine, Orient)>> {
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    fn find(p: &mut [usize], i: usize) -> usize {
        let mut r = i;
        while p[r] != r {
            r = p[r];
        }
        p[i] = r;
        r
    }
    let mut owner: HashMap<Key, usize> = HashMap::new();
    for (i, (pos, place, _)) in faces.iter().enumerate() {
        for &(_, w, wl) in &file.shapes[*pos].children {
            for &(_, e, el) in &file.shapes[w].children {
                if file.shapes[e].edge.degenerate {
                    continue;
                }
                let k = key(e, &place.then_after(&file.locations[wl]).then_after(&file.locations[el]));
                if let Some(&j) = owner.get(&k) {
                    let (a, c) = (find(&mut parent, i), find(&mut parent, j));
                    parent[a] = c;
                } else {
                    owner.insert(k, i);
                }
            }
        }
    }
    let mut groups: Vec<Vec<(usize, Affine, Orient)>> = Vec::new();
    let mut slot: HashMap<usize, usize> = HashMap::new();
    for (i, f) in faces.iter().enumerate() {
        let r = find(&mut parent, i);
        let g = *slot.entry(r).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[g].push(*f);
    }
    groups
}

/// Connected faces as one shell of a surface model.
fn read_faces(file: &File, faces: &[(usize, Affine, Orient)]) -> R<Brep> {
    let tol = tolerance_of(file, faces.iter().map(|f| f.0));
    let trims = FitTrims;
    let mut b =
        Builder { file, asm: Assembly::new(tol, Some(&trims)), vertices: HashMap::new(), edges: HashMap::new() };
    let mut shell = Vec::with_capacity(faces.len());
    for (pos, place, orient) in faces {
        shell.push(b.face(*pos, place, *orient)?);
    }
    Ok(b.asm.finish(0, String::new(), vec![shell], Kind::Model)?.brep)
}

/// Reads an OpenCascade BREP file into one geometry (upstream's
/// `LoadOCC_BREP`); also returns why solids could not be read and what was
/// done to faces outside solids.
///
/// # Errors
///
/// If the file cannot be parsed or holds no readable face.
pub fn read_brep_geometry(text: &str) -> Result<(SolidGeometry, Vec<String>), GeometryError> {
    let file = parse(text).map_err(|m| err(format!("BREP: {m}")))?;
    let root = file.root.ok_or_else(|| err("BREP: no shape"))?;
    let mut col = Collected::default();
    collect(&file, root.1, file.locations[root.2], root.0, &mut col, 0).map_err(|m| err(format!("BREP: {m}")))?;
    let mut notes = Vec::new();
    let mut records = Vec::new();
    for (pos, place, orient) in &col.solids {
        match read_solid(&file, *pos, place, *orient) {
            Ok(r) => records.push(r),
            Err(m) => notes.push(format!("BREP solid {}: {m}", file.shapes.len() - pos)),
        }
    }
    if !col.faces.is_empty() {
        let mut open = Vec::new();
        for group in connected(&file, &col.faces) {
            match read_faces(&file, &group) {
                Ok(r) if import::has_solid(&r) => records.push(r),
                Ok(r) => open.push(r),
                Err(m) => notes.push(format!("BREP faces: {m}")),
            }
        }
        if !open.is_empty() {
            let tol = tolerance_of(&file, col.faces.iter().map(|f| f.0)).max(1e-6) * 10.0;
            let (sewn, note) = if open.len() > 1 { import::sew_open(open, tol) } else { (open, None) };
            notes.extend(note.map(|n| format!("BREP faces: {n}")));
            records.extend(sewn);
        }
    }
    if records.is_empty() {
        return Err(err(format!("BREP: no solid or face read ({})", notes.join("; "))));
    }
    let _ = file.version;
    Ok((SolidGeometry::from_records(records)?, notes))
}

/// Reads a BREP file (`Ng_OCC_Load_BREP`), see [`read_brep_geometry`].
///
/// # Errors
///
/// If the file cannot be read or holds nothing readable.
pub fn load_brep(path: impl AsRef<std::path::Path>) -> Result<SolidGeometry, GeometryError> {
    let bytes = std::fs::read(path.as_ref()).map_err(|e| err(format!("{}: {e}", path.as_ref().display())))?;
    Ok(read_brep_geometry(&String::from_utf8_lossy(&bytes))?.0)
}

// ---------------------------------------------------------------------
// writing

/// Numbers as OpenCascade writes them (shortest round-trip form).
fn num(x: f64) -> String {
    if x == 0.0 {
        "0".into()
    } else {
        let s = format!("{x:?}");
        s.strip_suffix(".0").map_or(s.clone(), str::to_string)
    }
}

/// Distinct knots and multiplicities of a flat knot vector.
fn distinct(flat: &[f64]) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in flat {
        match out.last_mut() {
            Some((x, m)) if *x == k => *m += 1,
            _ => out.push((k, 1)),
        }
    }
    out
}

#[derive(Default)]
struct Writer {
    curves2: Vec<String>,
    curves: Vec<String>,
    surfaces: Vec<String>,
    shapes: Vec<String>,
}

fn write_knots(out: &mut String, flat: &[f64]) {
    for (k, m) in distinct(flat) {
        let _ = write!(out, "\n{} {}", num(k), m);
    }
}

impl Writer {
    fn add_shape(&mut self, kind: &str, data: &str, flags: &str, children: &[(bool, usize)]) -> usize {
        // children are written as references counted from the end later
        let mut s = format!("{kind}\n{data}\n{flags}\n");
        for (fwd, c) in children {
            let _ = write!(s, "{}{{{}}} 0 ", if *fwd { '+' } else { '-' }, c);
        }
        s.push('*');
        self.shapes.push(s);
        self.shapes.len() - 1
    }

    fn curve2(&mut self, c: &Curve2, scale_param: f64) -> usize {
        let (knots, poles, weights): (&Vec<f64>, Vec<[f64; 2]>, Option<Vec<f64>>) = match c {
            Curve2::Spline { knots, points } => (knots, points.clone(), None),
            Curve2::RationalSpline { knots, homogeneous } => (
                knots,
                homogeneous.iter().map(|h| [h[0] / h[2], h[1] / h[2]]).collect(),
                Some(homogeneous.iter().map(|h| h[2]).collect()),
            ),
        };
        let knots: Vec<f64> = knots.iter().map(|k| k * scale_param).collect();
        let degree = knots.len() - poles.len() - 1;
        let d = distinct(&knots);
        let mut s = format!("7 {} 0  {} {} {} ", u8::from(weights.is_some()), degree, poles.len(), d.len());
        for (i, p) in poles.iter().enumerate() {
            let _ = write!(s, " {} {}", num(p[0]), num(p[1]));
            if let Some(w) = &weights {
                let _ = write!(s, " {}", num(w[i]));
            }
        }
        write_knots(&mut s, &knots);
        self.curves2.push(s);
        self.curves2.len()
    }

    fn line2(&mut self, a: [f64; 2], b: [f64; 2]) -> usize {
        self.curves2.push(format!("1 {} {} {} {}", num(a[0]), num(a[1]), num(b[0] - a[0]), num(b[1] - a[1])));
        self.curves2.len()
    }

    /// An edge's 3D curve; its index and the factor its parameter is
    /// scaled by.
    fn curve(&mut self, c: &Curve) -> R<(usize, f64)> {
        let (s, f) = match c {
            Curve::Line { start, end } => {
                let d = sub(*end, *start);
                let l = norm(d);
                let u = unit(d)?;
                (
                    format!(
                        "1 {} {} {} {} {} {}",
                        num(start[0]),
                        num(start[1]),
                        num(start[2]),
                        num(u[0]),
                        num(u[1]),
                        num(u[2])
                    ),
                    l,
                )
            }
            Curve::Circle { frame, radius } => {
                let n = cross(frame.x_axis, frame.y_axis);
                (
                    format!("2 {} {} {} {}", p3(frame.origin), p3(n), p3(frame.x_axis), p3(frame.y_axis))
                        + &format!(" {}", num(*radius)),
                    1.0,
                )
            }
            Curve::Ellipse { frame, radii } => {
                let n = cross(frame.x_axis, frame.y_axis);
                (
                    format!(
                        "3 {} {} {} {} {} {}",
                        p3(frame.origin),
                        p3(n),
                        p3(frame.x_axis),
                        p3(frame.y_axis),
                        num(radii[0]),
                        num(radii[1])
                    ),
                    1.0,
                )
            }
            Curve::Polyline { points } => {
                let mut knots = vec![0.0];
                knots.extend((0..points.len()).map(|i| i as f64));
                knots.push((points.len() - 1) as f64);
                (bspline3(&knots, points, None), 1.0)
            }
            Curve::Spline { knots, points } => (bspline3(knots, points, None), 1.0),
            Curve::RationalSpline { knots, homogeneous } => {
                let points: Vec<[f64; 3]> =
                    homogeneous.iter().map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]).collect();
                let w: Vec<f64> = homogeneous.iter().map(|h| h[3]).collect();
                (bspline3(knots, &points, Some(&w)), 1.0)
            }
            Curve::SurfaceIntersection { .. } => return Err("not supported: writing an intersection curve".into()),
        };
        self.curves.push(s);
        Ok((self.curves.len(), f))
    }

    fn surface(&mut self, s: &Surface, domain: [[f64; 2]; 2]) -> R<usize> {
        let text = match s {
            Surface::Plane { origin, u_axis, v_axis }
                if (norm(*u_axis) - 1.0).abs() < 1e-12
                    && (norm(*v_axis) - 1.0).abs() < 1e-12
                    && dot(*u_axis, *v_axis).abs() < 1e-12 =>
            {
                let n = cross(*u_axis, *v_axis);
                format!("1 {} {} {} {}", p3(*origin), p3(n), p3(*u_axis), p3(*v_axis))
            }
            Surface::Plane { origin, u_axis, v_axis } => bilinear(*origin, *u_axis, *v_axis, domain),
            Surface::PlaneThrough { origin, u_point, v_point } => {
                bilinear(*origin, sub(*u_point, *origin), sub(*v_point, *origin), domain)
            }
            Surface::Spline { u_knots, v_knots, points } => bspline_surface_text(u_knots, v_knots, points, None),
            Surface::RationalSpline { u_knots, v_knots, homogeneous } => {
                let points: Vec<Vec<[f64; 3]>> = homogeneous
                    .iter()
                    .map(|r| r.iter().map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]).collect())
                    .collect();
                let w: Vec<Vec<f64>> = homogeneous.iter().map(|r| r.iter().map(|h| h[3]).collect()).collect();
                bspline_surface_text(u_knots, v_knots, &points, Some(&w))
            }
            _ => return Err("not supported: writing a face without its parameter surface".into()),
        };
        self.surfaces.push(text);
        Ok(self.surfaces.len())
    }
}

fn p3(p: [f64; 3]) -> String {
    format!("{} {} {}", num(p[0]), num(p[1]), num(p[2]))
}

fn bspline3(knots: &[f64], points: &[[f64; 3]], w: Option<&[f64]>) -> String {
    let degree = knots.len() - points.len() - 1;
    let d = distinct(knots);
    let mut s = format!("7 {} 0  {} {} {} ", u8::from(w.is_some()), degree, points.len(), d.len());
    for (i, p) in points.iter().enumerate() {
        let _ = write!(s, " {}", p3(*p));
        if let Some(w) = w {
            let _ = write!(s, " {}", num(w[i]));
        }
    }
    write_knots(&mut s, knots);
    s
}

fn bspline_surface_text(uk: &[f64], vk: &[f64], points: &[Vec<[f64; 3]>], w: Option<&[Vec<f64>]>) -> String {
    let nu = points.len();
    let nv = points.first().map_or(0, Vec::len);
    let (du, dv) = (uk.len() - nu - 1, vk.len() - nv - 1);
    let (dku, dkv) = (distinct(uk), distinct(vk));
    let r = u8::from(w.is_some());
    let mut s = format!("9 {r} {r} 0 0 {du} {dv}  {nu} {nv}  {} {} ", dku.len(), dkv.len());
    for i in 0..nu {
        s.push('\n');
        for j in 0..nv {
            let _ = write!(s, "{} ", p3(points[i][j]));
            if let Some(w) = w {
                let _ = write!(s, "{} ", num(w[i][j]));
            }
            s.push(' ');
        }
    }
    s.push('\n');
    write_knots(&mut s, uk);
    write_knots(&mut s, vk);
    s
}

/// A plane with any axes as the exact bilinear B-spline over `domain`.
fn bilinear(o: [f64; 3], u: [f64; 3], v: [f64; 3], domain: [[f64; 2]; 2]) -> String {
    let [[u0, u1], [v0, v1]] = domain;
    let at = |a: f64, b: f64| add(o, add(scale(u, a), scale(v, b)));
    let points = vec![vec![at(u0, v0), at(u0, v1)], vec![at(u1, v0), at(u1, v1)]];
    bspline_surface_text(&[u0, u0, u1, u1], &[v0, v0, v1, v1], &points, None)
}

fn pcurve_end(c: &Curve2, at_end: bool) -> Option<[f64; 2]> {
    let [a, b] = c.interval()?;
    solidcore_ops::pcurve::eval(c, if at_end { b } else { a })
}

impl SolidGeometry {
    /// Writes the records as an OpenCascade BREP file (`BRepTools::Write`,
    /// format version 1): one solid, or a compound of all records' solids
    /// and sheets. Planes and lines are written as such, every other face
    /// and edge as its record NURBS form, with the record's pcurves.
    ///
    /// # Errors
    ///
    /// If a record holds geometry the format cannot take here (an
    /// intersection curve).
    pub fn to_brep(&self) -> Result<String, GeometryError> {
        let mut w = Writer::default();
        let mut tops = Vec::new();
        for rec in &self.records {
            tops.extend(write_record(&mut w, rec).map_err(|m| err(format!("BREP: {m}")))?);
        }
        let root = if tops.len() == 1 {
            tops[0]
        } else {
            let children: Vec<(bool, usize)> = tops.iter().map(|&t| (true, t)).collect();
            w.add_shape("Co", "", "1100000", &children)
        };
        let n = w.shapes.len();
        let mut out = String::from("CASCADE Topology V1, (c) Matra-Datavision\nLocations 0\n");
        let _ = writeln!(out, "Curve2ds {}", w.curves2.len());
        for c in &w.curves2 {
            let _ = writeln!(out, "{c}");
        }
        let _ = writeln!(out, "Curves {}", w.curves.len());
        for c in &w.curves {
            let _ = writeln!(out, "{c}");
        }
        out += "Polygon3D 0\nPolygonOnTriangulations 0\n";
        let _ = writeln!(out, "Surfaces {}", w.surfaces.len());
        for s in &w.surfaces {
            let _ = writeln!(out, "{s}");
        }
        out += "Triangulations 0\n\n";
        let _ = writeln!(out, "TShapes {n}");
        for s in &w.shapes {
            // children: file positions to references counted from the end
            let mut text = String::new();
            let mut rest = s.as_str();
            while let Some(i) = rest.find('{') {
                text += &rest[..i];
                let j = rest[i..].find('}').map_or(rest.len(), |j| i + j);
                let pos: usize = rest[i + 1..j].parse().unwrap_or(0);
                let _ = write!(text, "{}", n - pos);
                rest = &rest[j + 1..];
            }
            text += rest;
            let _ = writeln!(out, "{text}\n");
        }
        let _ = writeln!(out, "+{} 0", n - root);
        Ok(out)
    }
}

/// Writes one record's shapes; the top shapes (solids, or shells of a
/// sheet).
fn write_record(w: &mut Writer, rec: &Brep) -> R<Vec<usize>> {
    let fmt_tol = |t: f64| num(t.max(1e-7));
    let vertices: Vec<usize> = rec
        .vertices
        .iter()
        .map(|v| w.add_shape("Ve", &format!("{}\n{}\n0 0\n", fmt_tol(v.tolerance), p3(v.point)), "0101101", &[]))
        .collect();
    // per edge: its 3D curve, the parameter scale, and the pcurves of its
    // uses on each face
    let mut edge_curves = Vec::with_capacity(rec.edges.len());
    for e in &rec.edges {
        let c = e.nurbs.as_ref().unwrap_or(&e.curve);
        edge_curves.push(w.curve(c)?);
    }
    let mut face_surfaces = Vec::with_capacity(rec.faces.len());
    for f in &rec.faces {
        face_surfaces.push(w.surface(f.nurbs.as_ref().unwrap_or(&f.surface), f.domain)?);
    }
    // pcurve lines of each edge, gathered face by face
    let mut reps: Vec<Vec<String>> = vec![Vec::new(); rec.edges.len()];
    for (fi, f) in rec.faces.iter().enumerate() {
        let s = face_surfaces[fi];
        let mut by_edge: HashMap<u32, Vec<&solidcore_record::brep::OrientedEdge>> = HashMap::new();
        let mut order = Vec::new();
        for l in &f.loops {
            if let Loop::Edges { edges } = l {
                for u in edges {
                    if !by_edge.contains_key(&u.edge) {
                        order.push(u.edge);
                    }
                    by_edge.entry(u.edge).or_default().push(u);
                }
            }
        }
        for e in order {
            let uses = &by_edge[&e];
            let edge = &rec.edges[e as usize];
            let (_, sc) = edge_curves[e as usize];
            let [t0, t1] = edge.interval;
            let range = format!("{} {}", num(t0 * sc), num(t1 * sc));
            let line = if uses.len() >= 2 {
                let fwd = uses.iter().find(|u| u.forward).unwrap_or(&uses[0]);
                let rev = uses.iter().find(|u| !u.forward).unwrap_or(&uses[1]);
                let (a, b) = (w.curve2(&fwd.pcurve, sc), w.curve2(&rev.pcurve, sc));
                format!("3 {a} {b} C0 {s} 0 {range}")
            } else {
                let a = w.curve2(&uses[0].pcurve, sc);
                format!("2 {a} {s} 0 {range}")
            };
            reps[e as usize].push(line);
        }
    }
    let mut edges = Vec::with_capacity(rec.edges.len());
    for (ei, e) in rec.edges.iter().enumerate() {
        let (c, sc) = edge_curves[ei];
        let mut data = format!(
            " {} 1 1 0\n1 {c} 0 {} {}\n",
            fmt_tol(e.tolerance),
            num(e.interval[0] * sc),
            num(e.interval[1] * sc)
        );
        for r in &reps[ei] {
            data += r;
            data.push('\n');
        }
        data += "0\n";
        let [a, b] = e.vertices;
        edges.push(w.add_shape("Ed", &data, "0101000", &[(true, vertices[a as usize]), (false, vertices[b as usize])]));
    }
    // faces: wires, with degenerate edges where a loop jumps at a pole
    let mut faces = Vec::with_capacity(rec.faces.len());
    for (fi, f) in rec.faces.iter().enumerate() {
        let s = face_surfaces[fi];
        let mut wires = Vec::new();
        for l in &f.loops {
            let Loop::Edges { edges: uses } = l else { continue };
            let mut items = Vec::new();
            for (k, u) in uses.iter().enumerate() {
                items.push((u.forward, edges[u.edge as usize]));
                let next = &uses[(k + 1) % uses.len()];
                let end = pcurve_end(&u.pcurve, u.forward);
                let start = pcurve_end(&next.pcurve, !next.forward);
                if let (Some(p), Some(q)) = (end, start) {
                    let gap = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt();
                    if gap > 1e-9 * (1.0 + p[0].abs().max(p[1].abs())) {
                        let e = &rec.edges[u.edge as usize];
                        let v = if u.forward { e.vertices[1] } else { e.vertices[0] };
                        let pc = w.line2(p, q);
                        let data =
                            format!(" {} 1 1 1\n2 {pc} {s} 0 0 1\n0\n", fmt_tol(rec.vertices[v as usize].tolerance));
                        let vs = vertices[v as usize];
                        items.push((true, w.add_shape("Ed", &data, "0101000", &[(true, vs), (false, vs)])));
                    }
                }
            }
            wires.push(w.add_shape("Wi", "", "0101100", &items));
        }
        let data = format!("0  {} {s} 0\n", fmt_tol(rec.tolerance));
        let children: Vec<(bool, usize)> = wires.iter().map(|&x| (true, x)).collect();
        faces.push(w.add_shape("Fa", &data, "0111000", &children));
    }
    let mut shells = Vec::with_capacity(rec.shells.len());
    for sh in &rec.shells {
        let solidcore_record::brep::Shell::Faces { faces: fs, .. } = sh else {
            shells.push(None);
            continue;
        };
        let children: Vec<(bool, usize)> = fs.iter().map(|f| (f.forward, faces[f.face as usize])).collect();
        shells.push(Some(w.add_shape("Sh", "", "0101100", &children)));
    }
    let mut tops = Vec::new();
    let mut used = vec![false; shells.len()];
    for r in rec.regions.iter().skip(1) {
        if r.void {
            continue;
        }
        let children: Vec<(bool, usize)> =
            r.shells.iter().filter_map(|&s| shells.get(s as usize).copied().flatten().map(|x| (true, x))).collect();
        for &s in &r.shells {
            if let Some(u) = used.get_mut(s as usize) {
                *u = true;
            }
        }
        tops.push(w.add_shape("So", "", "0100000", &children));
    }
    for (k, s) in shells.iter().enumerate() {
        if let (false, Some(s)) = (used[k], s) {
            tops.push(*s);
        }
    }
    Ok(tops)
}
