//! The CSG geometry of a mesh file (`CSGeometry::LoadSurfaces`, through
//! `CSGeometryRegister::LoadFromMeshFile`): the surfaces written after
//! `endmesh` by [`save_surfaces`](crate::genmesh::save_surfaces), enough to
//! project points and curve the loaded mesh. Solids are not stored there.
//!
//! As upstream, plane normals are normalized again (which can change the
//! last digit), and a revolution face's `islast` flag is read inverted.

use std::rc::Rc;

use netgen_gprim::spline::{GeomPoint2, SplineSeg, SplineSeg3};
use netgen_gprim::spline3d::{SplineSeg3d, SplineSeg3dEnum};
use netgen_gprim::{BoxSphere, Point2, Point3, Vec3};

use crate::algprim::{Cone, Cylinder, Ellipsoid, EllipticCone, EllipticCylinder, Plane, Sphere, Torus};
use crate::csgeom::CsGeometry;
use crate::extrusion::ExtrusionFace;
use crate::revolution::RevolutionFace;
use crate::surface::{
    one_surface_point_in_solid, one_surface_vec_in_solid, InSolid, Primitive, PrimitiveData, Surface,
};

/// A surface without a primitive around it (`AddSurface` of a bare
/// surface).
struct BareSurface {
    s: Box<dyn Surface>,
    pd: PrimitiveData,
}

impl Primitive for BareSurface {
    fn pdata(&self) -> &PrimitiveData {
        &self.pd
    }
    fn pdata_mut(&mut self) -> &mut PrimitiveData {
        &mut self.pd
    }
    fn as_any_prim(&self) -> &dyn std::any::Any {
        self
    }
    fn box_in_solid(&self, _b: &BoxSphere<3>) -> InSolid {
        InSolid::Intersect
    }
    fn point_in_solid(&self, p: &Point3, eps: f64) -> InSolid {
        one_surface_point_in_solid(&*self.s, p, eps)
    }
    fn vec_in_solid(&self, p: &Point3, v: &Vec3, eps: f64) -> InSolid {
        one_surface_vec_in_solid(&*self.s, p, v, eps)
    }
    fn n_surfaces(&self) -> usize {
        1
    }
    fn surface(&self, _i: usize) -> &dyn Surface {
        &*self.s
    }
    fn surface_mut(&mut self, _i: usize) -> &mut dyn Surface {
        &mut *self.s
    }
}

fn gp(x: f64, y: f64) -> GeomPoint2 {
    GeomPoint2::new(Point2::new(x, y), 1.0, 0.0)
}

/// A 2D line or spline from raw data at `pos` (type, then the points).
fn spline2d(raw: &[f64], pos: &mut usize) -> Result<SplineSeg, String> {
    let typ = raw[*pos] as i32;
    *pos += 1;
    let mut p = Vec::new();
    for _ in 0..typ {
        p.push(gp(raw[*pos], raw[*pos + 1]));
        *pos += 2;
    }
    match typ {
        2 => Ok(SplineSeg::Line { p1: p[0].clone(), p2: p[1].clone() }),
        3 => Ok(SplineSeg::Spline3(SplineSeg3::new(p[0].clone(), p[1].clone(), p[2].clone()))),
        _ => Err(format!("unknown 2D spline type {typ}")),
    }
}

/// `SplineGeometry<3>::Load (raw_data, pos)`: the dimension, the number of
/// segments, then each segment's type and points.
fn spline_path(raw: &[f64], pos: &mut usize) -> Result<Vec<SplineSeg3dEnum>, String> {
    if raw[*pos] != 3.0 {
        return Err("wrong dimension of spline raw_data".into());
    }
    let n = raw[*pos + 1] as usize;
    *pos += 2;
    let mut segs = Vec::with_capacity(n);
    for _ in 0..n {
        let typ = raw[*pos] as i32;
        *pos += 1;
        let mut p = Vec::new();
        for _ in 0..typ {
            p.push(Point3::new(raw[*pos], raw[*pos + 1], raw[*pos + 2]));
            *pos += 3;
        }
        segs.push(match typ {
            2 => SplineSeg3dEnum::Line { p1: p[0], p2: p[1] },
            3 => SplineSeg3dEnum::Spline3(SplineSeg3d::new(p[0], p[1], p[2])),
            _ => return Err("something wrong with spline raw data".into()),
        });
    }
    Ok(segs)
}

fn need(c: &[f64], n: usize, name: &str) -> Result<(), String> {
    if c.len() < n {
        Err(format!("{name}: {} coefficients, {n} needed", c.len()))
    } else {
        Ok(())
    }
}

fn p3(c: &[f64], i: usize) -> Point3 {
    Point3::new(c[i], c[i + 1], c[i + 2])
}

fn v3(c: &[f64], i: usize) -> Vec3 {
    Vec3::new(c[i], c[i + 1], c[i + 2])
}

/// The surface of class `classname` with coefficients `c`, as upstream's
/// `SetPrimitiveData` and raw-data constructors make it.
fn surface(classname: &str, c: &[f64]) -> Result<Box<dyn Primitive>, String> {
    let bare =
        |s: Box<dyn Surface>| -> Box<dyn Primitive> { Box::new(BareSurface { s, pd: PrimitiveData::default() }) };
    Ok(match classname {
        "plane" => {
            need(c, 6, classname)?;
            Box::new(Plane::new(p3(c, 0), v3(c, 3)))
        }
        "sphere" => {
            need(c, 4, classname)?;
            Box::new(Sphere::new(p3(c, 0), c[3]))
        }
        "cylinder" => {
            need(c, 7, classname)?;
            Box::new(Cylinder::new(p3(c, 0), p3(c, 3), c[6]))
        }
        "ellipticcylinder" => {
            need(c, 9, classname)?;
            Box::new(EllipticCylinder::from_axes(p3(c, 0), v3(c, 3), v3(c, 6)))
        }
        "torus" => {
            need(c, 8, classname)?;
            Box::new(Torus::new(p3(c, 0), v3(c, 3), c[6], c[7]))
        }
        "cone" => {
            need(c, 8, classname)?;
            Box::new(Cone::new(p3(c, 0), p3(c, 3), c[6], c[7]))
        }
        "ellipsoid" => {
            need(c, 12, classname)?;
            Box::new(Ellipsoid::new(p3(c, 0), v3(c, 3), v3(c, 6), v3(c, 9)))
        }
        "ellipticcone" => {
            need(c, 11, classname)?;
            // the stored long axis comes first, so the constructor keeps
            // the order like SetPrimitiveData
            Box::new(EllipticCone::new(p3(c, 0), v3(c, 3), v3(c, 6), c[9], c[10]))
        }
        "extrusionface" => {
            let mut pos = 0;
            let profile = spline2d(c, &mut pos)?;
            let path = spline_path(c, &mut pos)?;
            need(c, pos + 3, classname)?;
            bare(Box::new(ExtrusionFace::new(profile, Rc::new(path), v3(c, pos))))
        }
        "revolutionface" => {
            let mut pos = 0;
            let spline = spline2d(c, &mut pos)?;
            need(c, pos + 8, classname)?;
            let (p0, v_axis) = (p3(c, pos), v3(c, pos + 3));
            // upstream reads the last flag inverted (`raw < 0.1`)
            bare(Box::new(RevolutionFace::new(spline, p0, v_axis, c[pos + 6] > 0.9, c[pos + 7] < 0.1)))
        }
        _ => return Err(format!("unknown surface class {classname}")),
    })
}

/// The geometry of the `csgsurfaces` section (`LoadSurfaces`); the text
/// starts with `csgsurfaces` (or directly with the number of surfaces).
///
/// # Errors
///
/// On unknown surface classes or malformed numbers.
pub fn load_surfaces(text: &str) -> Result<CsGeometry, String> {
    let mut tok = text.split_whitespace();
    let mut next = || tok.next().ok_or_else(|| "unexpected end of csgsurfaces".to_string());
    let first = next()?;
    let nsurfaces: usize = if first == "csgsurfaces" { next()?.parse() } else { first.parse() }
        .map_err(|e| format!("number of surfaces: {e}"))?;
    let mut geom = CsGeometry::new();
    for _ in 0..nsurfaces {
        let classname = next()?.to_owned();
        let size: usize = next()?.parse().map_err(|e| format!("{classname}: {e}"))?;
        let mut coeffs = Vec::with_capacity(size);
        for _ in 0..size {
            coeffs.push(next()?.parse::<f64>().map_err(|e| format!("{classname}: {e}"))?);
        }
        if classname == "dummy" {
            return Err("dummy surfaces are not supported".into());
        }
        geom.add_primitive(surface(&classname, &coeffs)?);
    }
    Ok(geom)
}

/// The CSG geometry stored after `endmesh` in a `.vol` file
/// (`CSGeometryRegister::LoadFromMeshFile`), `None` if there is none.
///
/// # Errors
///
/// If the `csgsurfaces` section is malformed.
pub fn load_from_vol(text: &str) -> Option<Result<CsGeometry, String>> {
    let pos = text.find("\nendmesh")?;
    let rest = &text[pos + "\nendmesh".len()..];
    let start = rest.find(|c: char| !c.is_whitespace())?;
    let rest = &rest[start..];
    rest.starts_with("csgsurfaces").then(|| load_surfaces(rest))
}
