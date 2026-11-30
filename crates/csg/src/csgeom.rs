//! The CSG geometry (`csgeom.hpp` / `csgeom.cpp`): primitives, their
//! surfaces, named solids and top-level objects.

use std::collections::HashMap;
use std::rc::Rc;

use netgen_gprim::{BBox, BoxSphere, Point3};

use crate::solid::{Prims, Solid};
use crate::surface::{Primitive, Surface};

/// A surface of the geometry: surface `k` of primitive `prim`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SurfRef {
    /// The primitive.
    pub prim: usize,
    /// The surface of the primitive.
    pub k: usize,
}

/// A top-level object: a solid or a surface patch of a solid
/// (`TopLevelObject`).
#[derive(Clone, Debug)]
pub struct TopLevelObject {
    /// The solid.
    pub solid: Rc<Solid>,
    /// The surface of a surface patch.
    pub surface: Option<usize>,
    /// Colour (`red, green, blue`).
    pub rgb: [f64; 3],
    /// Visible flag.
    pub visible: bool,
    /// Transparent flag.
    pub transp: bool,
    /// Maximal mesh size.
    pub maxh: f64,
    /// Material name.
    pub material: String,
    /// Layer.
    pub layer: i32,
    /// Boundary condition of a surface patch.
    pub bc: i32,
    /// Boundary condition name of a surface patch.
    pub bcname: String,
}

/// A user-specified point (`CSGeometry::UserPoint`).
#[derive(Clone, Debug)]
pub struct UserPoint {
    /// The point.
    pub p: Point3,
    /// Index, 1-based, -1 for named points.
    pub index: i32,
    /// Name.
    pub name: String,
}

/// A boundary condition change on the surfaces of one top-level object
/// (`CSGeometry::BCModification`).
#[derive(Clone, Debug)]
pub struct BcModification {
    /// The surface.
    pub si: i32,
    /// The top-level object.
    pub tlonr: i32,
    /// The boundary condition number.
    pub bcnr: i32,
    /// The boundary condition name.
    pub bcname: Option<String>,
}

/// A singular face of the input (`SingularFace`).
#[derive(Clone, Debug)]
pub struct SingularFaceSpec {
    /// The domain, 1-based.
    pub domnr: i32,
    /// The solid.
    pub sol: Rc<Solid>,
    /// The refinement factor.
    pub factor: f64,
}

/// A singular edge of the input (`SingularEdge`).
#[derive(Clone, Debug)]
pub struct SingularEdgeSpec {
    /// The domain, -1 for all.
    pub domnr: i32,
    /// First solid.
    pub sol1: Rc<Solid>,
    /// Second solid.
    pub sol2: Rc<Solid>,
    /// The refinement factor.
    pub factor: f64,
    /// Initial maximal mesh size, -1 for none.
    pub maxhinit: f64,
}

/// A singular point of the input (`SingularPoint`).
#[derive(Clone, Debug)]
pub struct SingularPointSpec {
    /// The solids.
    pub sols: [Rc<Solid>; 3],
    /// The refinement factor.
    pub factor: f64,
}

/// Flags of the `.geo` input (`ngcore::Flags`, the parts the parser
/// sets).
#[derive(Clone, Debug, Default)]
pub struct Flags {
    strflags: Vec<(String, String)>,
    numflags: Vec<(String, f64)>,
    defflags: Vec<String>,
    numlistflags: Vec<(String, Vec<f64>)>,
    strlistflags: Vec<(String, Vec<String>)>,
}

fn set_entry<T>(v: &mut Vec<(String, T)>, name: &str, val: T) {
    if let Some(e) = v.iter_mut().find(|(k, _)| k == name) {
        e.1 = val;
    } else {
        v.push((name.to_owned(), val));
    }
}

impl Flags {
    /// `SetFlag (name, string)`
    pub fn set_string(&mut self, name: &str, val: &str) {
        set_entry(&mut self.strflags, name, val.to_owned());
    }
    /// `SetFlag (name, double)`
    pub fn set_num(&mut self, name: &str, val: f64) {
        set_entry(&mut self.numflags, name, val);
    }
    /// `SetFlag (name)`
    pub fn set_define(&mut self, name: &str) {
        if !self.defflags.iter().any(|k| k == name) {
            self.defflags.push(name.to_owned());
        }
    }
    /// `SetFlag (name, Array<double>)`
    pub fn set_num_list(&mut self, name: &str, val: Vec<f64>) {
        set_entry(&mut self.numlistflags, name, val);
    }
    /// `SetFlag (name, Array<string>)`
    pub fn set_string_list(&mut self, name: &str, val: Vec<String>) {
        set_entry(&mut self.strlistflags, name, val);
    }
    /// `GetNumFlag`
    pub fn num(&self, name: &str, def: f64) -> f64 {
        self.numflags.iter().find(|(k, _)| k == name).map_or(def, |(_, v)| *v)
    }
    /// `NumFlagDefined`
    pub fn num_defined(&self, name: &str) -> bool {
        self.numflags.iter().any(|(k, _)| k == name)
    }
    /// `GetStringFlag` if `StringFlagDefined`.
    pub fn string(&self, name: &str) -> Option<&str> {
        self.strflags.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str())
    }
    /// `GetDefineFlag`
    pub fn define(&self, name: &str) -> bool {
        self.defflags.iter().any(|k| k == name)
    }
    /// `GetNumListFlag` if `NumListFlagDefined`.
    pub fn num_list(&self, name: &str) -> Option<&[f64]> {
        self.numlistflags.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_slice())
    }
    /// `GetStringListFlag` if `StringListFlagDefined`.
    pub fn string_list(&self, name: &str) -> Option<&[String]> {
        self.strlistflags.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_slice())
    }
}

/// A CSG geometry (`CSGeometry`).
pub struct CsGeometry {
    /// The primitives.
    pub prims: Vec<Box<dyn Primitive>>,
    surfaces: Vec<(String, SurfRef)>,
    /// The primitive of each surface (`surf2prim`).
    pub surf2prim: Vec<usize>,
    solids: Vec<(String, Rc<Solid>)>,
    /// The top-level objects.
    pub toplevelobjects: Vec<TopLevelObject>,
    /// User points.
    pub userpoints: Vec<UserPoint>,
    /// Refinement factors of the user points.
    pub userpoints_ref_factor: Vec<f64>,
    /// Points of identifications (`identpoints`).
    pub identpoints: Vec<Point3>,
    boundingbox: BBox<3>,
    identicsurfaces: HashMap<(i32, i32), bool>,
    isidenticto: Vec<i32>,
    ideps: f64,
    /// Identifications.
    pub identifications: Vec<crate::identify::Identification>,
    /// Singular faces.
    pub singfaces: Vec<SingularFaceSpec>,
    /// Singular edges.
    pub singedges: Vec<SingularEdgeSpec>,
    /// Singular points.
    pub singpoints: Vec<SingularPointSpec>,
    /// Boundary condition changes.
    pub bcmodifications: Vec<BcModification>,
    /// Named 2D spline curves (`splinecurves2d`).
    pub splinecurves2d: Vec<(String, std::rc::Rc<Vec<netgen_gprim::spline::SplineSeg>>)>,
    /// Named 3D spline curves (`splinecurves3d`).
    pub splinecurves3d: Vec<(String, std::rc::Rc<Vec<netgen_gprim::spline3d::SplineSeg3dEnum>>)>,
    cntsurfs: usize,
}

impl Default for CsGeometry {
    fn default() -> Self {
        Self::new()
    }
}

impl CsGeometry {
    /// `CSGeometry ()`
    pub fn new() -> Self {
        Self {
            prims: Vec::new(),
            surfaces: Vec::new(),
            surf2prim: Vec::new(),
            solids: Vec::new(),
            toplevelobjects: Vec::new(),
            userpoints: Vec::new(),
            userpoints_ref_factor: Vec::new(),
            identpoints: Vec::new(),
            boundingbox: BBox::new(Point3::new(-1000., -1000., -1000.), Point3::new(1000., 1000., 1000.)),
            identicsurfaces: HashMap::new(),
            isidenticto: Vec::new(),
            ideps: 1e-9,
            identifications: Vec::new(),
            singfaces: Vec::new(),
            singedges: Vec::new(),
            singpoints: Vec::new(),
            bcmodifications: Vec::new(),
            splinecurves2d: Vec::new(),
            splinecurves3d: Vec::new(),
            cntsurfs: 0,
        }
    }

    /// Defines a named 2D spline curve (`SetSplineCurve`).
    pub fn set_spline_curve2d(&mut self, name: &str, spl: Vec<netgen_gprim::spline::SplineSeg>) {
        let spl = std::rc::Rc::new(spl);
        if let Some(e) = self.splinecurves2d.iter_mut().find(|(n, _)| n == name) {
            e.1 = spl;
        } else {
            self.splinecurves2d.push((name.to_owned(), spl));
        }
    }

    /// The 2D spline curve named `name` (`GetSplineCurve2d`).
    pub fn spline_curve2d(&self, name: &str) -> Option<std::rc::Rc<Vec<netgen_gprim::spline::SplineSeg>>> {
        self.splinecurves2d.iter().find(|(n, _)| n == name).map(|(_, s)| s.clone())
    }

    /// Defines a named 3D spline curve (`SetSplineCurve`).
    pub fn set_spline_curve3d(&mut self, name: &str, spl: Vec<netgen_gprim::spline3d::SplineSeg3dEnum>) {
        let spl = std::rc::Rc::new(spl);
        if let Some(e) = self.splinecurves3d.iter_mut().find(|(n, _)| n == name) {
            e.1 = spl;
        } else {
            self.splinecurves3d.push((name.to_owned(), spl));
        }
    }

    /// The 3D spline curve named `name` (`GetSplineCurve3d`).
    pub fn spline_curve3d(&self, name: &str) -> Option<std::rc::Rc<Vec<netgen_gprim::spline3d::SplineSeg3dEnum>>> {
        self.splinecurves3d.iter().find(|(n, _)| n == name).map(|(_, s)| s.clone())
    }

    /// The primitives as a slice.
    pub fn prims(&self) -> &Prims {
        &self.prims
    }

    /// Adds a primitive and its surfaces (`AddSurfaces`), returns its
    /// index.
    pub fn add_primitive(&mut self, mut prim: Box<dyn Primitive>) -> usize {
        let pi = self.prims.len();
        for k in 0..prim.n_surfaces() {
            self.cntsurfs += 1;
            let name = format!("nnsurf{}", self.cntsurfs);
            prim.surface_mut(k).data_mut().name.clone_from(&name);
            if let Some(e) = self.surfaces.iter_mut().find(|(n, _)| *n == name) {
                e.1 = SurfRef { prim: pi, k };
            } else {
                self.surfaces.push((name, SurfRef { prim: pi, k }));
            }
            prim.pdata_mut().surfaceids[k] = (self.surfaces.len() - 1) as i32;
            self.surf2prim.push(pi);
        }
        self.prims.push(prim);
        pi
    }

    /// Number of surfaces (`GetNSurf`).
    pub fn n_surf(&self) -> usize {
        self.surfaces.len()
    }

    /// The surface reference of surface `i`.
    pub fn surf_ref(&self, i: usize) -> SurfRef {
        self.surfaces[i].1
    }

    /// Surface `i` (`GetSurface`).
    pub fn surface(&self, i: usize) -> &dyn Surface {
        let r = self.surfaces[i].1;
        self.prims[r.prim].surface(r.k)
    }

    /// Surface `i`, mutable.
    pub fn surface_mut(&mut self, i: usize) -> &mut dyn Surface {
        let r = self.surfaces[i].1;
        self.prims[r.prim].surface_mut(r.k)
    }

    /// The number of the surface `(prim, k)`.
    pub fn surface_index(&self, r: SurfRef) -> Option<usize> {
        self.surfaces.iter().position(|(_, s)| *s == r)
    }

    /// Defines a named solid (`SetSolid`); the solid is wrapped in a named
    /// root node. Redefining a name replaces the table entry; trees that
    /// already use the old solid keep it (upstream rewires the old root).
    pub fn set_solid(&mut self, name: &str, sol: Rc<Solid>) -> Rc<Solid> {
        let root = Solid::root(name, sol);
        if let Some(e) = self.solids.iter_mut().find(|(n, _)| n == name) {
            e.1 = root.clone();
        } else {
            self.solids.push((name.to_owned(), root.clone()));
        }
        root
    }

    /// The solid named `name` (`GetSolid`).
    pub fn solid(&self, name: &str) -> Option<&Rc<Solid>> {
        self.solids.iter().find(|(n, _)| n == name).map(|(_, s)| s)
    }

    /// The named solids, in definition order.
    pub fn solids(&self) -> impl Iterator<Item = (&str, &Rc<Solid>)> {
        self.solids.iter().map(|(n, s)| (n.as_str(), s))
    }

    /// Adds a top-level object (`SetTopLevelObject`), returns its index.
    pub fn set_top_level_object(&mut self, sol: Rc<Solid>, surf: Option<usize>) -> usize {
        let maxh = match surf {
            None => sol.maxh.get(),
            Some(s) => self.surface(s).data().maxh,
        };
        self.toplevelobjects.push(TopLevelObject {
            solid: sol,
            surface: surf,
            rgb: [0., 0., 1.],
            visible: true,
            transp: false,
            maxh,
            material: String::new(),
            layer: 1,
            bc: -1,
            bcname: "default".into(),
        });
        self.toplevelobjects.len() - 1
    }

    /// Adds a user point (`AddUserPoint`).
    pub fn add_user_point(&mut self, p: Point3, ref_factor: f64) {
        self.userpoints.push(UserPoint { p, index: self.userpoints.len() as i32 + 1, name: String::new() });
        self.userpoints_ref_factor.push(ref_factor);
    }

    /// The bounding box (`BoundingBox`).
    pub fn bounding_box(&self) -> &BBox<3> {
        &self.boundingbox
    }

    /// `SetBoundingBox`
    pub fn set_bounding_box(&mut self, b: BBox<3>) {
        self.boundingbox = b;
    }

    /// `SetIdEps`
    pub fn set_id_eps(&mut self, eps: f64) {
        self.ideps = eps;
    }

    /// `GetIdEps`
    pub fn id_eps(&self) -> f64 {
        self.ideps
    }

    /// `MaxSize`
    pub fn max_size(&self) -> f64 {
        let pmax = self.boundingbox.pmax();
        let pmin = self.boundingbox.pmin();
        let maxs = pmax[0].max(pmax[1]).max(pmax[2]);
        let mins = pmin[0].min(pmin[1]).min(pmin[2]);
        maxs.max(-mins) * 1.1
    }

    /// Applies the flags of a solid definition (`SetFlags`).
    pub fn set_flags(&mut self, solidname: &str, flags: &Flags) {
        let Some(solid) = self.solid(solidname).cloned() else {
            return;
        };
        let maxh = flags.num("maxh", -1.0);
        if maxh > 0.0 {
            for si in solid.surface_indices(&self.prims) {
                let s = self.surface_mut(si as usize);
                if s.data().maxh > maxh {
                    s.data_mut().maxh = maxh;
                }
            }
            solid.maxh.set(maxh);
        }
        if let Some(bcn) = flags.string("bcname") {
            for si in solid.surface_indices(&self.prims) {
                let d = self.surface_mut(si as usize).data_mut();
                if d.bcname == "default" {
                    d.bcname = bcn.to_owned();
                }
            }
        }
        if let Some(bcname) = flags.string_list("bcname") {
            if let Some(polysurfs) = self.polyhedron_surfs(&solid) {
                if bcname.len() != polysurfs.len() {
                    eprintln!(
                        "WARNING: solid \"{solidname}\" has {} surfaces and should get {} bc-names!",
                        polysurfs.len(),
                        bcname.len()
                    );
                }
                for (ps, name) in polysurfs.iter().zip(bcname) {
                    for &si in ps {
                        let d = self.surface_mut(si).data_mut();
                        if d.bcname == "default" {
                            d.bcname.clone_from(name);
                        }
                    }
                }
                return self.set_flags_bc(solidname, &solid, flags);
            }
            let surfind = solid.surface_indices(&self.prims);
            if bcname.len() != surfind.len() {
                eprintln!(
                    "WARNING: solid \"{solidname}\" has {} surfaces and should get {} bc-names!",
                    surfind.len(),
                    bcname.len()
                );
            }
            for (si, name) in surfind.iter().zip(bcname) {
                let d = self.surface_mut(*si as usize).data_mut();
                if d.bcname == "default" {
                    d.bcname.clone_from(name);
                }
            }
        }
        self.set_flags_bc(solidname, &solid, flags);
    }

    fn polyhedron_surfs(&self, solid: &Solid) -> Option<Vec<Vec<usize>>> {
        let prim = match &solid.op {
            crate::solid::SolidOp::Root(s1) => s1.primitive(),
            _ => solid.primitive(),
        }?;
        let poly = self.prims[prim].as_any_prim().downcast_ref::<crate::polyhedra::Polyhedra>()?;
        Some(poly.poly_surfs())
    }

    fn set_flags_bc(&mut self, solidname: &str, solid: &Solid, flags: &Flags) {
        if flags.num_defined("bc") {
            let bc = flags.num("bc", -1.0) as i32;
            for si in solid.surface_indices(&self.prims) {
                let d = self.surface_mut(si as usize).data_mut();
                if d.bcprop == -1 {
                    d.bcprop = bc;
                }
            }
        }
        if let Some(bcnum) = flags.num_list("bc") {
            if let Some(polysurfs) = self.polyhedron_surfs(solid) {
                if bcnum.len() != polysurfs.len() {
                    eprintln!(
                        "WARNING: solid \"{solidname}\" has {} surfaces and should get {} bc-numbers!",
                        polysurfs.len(),
                        bcnum.len()
                    );
                }
                for (ps, bc) in polysurfs.iter().zip(bcnum) {
                    for &si in ps {
                        let d = self.surface_mut(si).data_mut();
                        if d.bcprop == -1 {
                            d.bcprop = *bc as i32;
                        }
                    }
                }
                return;
            }
            let surfind = solid.surface_indices(&self.prims);
            if bcnum.len() != surfind.len() {
                eprintln!(
                    "WARNING: solid \"{solidname}\" has {} surfaces and should get {} bc-numbers!",
                    surfind.len(),
                    bcnum.len()
                );
            }
            for (si, bc) in surfind.iter().zip(bcnum) {
                let d = self.surface_mut(*si as usize).data_mut();
                if d.bcprop == -1 {
                    d.bcprop = *bc as i32;
                }
            }
        }
    }

    /// Finds coinciding surfaces (`FindIdenticSurfaces`).
    pub fn find_identic_surfaces(&mut self, eps: f64) {
        let nsurf = self.n_surf();
        self.identicsurfaces.clear();
        self.isidenticto = (0..nsurf as i32).collect();
        for i in 0..nsurf {
            for j in i + 1..nsurf {
                let mut inv = false;
                if self.surface(j).is_identic(self.surface(i), &mut inv, eps) {
                    self.identicsurfaces.insert((i as i32, j as i32), inv);
                    self.isidenticto[j] = self.isidenticto[i];
                }
            }
        }
    }

    /// Are surfaces `i` and `j` identic? (`identicsurfaces.Used`)
    pub fn identic_used(&self, i: i32, j: i32) -> bool {
        let key = if i < j { (i, j) } else { (j, i) };
        self.identicsurfaces.contains_key(&key)
    }

    /// The orientation flag of identic surfaces `i < j`.
    pub fn identic_inv(&self, i: i32, j: i32) -> Option<bool> {
        let key = if i < j { (i, j) } else { (j, i) };
        self.identicsurfaces.get(&key).copied()
    }

    /// `GetSurfaceClassRepresentant`
    pub fn surface_class_representant(&self, si: i32) -> i32 {
        self.isidenticto[si as usize]
    }

    pub(crate) fn reduce_solid(&mut self, sol: &Solid, b: &BoxSphere<3>) {
        for p in sol.primitive_ids() {
            self.prims[p].reduce_prim(b);
        }
    }

    pub(crate) fn unreduce_solid(&mut self, sol: &Solid) {
        for p in sol.primitive_ids() {
            self.prims[p].unreduce_prim();
        }
    }

    /// The surfaces of the solid that matter in `box`, each once
    /// (`GetSurfaceIndices (sol, box, locsurf)`).
    pub fn surface_indices_in_box(&mut self, sol: &Solid, b: &BoxSphere<3>) -> Vec<i32> {
        self.reduce_solid(sol, b);
        let mut locsurf = sol.surface_indices(&self.prims);
        self.unreduce_solid(sol);
        remove_duplicates_back(&mut locsurf);
        locsurf
    }

    /// The surfaces of the solid that are active in `box`, without
    /// removing duplicates (`IterateSolid (rpi)`, `GetSurfaceIndices`,
    /// `IterateSolid (urpi)`).
    pub fn surface_indices_in_box_raw(&mut self, sol: &Solid, b: &BoxSphere<3>) -> Vec<i32> {
        self.reduce_solid(sol, b);
        let locsurf = sol.surface_indices(&self.prims);
        self.unreduce_solid(sol);
        locsurf
    }

    /// The surface classes of the solid that matter in `box`, each once
    /// (`GetIndependentSurfaceIndices (sol, box, locsurf)`).
    pub fn independent_surface_indices_in_box(&mut self, sol: &Solid, b: &BoxSphere<3>) -> Vec<i32> {
        self.reduce_solid(sol, b);
        let mut locsurf = sol.surface_indices(&self.prims);
        self.unreduce_solid(sol);
        for s in &mut locsurf {
            *s = self.isidenticto[*s as usize];
        }
        remove_duplicates_back(&mut locsurf);
        locsurf
    }

    /// Maps surfaces to their classes, each once
    /// (`GetIndependentSurfaceIndices (locsurf)`).
    pub fn independent_surface_indices(&self, locsurf: &mut Vec<i32>) {
        for s in locsurf.iter_mut() {
            *s = self.isidenticto[*s as usize];
        }
        remove_duplicates_back(locsurf);
    }
}

/// Removes later duplicates going from the back with `DeleteElement`
/// (which moves the last element into the hole).
fn remove_duplicates_back(locsurf: &mut Vec<i32>) {
    let mut i = locsurf.len();
    while i > 0 {
        i -= 1;
        if locsurf[..i].contains(&locsurf[i]) {
            locsurf.swap_remove(i);
        }
    }
}
