//! STEP files with netgen's shape properties, and the nglib OCC interface
//! (`occgeom.cpp`'s `LoadOCC_STEP` / `step_utils`, `nglib_occ.cpp`), over
//! solidcore's STEP reader and writer instead of OpenCascade's.
//!
//! Upstream reads all solids of a file into one geometry, each body placed
//! as the assembly places its part (once per use), and, from the STEP
//! entities:
//!
//! - names: any named representation item that became a solid, face or
//!   edge names it; a named shell names its faces;
//! - colours: the surface colour of a styled solid or face colours its
//!   faces (faces after solids); a curve colour on a solid, face or edge
//!   colours its edges, with the style's *surface* colour (an upstream bug,
//!   kept: yellow if the style has none);
//! - `netgen_geometry_properties`: `COMPOUND_REPRESENTATION_ITEM`s holding a
//!   shape item and `VALUE_REPRESENTATION_ITEM`s `maxh` and `hpref`;
//! - `netgen_geometry_identification`: compounds holding a shape item and
//!   per identification its name, whether the shape is its source, the
//!   other shape, the transformation (row-major matrix, then vector; none
//!   unless both are nonzero) and the type.
//!
//! [`SolidGeometry::to_step`] writes the same (upstream's `WriteSTEP`).
//!
//! Differences: vertices are not named (solidcore keeps no vertex origins);
//! identifications are read and written for faces only (those of edges and
//! vertices follow from the faces'); a record's solids share the record's
//! body name when written; colours are kept as the file gives them (sRGB),
//! where OpenCascade 7.5 and later convert them to linear RGB.

use std::collections::HashMap;

use netgen_gprim::{Mat, Transformation, Vector};
use netgen_mesh::identifications::IdType;
use netgen_mesh::Mesh;
use netgen_meshing::basegeom::{NetgenGeometry, ShapeProperties};
use netgen_meshing::params::MeshingParameters;
use solidcore_record::brep::Brep;
use solidcore_record::step::p21::{self, Exchange, Param};
use solidcore_step::write::product::{bodies_with_face_ids, Colour, ExportBody, Header};

use crate::{err, geometry_from_records, GeometryError};

/// A solidcore geometry and the B-rep records it was made of (upstream's
/// `OCCGeometry` with its shape).
pub struct SolidGeometry {
    /// The geometry the mesher uses.
    pub geometry: NetgenGeometry,
    /// The records, in the order their shapes are numbered.
    pub records: Vec<Brep>,
}

/// Where a record's shapes start in the geometry's numbering.
#[derive(Clone, Copy, Debug, Default)]
struct Offsets {
    vertex: usize,
    edge: usize,
    face: usize,
    solid: usize,
}

fn n_solids(rec: &Brep) -> usize {
    rec.regions.iter().enumerate().filter(|(ri, r)| *ri != 0 && !r.void).count()
}

impl SolidGeometry {
    /// The geometry of `records` (see [`geometry_from_records`]).
    ///
    /// # Errors
    ///
    /// If a curve or surface cannot be evaluated.
    pub fn from_records(records: Vec<Brep>) -> Result<Self, GeometryError> {
        Ok(Self { geometry: geometry_from_records(&records)?, records })
    }

    fn offsets(&self) -> Vec<Offsets> {
        let mut out = Vec::with_capacity(self.records.len());
        let mut o = Offsets::default();
        for rec in &self.records {
            out.push(o);
            o.vertex += rec.vertices.len();
            o.edge += rec.edges.len();
            o.face += rec.faces.len();
            o.solid += n_solids(rec);
        }
        out
    }

    /// Writes the geometry as STEP with its names, colours, mesh sizes,
    /// hp refinement factors and face identifications (`WriteSTEP`).
    ///
    /// # Errors
    ///
    /// If solidcore cannot write a record.
    pub fn to_step(&self) -> Result<String, GeometryError> {
        let geo = &self.geometry;
        let offs = self.offsets();
        let colour = |c: [f64; 4]| Colour {
            rgb: [c[0] as f32, c[1] as f32, c[2] as f32],
            opacity: c[3] as f32,
            name: String::new(),
        };
        let bodies: Vec<ExportBody<'_>> = self
            .records
            .iter()
            .zip(&offs)
            .enumerate()
            .map(|(k, (rec, o))| {
                let name = (n_solids(rec) > 0)
                    .then(|| geo.solids[o.solid].name.clone())
                    .flatten()
                    .unwrap_or_else(|| format!("body{}", k + 1));
                let faces = (0..rec.faces.len())
                    .filter_map(|f| geo.faces[o.face + f].properties().col.map(|c| (f, colour(c))))
                    .collect();
                ExportBody { name, record: rec, color: None, faces, layer: String::new() }
            })
            .collect();
        let exported = bodies_with_face_ids(bodies, &Header::default()).map_err(|e| err(format!("STEP: {e:?}")))?;
        let mut text = exported.text;

        // the written file's items, as a reader sees them
        let ex = p21::parse(&text).map_err(|e| err(format!("STEP: {e:?}")))?;
        let read = solidcore_step::topology::read_solids_with(&ex, &crate::import::FitTrims);
        let mut face_item = vec![0u64; geo.faces.len()];
        let mut edge_item = vec![0u64; geo.edges.len()];
        let mut solid_item = vec![0u64; geo.solids.len()];
        for (k, o) in offs.iter().enumerate() {
            if let Some(ids) = exported.face_ids.first().and_then(|b| b.get(k)) {
                for (f, &id) in ids.iter().enumerate() {
                    face_item[o.face + f] = id;
                }
            }
            if let Some(s) = read.solids.get(k) {
                for (e, id) in s.edge_origin.iter().enumerate() {
                    if let (Some(id), Some(slot)) = (id, edge_item.get_mut(o.edge + e)) {
                        *slot = *id;
                    }
                }
                for j in 0..n_solids(&self.records[k]) {
                    solid_item[o.solid + j] = s.item;
                }
            }
        }
        for (f, &id) in face_item.iter().enumerate() {
            if let Some(name) = &geo.faces[f].properties().name {
                set_name(&mut text, id, name);
            }
        }
        for (e, &id) in edge_item.iter().enumerate() {
            if let Some(name) = &geo.edges[e].properties().name {
                set_name(&mut text, id, name);
            }
        }

        let mut out = Appender::new(&ex);
        let default = ShapeProperties::default();
        let shapes = solid_item
            .iter()
            .zip(&geo.solids)
            .map(|(&id, p)| (id, p))
            .chain(face_item.iter().enumerate().map(|(f, &id)| (id, geo.faces[f].properties())))
            .chain(edge_item.iter().enumerate().map(|(e, &id)| (id, geo.edges[e].properties())));
        for (id, p) in shapes {
            if id == 0 {
                continue;
            }
            let mut items = vec![format!("#{id}")];
            if p.maxh != default.maxh {
                items.push(out.real(p.maxh, "maxh"));
            }
            if p.hpref != default.hpref {
                items.push(out.real(p.hpref, "hpref"));
            }
            if items.len() > 1 {
                out.compound(&items, "netgen_geometry_properties");
            }
        }
        for (f, &id) in face_item.iter().enumerate() {
            let idents = geo.identifications.faces.of(f);
            if id == 0 || idents.is_empty() {
                continue;
            }
            let mut list = vec![format!("#{id}")];
            for ident in idents {
                let other = if ident.from == f { ident.to } else { ident.from };
                let Some(&to) = face_item.get(other).filter(|&&t| t != 0) else { continue };
                let mut items = vec![out.real(if ident.from == f { 1.0 } else { 0.0 }, ""), format!("#{to}")];
                let (m, v) = match ident.trafo {
                    Some(t) => (t.matrix().0, t.vector().0),
                    None => ([[0.0; 3]; 3], [0.0; 3]),
                };
                for row in m {
                    for x in row {
                        items.push(out.real(x, ""));
                    }
                }
                for x in v {
                    items.push(out.real(x, ""));
                }
                items.push(out.int(i32::from(ident.typ.0), ""));
                list.push(out.compound(&items, &ident.name));
            }
            out.compound(&list, "netgen_geometry_identification");
        }
        let at = text.rfind("ENDSEC;").ok_or_else(|| err("STEP: no DATA section end"))?;
        text.insert_str(at, &out.text);
        Ok(text)
    }

    /// The number of faces (upstream's face map, `Ng_OCC_GetFMap`).
    pub fn n_faces(&self) -> usize {
        self.geometry.faces.len()
    }

    /// Clears `mesh` and restricts its mesh size from the geometry
    /// (`Ng_OCC_SetLocalMeshSize`).
    pub fn set_local_mesh_size(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
        mesh.delete_mesh();
        mesh.geomtype = netgen_mesh::GeomType::OCC;
        self.geometry.analyse(mesh, mp);
    }

    /// Meshes the edges (`Ng_OCC_GenerateEdgeMesh`); false if the mesh has
    /// no points.
    pub fn generate_edge_mesh(&self, mesh: &mut Mesh, mp: &MeshingParameters) -> bool {
        self.geometry.find_edges(mesh, mp);
        !mesh.points().is_empty()
    }

    /// Meshes the faces and optimizes the surface mesh once more, as
    /// upstream does (`Ng_OCC_GenerateSurfaceMesh`); false if no points or
    /// no surface elements were added.
    pub fn generate_surface_mesh(&self, mesh: &mut Mesh, mp: &MeshingParameters) -> bool {
        let numpoints = mesh.points().len();
        self.geometry.mesh_surface(mesh, mp);
        netgen_meshing::improve2::optimize_surface(mesh, &self.geometry, mp);
        mesh.calc_surfaces_of_node();
        mesh.points().len() > numpoints && !mesh.surface_elements().is_empty()
    }

    /// The whole mesh (`OCCGeometry::GenerateMesh`); 0 on success.
    pub fn generate_mesh(&self, mesh: &mut Mesh, mp: &MeshingParameters) -> i32 {
        self.geometry.generate_mesh(mesh, mp)
    }

    /// Makes the mesh second order on the geometry
    /// (`Ng_OCC_Generate_SecondOrder`).
    pub fn generate_second_order(&self, mesh: &mut Mesh) {
        netgen_meshing::secondorder::make_second_order(&self.geometry, mesh);
    }

    /// Refines the mesh uniformly, new points on the geometry
    /// (`Ng_OCC_Uniform_Refinement`).
    pub fn uniform_refinement(&self, mesh: &mut Mesh) {
        netgen_meshing::refine::refine(&self.geometry, mesh);
    }
}

/// Puts `name` into entity `#id`'s (empty) name.
fn set_name(text: &mut String, id: u64, name: &str) {
    if id == 0 {
        return;
    }
    let key = format!("#{id}=");
    let Some(start) = text.match_indices(&key).map(|(i, _)| i).find(|&i| i == 0 || text.as_bytes()[i - 1] == b'\n')
    else {
        return;
    };
    if let Some(open) = text[start..].find("('").map(|o| start + o + 2) {
        if text.as_bytes().get(open) == Some(&b'\'') {
            text.insert_str(open, &escape(name));
        }
    }
}

fn escape(s: &str) -> String {
    s.chars()
        .flat_map(|c| match c {
            '\'' => vec!['\'', '\''],
            '\\' => vec!['\\', '\\'],
            c if c.is_ascii() && !c.is_ascii_control() => vec![c],
            _ => vec!['_'],
        })
        .collect()
}

/// New entities after the last one of a file.
struct Appender {
    next: u64,
    text: String,
}

impl Appender {
    fn new(ex: &Exchange) -> Self {
        Self { next: ex.entities.keys().copied().max().unwrap_or(0) + 1, text: String::new() }
    }

    fn add(&mut self, entity: &str) -> String {
        let id = self.next;
        self.next += 1;
        self.text += &format!("#{id}={entity};\n");
        format!("#{id}")
    }

    fn real(&mut self, v: f64, name: &str) -> String {
        let e =
            format!("VALUE_REPRESENTATION_ITEM('{}',LENGTH_MEASURE({}))", escape(name), solidcore_step::write::real(v));
        self.add(&e)
    }

    fn int(&mut self, v: i32, name: &str) -> String {
        self.add(&format!("INTEGER_REPRESENTATION_ITEM('{}',{v})", escape(name)))
    }

    fn compound(&mut self, items: &[String], name: &str) -> String {
        self.add(&format!(
            "COMPOUND_REPRESENTATION_ITEM('{}',LIST_REPRESENTATION_ITEM(({})))",
            escape(name),
            items.join(",")
        ))
    }
}

/// Which shapes of the geometry each STEP item became.
#[derive(Default)]
struct ItemMap {
    solids: HashMap<u64, Vec<usize>>,
    /// Per solid item, the record's faces and edges.
    solid_faces: HashMap<u64, Vec<usize>>,
    solid_edges: HashMap<u64, Vec<usize>>,
    faces: HashMap<u64, Vec<usize>>,
    edges: HashMap<u64, Vec<usize>>,
}

fn str_param(p: Option<&Param>) -> Option<&str> {
    p.and_then(Param::as_str).filter(|s| !s.is_empty())
}

/// The first number in a parameter (`LENGTH_MEASURE(0.5)`, `0.5`, `1`).
fn number(p: &Param) -> Option<f64> {
    match p {
        Param::Real(x) => Some(*x),
        Param::Int(i) => Some(*i as f64),
        Param::Typed(_, items) | Param::List(items) => items.iter().find_map(number),
        _ => None,
    }
}

/// The references in a parameter, in order.
fn refs(p: &Param, out: &mut Vec<u64>) {
    match p {
        Param::Ref(id) => out.push(*id),
        Param::Typed(_, items) | Param::List(items) => {
            for q in items {
                refs(q, out);
            }
        }
        _ => {}
    }
}

/// The elements of a `COMPOUND_REPRESENTATION_ITEM`, with its name.
fn compound(ex: &Exchange, id: u64) -> Option<(&str, Vec<u64>)> {
    let e = ex.get(id)?;
    if e.name() != "COMPOUND_REPRESENTATION_ITEM" {
        return None;
    }
    let mut items = Vec::new();
    refs(e.params().get(1)?, &mut items);
    Some((e.params().first()?.as_str().unwrap_or(""), items))
}

fn value(ex: &Exchange, id: u64) -> Option<f64> {
    ex.get(id)?.params().get(1).and_then(number)
}

/// A colour entity's RGB (`COLOUR_RGB`, `DRAUGHTING_PRE_DEFINED_COLOUR`).
fn colour_rgb(ex: &Exchange, id: u64) -> Option<[f64; 3]> {
    let e = ex.get(id)?;
    let p = e.params();
    match e.name() {
        "COLOUR_RGB" => Some([number(p.get(1)?)?, number(p.get(2)?)?, number(p.get(3)?)?]),
        "DRAUGHTING_PRE_DEFINED_COLOUR" => match p.first()?.as_str()? {
            "red" => Some([1., 0., 0.]),
            "green" => Some([0., 1., 0.]),
            "blue" => Some([0., 0., 1.]),
            "yellow" => Some([1., 1., 0.]),
            "magenta" => Some([1., 0., 1.]),
            "cyan" => Some([0., 1., 1.]),
            "black" => Some([0., 0., 0.]),
            "white" => Some([1., 1., 1.]),
            _ => None,
        },
        _ => None,
    }
}

/// The surface colour (with opacity) and whether a curve colour is set, of
/// the styles below `id`.
#[derive(Default)]
struct Style {
    surf: Option<[f64; 3]>,
    transparency: Option<f64>,
    curve: bool,
}

fn collect_style(ex: &Exchange, id: u64, in_surface: bool, st: &mut Style, depth: usize) {
    let Some(e) = ex.get(id) else { return };
    if depth > 32 {
        return;
    }
    let name = e.name();
    if name == "CURVE_STYLE" {
        let mut r = Vec::new();
        if let Some(c) = e.params().get(3) {
            refs(c, &mut r);
        }
        if r.iter().any(|&c| colour_rgb(ex, c).is_some()) {
            st.curve = true;
        }
        return;
    }
    if name == "SURFACE_STYLE_TRANSPARENT" && in_surface {
        st.transparency = e.params().first().and_then(number);
        return;
    }
    if in_surface && st.surf.is_none() {
        if let Some(c) = colour_rgb(ex, id) {
            st.surf = Some(c);
            return;
        }
    }
    let surface = in_surface || name == "SURFACE_STYLE_USAGE";
    let mut r = Vec::new();
    for p in e.params() {
        refs(p, &mut r);
    }
    for c in r {
        collect_style(ex, c, surface, st, depth + 1);
    }
}

/// Reads a STEP file into one geometry with upstream's shape properties
/// and identifications (`LoadOCC_STEP`); also returns why solids could not
/// be read.
///
/// # Errors
///
/// If the file cannot be parsed, no solid can be read, or a record cannot
/// be evaluated.
pub fn read_step_geometry(text: &str) -> Result<(SolidGeometry, Vec<String>), GeometryError> {
    let read = read_step_traced(text)?;
    Ok((read.geometry, read.failures))
}

/// A STEP file read into one geometry ([`read_step_traced`]), with the STEP
/// face each of its faces was read from.
pub struct StepRead {
    /// The geometry, as [`read_step_geometry`] reads it.
    pub geometry: SolidGeometry,
    /// Why solids of the file could not be read.
    pub failures: Vec<String>,
    /// Per face of the geometry, the number `n` of the STEP face entity
    /// `#n` it was read from; `None` for a face the kernel made while
    /// placing a part. A part placed twice in an assembly gives each of its
    /// STEP faces two faces of the geometry.
    pub face_entities: Vec<Option<u64>>,
}

/// [`read_step_geometry`], also returning the STEP face entity of every
/// face, so that a caller can match the faces to another reader's of the
/// same file.
///
/// # Errors
///
/// As [`read_step_geometry`].
pub fn read_step_traced(text: &str) -> Result<StepRead, GeometryError> {
    let ex = p21::parse(text).map_err(|e| err(format!("STEP: {e:?}")))?;
    let read = solidcore_step::topology::read_solids_with(&ex, &crate::import::FitTrims);
    let failures: Vec<String> =
        read.failures.iter().map(|f| format!("STEP solid #{}: {}", f.item, f.message)).collect();
    if read.solids.is_empty() {
        return Err(err(format!("STEP: no solid read ({})", failures.join("; "))));
    }
    let placed = crate::assembly::placed_solids(&ex, &read).map_err(err)?;
    let records: Vec<Brep> = placed.iter().map(|s| s.brep.clone()).collect();
    let mut sg = SolidGeometry::from_records(records)?;
    let offs = sg.offsets();

    let mut map = ItemMap::default();
    // solidcore records no origin (0) for a face it made while placing a part
    let mut face_entities: Vec<Option<u64>> = vec![None; sg.geometry.faces.len()];
    for (s, o) in placed.iter().zip(&offs) {
        for (f, &id) in s.face_origin.iter().enumerate() {
            face_entities[o.face + f] = (id != 0).then_some(id);
        }
    }
    for (s, o) in placed.iter().zip(&offs) {
        let rec = &s.brep;
        map.solids.entry(s.item).or_default().extend(o.solid..o.solid + n_solids(rec));
        map.solid_faces.entry(s.item).or_default().extend(o.face..o.face + rec.faces.len());
        map.solid_edges.entry(s.item).or_default().extend(o.edge..o.edge + rec.edges.len());
        for (f, &id) in s.face_origin.iter().enumerate() {
            map.faces.entry(id).or_default().push(o.face + f);
        }
        for (e, id) in s.edge_origin.iter().enumerate() {
            if let Some(id) = id {
                map.edges.entry(*id).or_default().push(o.edge + e);
            }
        }
    }
    let geo = &mut sg.geometry;
    let mut ids: Vec<u64> = ex.entities.keys().copied().collect();
    ids.sort_unstable();

    // colours: solids, then faces, then edges
    let mut styled: [Vec<(u64, Style)>; 3] = Default::default();
    for &id in &ids {
        let e = &ex.entities[&id];
        if !e.name().ends_with("STYLED_ITEM") {
            continue;
        }
        let p = e.params();
        let Some(item) = p.get(2).and_then(Param::as_ref_id) else { continue };
        let mut st = Style::default();
        let mut r = Vec::new();
        if let Some(styles) = p.get(1) {
            refs(styles, &mut r);
        }
        for s in r {
            collect_style(&ex, s, false, &mut st, 0);
        }
        let kind = if map.solids.contains_key(&item) {
            0
        } else if map.faces.contains_key(&item) {
            1
        } else if map.edges.contains_key(&item) {
            2
        } else {
            continue;
        };
        styled[kind].push((item, st));
    }
    for (kind, list) in styled.iter().enumerate() {
        for (item, st) in list {
            let surf = st.surf.map(|c| [c[0], c[1], c[2], 1.0 - st.transparency.unwrap_or(0.0)]);
            let (faces, edges): (Vec<usize>, Vec<usize>) = match kind {
                0 => (map.solid_faces[item].clone(), map.solid_edges[item].clone()),
                1 => {
                    let faces = map.faces[item].clone();
                    let edges = faces.iter().flat_map(|&f| geo.faces[f].edges().to_vec()).collect();
                    (faces, edges)
                }
                _ => (Vec::new(), map.edges[item].clone()),
            };
            if let Some(c) = surf {
                for &f in &faces {
                    geo.faces[f].properties_mut().col = Some(c);
                }
            }
            if st.curve {
                // upstream colours the edges with the surface colour
                let c = surf.unwrap_or([1.0, 1.0, 0.0, 1.0]);
                for &e in &edges {
                    geo.edges[e].properties_mut().col = Some(c);
                }
            }
        }
    }

    // names, in file order
    for &id in &ids {
        let e = &ex.entities[&id];
        let Some(name) = str_param(e.params().first()) else { continue };
        if let Some(s) = map.solids.get(&id) {
            for &k in s {
                geo.solids[k].name = Some(name.to_owned());
            }
        } else if let Some(fs) = map.faces.get(&id) {
            for &f in fs {
                geo.faces[f].properties_mut().name = Some(name.to_owned());
            }
        } else if let Some(es) = map.edges.get(&id) {
            for &k in es {
                geo.edges[k].properties_mut().name = Some(name.to_owned());
            }
        } else if e.name().ends_with("_SHELL") {
            let mut r = Vec::new();
            if let Some(list) = e.params().get(1) {
                refs(list, &mut r);
            }
            for f in r {
                // an ORIENTED_FACE stands for its face
                let f = match ex.get(f) {
                    Some(o) if o.name() == "ORIENTED_FACE" => o.params().get(2).and_then(Param::as_ref_id).unwrap_or(f),
                    _ => f,
                };
                for &k in map.faces.get(&f).into_iter().flatten() {
                    geo.faces[k].properties_mut().name = Some(name.to_owned());
                }
            }
        }
    }

    // netgen's own properties and identifications
    let mut have_idents = false;
    for &id in &ids {
        let Some((cname, items)) = compound(&ex, id) else { continue };
        let Some((&shape, rest)) = items.split_first() else { continue };
        if cname == "netgen_geometry_identification" {
            let Some(&from_face) = map.faces.get(&shape).and_then(|v| v.first()) else { continue };
            for &ci in rest {
                let Some((iname, el)) = compound(&ex, ci) else { continue };
                if el.len() < 15 {
                    continue;
                }
                let Some(&other) = map.faces.get(&el[1]).and_then(|v| v.first()) else { continue };
                if value(&ex, el[0]).unwrap_or(0.0) == 0.0 {
                    // the identification is read from its source shape
                    continue;
                }
                let r: Vec<f64> = el[2..14].iter().map(|&k| value(&ex, k).unwrap_or(0.0)).collect();
                let m = [[r[0], r[1], r[2]], [r[3], r[4], r[5]], [r[6], r[7], r[8]]];
                let v = [r[9], r[10], r[11]];
                let mnorm = m.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
                let trafo = (mnorm != 0.0 && v.iter().map(|x| x * x).sum::<f64>() != 0.0)
                    .then(|| Transformation::new(Mat(m), Vector(v)));
                let typ = ex.get(el[14]).and_then(|e| e.params().get(1)).and_then(number).unwrap_or(0.0) as i32;
                geo.identify_faces(from_face, other, trafo, IdType(typ as u8), iname);
                have_idents = true;
            }
            continue;
        }
        if cname != "netgen_geometry_properties" {
            continue;
        }
        let mut targets: Vec<&mut ShapeProperties> = Vec::new();
        let (solids, faces, edges) = (map.solids.get(&shape), map.faces.get(&shape), map.edges.get(&shape));
        let (fl, el) = (faces.cloned().unwrap_or_default(), edges.cloned().unwrap_or_default());
        for (k, p) in geo.solids.iter_mut().enumerate() {
            if solids.is_some_and(|s| s.contains(&k)) {
                targets.push(p);
            }
        }
        for (k, f) in geo.faces.iter_mut().enumerate() {
            if fl.contains(&k) {
                targets.push(f.properties_mut());
            }
        }
        for (k, e) in geo.edges.iter_mut().enumerate() {
            if el.contains(&k) {
                targets.push(e.properties_mut());
            }
        }
        for &pi in rest {
            let Some(pe) = ex.get(pi) else { continue };
            let Some(v) = pe.params().get(1).and_then(number) else { continue };
            match pe.params().first().and_then(Param::as_str) {
                Some("maxh") => targets.iter_mut().for_each(|t| t.maxh = v),
                Some("hpref") => targets.iter_mut().for_each(|t| t.hpref = v),
                _ => {}
            }
        }
    }
    if have_idents {
        geo.process_identifications();
    }
    sg.propagate_maxh();
    Ok(StepRead { geometry: sg, failures, face_entities })
}

/// Reads a STEP file (`Ng_OCC_Load_STEP`), see [`read_step_geometry`].
///
/// # Errors
///
/// If the file cannot be read or holds no readable solid.
pub fn load_step(path: impl AsRef<std::path::Path>) -> Result<SolidGeometry, GeometryError> {
    let bytes = std::fs::read(path.as_ref()).map_err(|e| err(format!("{}: {e}", path.as_ref().display())))?;
    Ok(read_step_geometry(&String::from_utf8_lossy(&bytes))?.0)
}

/// The records with each one's faces cut where the others touch it
/// (solidcore's imprint of every other record), so that solids touching
/// along part of a face get a common face for
/// [`geometry_from_records_glued`](crate::geometry_from_records_glued).
///
/// # Errors
///
/// If solidcore cannot convert or imprint a record.
pub fn glue_records(records: &[Brep]) -> Result<Vec<Brep>, GeometryError> {
    use solidcore_ops::body::Body;
    let body = |r: &Brep| Body::from_record(r, false).map(|b| b.0).map_err(|e| err(format!("record: {e:?}")));
    let mut out = Vec::with_capacity(records.len());
    for (i, r) in records.iter().enumerate() {
        let mut b = body(r)?;
        for (j, t) in records.iter().enumerate() {
            if i != j {
                b = solidcore_ops::boolean::imprint(b, body(t)?).map_err(|e| err(format!("imprint: {e:?}")))?.0;
            }
        }
        out.push(b.to_record().map_err(|e| err(format!("record: {e:?}")))?.0);
    }
    Ok(out)
}

impl SolidGeometry {
    /// The geometry of `records` glued: imprinted on each other, and their
    /// coinciding faces made one with a solid on each side (upstream's
    /// `GlueGeometry`, which uses OpenCascade's general fuse; overlapping
    /// solids are not split into their common and separate parts here).
    ///
    /// # Errors
    ///
    /// If solidcore cannot imprint the records or the geometry cannot be
    /// built.
    pub fn glued(records: Vec<Brep>) -> Result<Self, GeometryError> {
        let records = glue_records(&records)?;
        Ok(Self { geometry: crate::geometry_from_records_glued(&records)?, records })
    }

    /// All faces sewn into one body where their edges and vertices coincide
    /// within `tolerance`, a solid if they close (upstream's `SewFaces`
    /// followed by `MakeSolid`); returns whether it closed. Shape
    /// properties are not kept.
    ///
    /// # Errors
    ///
    /// If solidcore cannot sew the records.
    pub fn sew(&mut self, tolerance: f64) -> Result<bool, GeometryError> {
        use solidcore_ops::body::Body;
        let bodies: Vec<Body> = self
            .records
            .iter()
            .map(|r| Body::from_record(r, false).map(|b| b.0).map_err(|e| err(format!("record: {e:?}"))))
            .collect::<Result<_, _>>()?;
        let refs: Vec<&Body> = bodies.iter().collect();
        let sewn = solidcore_ops::stitch::sew(&refs, tolerance).map_err(|e| err(format!("sewing: {e:?}")))?;
        let rec = sewn.body.to_record().map_err(|e| err(format!("record: {e:?}")))?.0;
        *self = Self::from_records(vec![rec])?;
        Ok(sewn.closed)
    }

    /// Repairs tolerance defects of each record (solidcore's healer: short
    /// edges, sliver faces), standing in for upstream's `HealGeometry` with
    /// OpenCascade's shape fixing; returns how many records changed. Shape
    /// properties are not kept.
    ///
    /// # Errors
    ///
    /// If solidcore cannot check or heal a record.
    pub fn heal(&mut self) -> Result<usize, GeometryError> {
        use solidcore_ops::body::Body;
        let mut changed = 0;
        let mut records = Vec::with_capacity(self.records.len());
        for r in &self.records {
            let (b, order) = Body::from_record(r, false).map_err(|e| err(format!("record: {e:?}")))?;
            let (healed, _) =
                solidcore_ops::heal::heal_tolerance_defects(&b, &order).map_err(|e| err(format!("healing: {e:?}")))?;
            match healed {
                Some(h) => {
                    changed += 1;
                    records.push(h.record);
                }
                None => records.push(r.clone()),
            }
        }
        if changed > 0 {
            *self = Self::from_records(records)?;
        }
        Ok(changed)
    }
}

impl SolidGeometry {
    /// A 2D geometry of planar sheets in the xy plane (upstream's OCC
    /// geometry with dimension 2), see
    /// [`geometry_from_records_2d`](crate::geometry_from_records_2d).
    ///
    /// # Errors
    ///
    /// If a curve or surface cannot be evaluated.
    pub fn from_records_2d(records: Vec<Brep>) -> Result<Self, GeometryError> {
        Ok(Self { geometry: crate::geometry_from_records_2d(&records)?, records })
    }

    /// Passes the solids' maximal mesh sizes on to their faces and the
    /// faces' to their edges, as upstream does when it builds the geometry
    /// (`BuildFMap`); call it after changing solid or face sizes.
    pub fn propagate_maxh(&mut self) {
        let geo = &mut self.geometry;
        for f in geo.faces.iter_mut() {
            let mut h = f.properties().maxh;
            for d in [f.domin(), f.domout()] {
                if let Some(s) = usize::try_from(d).ok().and_then(|d| geo.solids.get(d)) {
                    h = h.min(s.maxh);
                }
            }
            f.properties_mut().maxh = h;
        }
        for k in 0..geo.faces.len() {
            let h = geo.faces[k].properties().maxh;
            for e in geo.faces[k].edges().to_vec() {
                let p = geo.edges[e].properties_mut();
                p.maxh = p.maxh.min(h);
            }
        }
    }
}
