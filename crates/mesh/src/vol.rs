//! netgen's `.vol` text format (`Mesh::Save(ostream&)` /
//! `Mesh::Load(istream&)` in `meshclass.cpp`).
//!
//! Writing is byte-identical to upstream, number formatting included (an
//! emulation of libc++'s iostream formatting). Reading follows upstream's token loop: sections are
//! recognized by keyword, unknown tokens (comments) are skipped, and the
//! post-processing (point classification, edge descriptor reconstruction)
//! is the same.
//!
//! Differences:
//!
//! - Malformed input is an error. Upstream stops reading at the first number
//!   that does not parse and keeps what it has, or runs into undefined
//!   behaviour for out-of-range numbers.
//! - Writing computes the updated topology numbering (see
//!   [`crate::topology`]) without storing it in the mesh, where upstream's
//!   `Save` stores it. Call [`Mesh::update_topology`] to mirror that.
//! - Subnormal numbers are read as such; libc++ reports them as out of range
//!   and upstream stops reading there.
//! - Anything after `endmesh` (the geometry upstream appends) is ignored
//!   here; the CSG surfaces there are read by `netgen_csg::loadsurf`.
//! - Compressed (`.vol.gz`) files are read and written. Binary archives
//!   (`.vol.bin`, ngcore's `BinaryOutArchive` of the whole mesh) are read
//!   and written by [`Mesh::load_vol`] and [`Mesh::save_vol`] as the
//!   default [`ArchiveFormat`](crate::volbin::ArchiveFormat); see
//!   [`crate::volbin`].

use std::fmt;
use std::path::Path;

use netgen_gprim::{Point3, Vector};

use crate::cpp_io::{Istream, Ostream, ParseError};
use crate::element::{Element, Element0d, Element2d, ElementType, Segment};
use crate::identifications::IdType;
use crate::index::{
    EdgeRegionIndex, FaceRegionIndex, PointIndex, SegmentIndex, SurfaceElementIndex, VertexRegionIndex,
    VolumeRegionIndex,
};
use crate::mesh::{GeomType, Mesh, TopologyNumbering};
use crate::region::{FaceRegion, DEFAULT_NAME};

/// The version written into the header line of `.vol` files.
pub const WRITER_VERSION: &str = concat!("netgen-rs-", env!("CARGO_PKG_VERSION"));

/// Error loading or saving a `.vol` file.
#[derive(Debug)]
pub enum VolError {
    /// The file could not be read or written.
    Io(std::io::Error),
    /// The file is malformed.
    Parse(ParseError),
    /// The file format is not supported.
    Unsupported(String),
    /// The binary archive (`.vol.bin`) is malformed or not supported.
    Archive(crate::volbin::VolBinError),
}

impl fmt::Display for VolError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "{e}"),
            Self::Parse(e) => write!(f, "malformed .vol file, {e}"),
            Self::Unsupported(s) => write!(f, "unsupported mesh file: {s}"),
            Self::Archive(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for VolError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::Parse(e) => Some(e),
            Self::Unsupported(_) => None,
            Self::Archive(e) => Some(e),
        }
    }
}

impl From<std::io::Error> for VolError {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e)
    }
}

impl From<crate::volbin::VolBinError> for VolError {
    fn from(e: crate::volbin::VolBinError) -> Self {
        Self::Archive(e)
    }
}

impl From<ParseError> for VolError {
    fn from(e: ParseError) -> Self {
        Self::Parse(e)
    }
}

/// The extension and the extension of the stem (`filename.extension()`,
/// `filename.stem().extension()`).
fn extensions(path: &Path) -> (String, String) {
    let ext = path.extension().map(|e| format!(".{}", e.to_string_lossy())).unwrap_or_default();
    let ext0 = path
        .file_stem()
        .map(Path::new)
        .and_then(Path::extension)
        .map(|e| format!(".{}", e.to_string_lossy()))
        .unwrap_or_default();
    (ext0, ext)
}

impl Mesh {
    /// Reads a mesh in `.vol` format (`Mesh::Load(istream&)`).
    ///
    /// # Errors
    ///
    /// If the text is malformed; see the [module docs](crate::vol).
    pub fn from_vol_str(text: &str) -> Result<Mesh, ParseError> {
        read(text)
    }

    /// The mesh in `.vol` format (`Mesh::Save(ostream&)`), with
    /// [`WRITER_VERSION`] in the header.
    pub fn to_vol_string(&self) -> String {
        write(self, WRITER_VERSION)
    }

    /// Loads a `.vol`, (gzip compressed) `.vol.gz` or binary archive
    /// `.vol.bin` file (`Mesh::Load(filename)`). Archives are read as the
    /// default [`ArchiveFormat`](crate::volbin::ArchiveFormat); use
    /// [`Mesh::from_volbin`] for others.
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn load_vol(path: impl AsRef<Path>) -> Result<Mesh, VolError> {
        use std::io::Read;
        let path = path.as_ref();
        let (ext0, ext) = extensions(path);
        if ext0 == ".vol" && ext == ".bin" {
            let data = std::fs::read(path)?;
            return Ok(crate::volbin::read(&data, &crate::volbin::ArchiveFormat::default())?);
        }
        let text = if ext0 == ".vol" && ext == ".gz" {
            let mut s = String::new();
            flate2::read::MultiGzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut s)?;
            s
        } else {
            std::fs::read_to_string(path)?
        };
        Ok(read(&text)?)
    }

    /// Saves as a `.vol` file, gzip compressed for `.vol.gz` and for names
    /// without `.vol`, which get `.vol.gz` appended, or as a binary archive
    /// for `.vol.bin` (the default
    /// [`ArchiveFormat`](crate::volbin::ArchiveFormat); use
    /// [`Mesh::to_volbin`] for others) (`Mesh::Save(filename)`). The
    /// compressed bytes need not equal zlib's, the content does.
    ///
    /// # Errors
    ///
    /// If the file cannot be written.
    pub fn save_vol(&self, path: impl AsRef<Path>) -> Result<(), VolError> {
        use std::io::Write;
        let path = path.as_ref();
        let (ext0, ext) = extensions(path);
        if ext0 == ".vol" && ext == ".bin" {
            return Ok(std::fs::write(path, crate::volbin::write(self, &crate::volbin::ArchiveFormat::default()))?);
        }
        if ext == ".vol" {
            return Ok(std::fs::write(path, self.to_vol_string())?);
        }
        let target = if ext0 == ".vol" && ext == ".gz" {
            path.to_path_buf()
        } else {
            let mut s = path.as_os_str().to_owned();
            s.push(".vol.gz");
            std::path::PathBuf::from(s)
        };
        let mut enc = flate2::write::GzEncoder::new(std::fs::File::create(target)?, flate2::Compression::default());
        enc.write_all(self.to_vol_string().as_bytes())?;
        enc.finish()?;
        Ok(())
    }
}

/// Writes `mesh` in `.vol` format with `version` in the header line
/// (`Mesh::Save(ostream&)`).
pub fn write(mesh: &Mesh, version: &str) -> String {
    write_with(mesh, version, |_| {})
}

/// Like [`write`], then `geometry` appends to the stream in its final
/// state, the way upstream's `geometry->SaveToMeshFile` does.
pub fn write_with(mesh: &Mesh, version: &str, geometry: impl FnOnce(&mut Ostream)) -> String {
    let mut o = Ostream::default();
    let fds = mesh.face_descriptors();
    let fd_of = |i: FaceRegionIndex| mesh.face_descriptor(i);

    o.s("# Generated by NETGEN ").s(version).endl().endl();
    o.s("mesh3d").s("\n");
    o.s("dimension\n").i(mesh.dimension()).s("\n");
    o.s("geomtype\n").i(mesh.geomtype.0).s("\n");

    o.s("\n");
    o.s("# surfnr\tdomin\tdomout\ttlosurf\tbcprop\n");
    o.s("facedescriptors\n");
    o.i(fds.len() as i64).s("\n");
    for fd in fds {
        o.i(fd.surfnr()).s(" ").i(fd.domain_in()).s(" ").i(fd.domain_out()).s(" ");
        o.i(fd.tlosurface()).s(" ").i(fd.bcproperty()).s("\n");
    }

    o.s("\n");
    o.s("# surfnr    bcnr   domin  domout      np      p1      p2      p3").s("\n");
    let geomtype = mesh.geomtype;
    let is_stl = geomtype == GeomType::STL;
    let is_uv = geomtype == GeomType::OCC || geomtype == GeomType::ACIS;
    o.s(if is_stl {
        "surfaceelementsgi"
    } else if is_uv {
        "surfaceelementsuv"
    } else {
        "surfaceelements"
    })
    .s("\n");
    o.i(mesh.surface_elements().len() as i64).s("\n");
    for el in mesh.surface_elements() {
        match fd_of(el.index()) {
            Some(fd) => {
                o.s(" ").i(fd.surfnr() + 1);
                o.s(" ").i(fd.bcproperty());
                o.s(" ").i(fd.domain_in());
                o.s(" ").i(fd.domain_out());
            }
            // quirk kept from upstream: three numbers for four columns
            None => {
                o.s(" 0 0 0");
            }
        }
        o.s(" ").i(el.np() as i64);
        for p in el.pnums() {
            o.s(" ").i(p.nr1());
        }
        if is_stl {
            for gi in el.geominfo() {
                o.s(" ").i(gi.trignum);
            }
        } else if is_uv {
            for gi in el.geominfo() {
                o.s(" ").f(gi.u);
                o.s(" ").f(gi.v);
            }
        }
        o.s("\n");
    }

    o.s("\n").s("\n");
    o.s("#  matnr      np      p1      p2      p3      p4").s("\n");
    o.s("volumeelements").s("\n");
    o.i(mesh.volume_elements().len() as i64).s("\n");
    for el in mesh.volume_elements() {
        o.i(el.index().nr1());
        o.s(" ").i(el.np() as i64);
        for p in el.pnums() {
            o.s(" ").i(p.nr1());
        }
        o.s("\n");
    }

    o.s("\n").s("\n");
    o.s("# p1   p2   trignum1   trignum2   dist1   dist2   edsi \n");
    o.s("edgesegmentsgi3").s("\n");
    o.i(mesh.segments().len() as i64).s("\n");
    for seg in mesh.segments() {
        o.width(8).i(seg[0].nr1());
        o.width(8).i(seg[1].nr1());
        o.s(" ");
        o.width(8).i(seg.geominfo(0).trignum);
        o.s(" ");
        o.width(8).i(seg.geominfo(1).trignum);
        o.s(" ");
        o.width(12);
        o.precision(16);
        o.f(seg.epgeominfo(0).dist);
        o.s(" ");
        o.width(12).f(seg.epgeominfo(1).dist);
        o.s(" ");
        o.width(8).i(seg.index().nr0());
        o.s("\n");
    }

    o.s("\n").s("\n");
    o.s("#          X             Y             Z").s("\n");
    o.s("points").s("\n");
    o.i(mesh.points().len() as i64).s("\n");
    o.precision(16);
    o.fixed();
    o.showpoint();
    for p in mesh.points() {
        o.width(22).f(p[0]).s("  ");
        o.width(22).f(p[1]).s("  ");
        o.width(22).f(p[2]).s("\n");
    }

    o.s("\n").s("\n");
    o.s("#          pnum             index").s("\n");
    o.s("pointelements").s("\n");
    o.i(mesh.pointelements.len() as i64).s("\n");
    for pel in &mesh.pointelements {
        o.width(8).i(pel.pnum.nr1()).s("  ");
        o.width(8).i(pel.index.nr1()).s("\n");
    }

    let ident = mesh.identifications();
    if ident.max_nr() > 0 {
        o.s("identifications\n");
        let cnt: usize = (1..=ident.max_nr()).map(|i| ident.pairs(i).len()).sum();
        o.i(cnt as i64).s("\n");
        for i in 1..=ident.max_nr() {
            for [a, b] in ident.pairs(i) {
                o.width(8).i(a.nr1());
                o.width(8).i(b.nr1());
                o.width(8).i(i).s("\n");
            }
        }
        o.s("identificationtypes\n");
        o.i(ident.max_nr()).s("\n");
        for i in 1..=ident.max_nr() {
            o.s(" ").i(ident.typ(i).0);
        }
        o.s("\n");
        o.s("identificationnames\n");
        o.i(ident.max_nr()).s("\n");
        for i in 1..=ident.max_nr() {
            let name = ident.name(i);
            o.s(if name.is_empty() { DEFAULT_NAME } else { name }).s("\n");
        }
    }

    let domnames = mesh.domain_names();
    let cntmat = domnames.iter().filter(|n| n.as_deref().is_some_and(|n| !n.is_empty())).count();
    if cntmat > 0 {
        o.s("materials").endl();
        o.i(cntmat as i64).endl();
        for (i, n) in domnames.iter().enumerate() {
            if let Some(n) = n.as_deref().filter(|n| !n.is_empty()) {
                o.i(i as i64 + 1).s(" ").s(n).endl();
            }
        }
    }

    let names = mesh.bc_names_by_number();
    if !names.is_empty() {
        o.s("\n\nbcnames").endl().i(names.len() as i64).endl();
        for (i, n) in names.iter().enumerate() {
            o.i(i as i64 + 1).s("\t").s(n).endl();
        }
        o.endl().endl();
    }

    let dim = mesh.dimension();
    let ncd2 = if dim >= 2 { mesh.n_regions(dim - 2) } else { 0 } as i32;
    let cntcd2names = (0..ncd2)
        .filter(|ii| {
            let n = mesh.region_name(dim - 2, ii + 1);
            n != DEFAULT_NAME && !n.is_empty()
        })
        .count();
    if cntcd2names > 0 {
        o.s("\n\ncd2names").endl().i(ncd2).endl();
        for i in 0..ncd2 {
            o.i(i + 1).s("\t").s(mesh.region_name(dim - 2, i + 1)).endl();
        }
        o.endl().endl();
    }

    let eds = mesh.edge_descriptors();
    if !eds.is_empty() {
        o.s("\n\nedgedescriptors").endl().i(eds.len() as i64).endl();
        for ed in eds {
            o.i(ed.edgenr()).s(" ").i(ed.surfnr(0)).s(" ").i(ed.surfnr(1)).s(" ");
            o.f(ed.sing_edge_left()).s(" ").f(ed.sing_edge_right()).s(" ");
            o.i(ed.tlosurface()).s(" ").i(ed.domain_in()).s(" ").i(ed.domain_out()).s(" ");
            o.s(ed.name.get()).endl();
        }
        o.endl().endl();
    }

    let ncd3 = mesh.ncd3_names();
    let cntcd3names = mesh.vertex_regions()[..ncd3].iter().filter(|r| r.name.is_set()).count();
    if cntcd3names > 0 {
        o.s("\n\ncd3names").endl().i(ncd3 as i64).endl();
        for i in 0..ncd3 as i32 {
            o.i(i + 1).s("\t").s(mesh.cd3_name(i)).endl();
        }
        o.endl().endl();
    }

    let cnt_sing = mesh.points().iter().filter(|p| p.singularity() >= 1.0).count();
    if cnt_sing > 0 {
        o.s("singular_points").endl().i(cnt_sing as i64).endl();
        for (i, p) in mesh.points().iter().enumerate() {
            if p.singularity() >= 1.0 {
                o.i(PointIndex::from_usize(i).nr1()).s("\t").f(p.singularity()).endl();
            }
        }
    }

    // `if (value)` upstream: non-zero, NaN included
    let ed_of = |s: &Segment| mesh.edge_descriptor(s.index());
    let sing_left: Vec<f64> = mesh.segments().iter().map(|s| ed_of(s).map_or(0.0, |ed| ed.sing_edge_left())).collect();
    let sing_right: Vec<f64> =
        mesh.segments().iter().map(|s| ed_of(s).map_or(0.0, |ed| ed.sing_edge_right())).collect();
    for (key, values) in [("singular_edge_left", &sing_left), ("singular_edge_right", &sing_right)] {
        let cnt = values.iter().filter(|&&v| v != 0.0).count();
        if cnt > 0 {
            o.s(key).endl().i(cnt as i64).endl();
            for (si, &v) in values.iter().enumerate() {
                if v != 0.0 {
                    o.i(SegmentIndex::from_usize(si).nr0()).s("\t").f(v).endl();
                }
            }
        }
    }

    let face_values = |f: fn(&FaceRegion) -> f64| -> Vec<f64> {
        mesh.surface_elements().iter().map(|el| fd_of(el.index()).map_or(0.0, f)).collect()
    };
    let inside = face_values(FaceRegion::domain_in_singular);
    let outside = face_values(FaceRegion::domain_out_singular);
    for (key, values) in [("singular_face_inside", &inside), ("singular_face_outside", &outside)] {
        let cnt = values.iter().filter(|&&v| v != 0.0).count();
        if cnt > 0 {
            o.s(key).endl().i(cnt as i64).endl();
            for (sei, &v) in values.iter().enumerate() {
                if v != 0.0 {
                    o.i(SurfaceElementIndex::from_usize(sei).nr0()).s("\t").f(v).endl();
                }
            }
        }
    }

    if !fds.is_empty() {
        o.endl().endl().s("#   Surfnr     Red     Green     Blue").endl();
        o.s("face_colours").endl().i(fds.len() as i64).endl();
        o.precision(8);
        o.fixed();
        o.showpoint();
        for fd in fds {
            let c = fd.surfcolour();
            o.width(8).i(fd.surfnr() + 1).s(" ");
            o.width(12).f(c[0]).s(" ");
            o.width(12).f(c[1]).s(" ");
            o.width(12).f(c[2]);
            o.endl();
        }
        o.s("face_transparencies").endl().i(fds.len() as i64).endl();
        for fd in fds {
            o.width(8).i(fd.surfnr() + 1).s(" ");
            o.width(12).f(fd.surfcolour()[3]).endl();
        }
    }

    // Save updates the topology first and writes the numbering unless it is
    // canonical
    let topo = mesh.updated_topology();
    if !mesh.is_canonical_numbering(&topo) {
        o.s("topology_edges").endl().i(topo.edges.len() as i64).endl();
        for e in &topo.edges {
            o.i(i64::from(e[0].nr1())).s(" ").i(i64::from(e[1].nr1())).endl();
        }
        o.s("topology_faces").endl().i(topo.faces.len() as i64).endl();
        for f in &topo.faces {
            let nr = |p: PointIndex| if p.is_valid() { i64::from(p.nr1()) } else { 0 };
            o.i(nr(f[0])).s(" ").i(nr(f[1])).s(" ").i(nr(f[2])).s(" ").i(nr(f[3])).endl();
        }
    }

    if mesh.curved.ishighorder {
        // a TextOutArchive on the same stream: one value per line
        let c = &mesh.curved;
        o.s("curvedelements").endl();
        for v in [&c.edgeorder, &c.faceorder, &c.edgecoeffsindex, &c.facecoeffsindex] {
            o.i(v.len() as i64).s("\n");
            for &x in v {
                o.i(i64::from(x)).s("\n");
            }
        }
        for v in [&c.edgecoeffs, &c.facecoeffs] {
            o.i(v.len() as i64).s("\n");
            for x in v {
                for k in 0..3 {
                    o.f(x[k]).s("\n");
                }
            }
        }
        o.i(c.edgeweight.len() as i64).s("\n");
        for &x in &c.edgeweight {
            o.f(x).s("\n");
        }
        o.i(i64::from(c.order)).s("\n");
        o.s(if c.rational { "t" } else { "f" }).s("\n");
        o.s(if c.ishighorder { "t" } else { "f" }).s("\n");
    }

    o.endl().endl().s("endmesh").endl().endl();
    geometry(&mut o);
    o.into_string()
}

/// `ReadNumberAndName`: the first line (from the current position) that
/// starts with an integer; returns it and the rest of the line after one
/// optional blank.
fn read_number_and_name<'a>(is: &mut Istream<'a>) -> Result<(i32, &'a str), ParseError> {
    loop {
        let line = is.line().ok_or_else(|| is.error("reached end of file while parsing"))?;
        let mut ls = Istream::new(line);
        if let Some(i) = ls.try_int() {
            ls.skip_one_blank();
            return Ok((i, ls.rest()));
        }
    }
}

fn count(is: &mut Istream<'_>) -> Result<usize, ParseError> {
    let n = is.int()?;
    usize::try_from(n).map_err(|_| is.error(format!("negative count {n}")))
}

fn pindex(is: &mut Istream<'_>) -> Result<PointIndex, ParseError> {
    Ok(PointIndex::from_nr1(is.int()?))
}

/// Reads a mesh in `.vol` format (`Mesh::Load(istream&)`).
///
/// # Errors
///
/// If the text is malformed; see the [module docs](self).
pub fn read(text: &str) -> Result<Mesh, ParseError> {
    let mut mesh = Mesh::new();
    let is = &mut Istream::new(text);

    let mut has_facedescriptors = false;
    let mut seg_surfnrs: Vec<(i32, i32)> = Vec::new();
    let mut seg_edgenrs: Vec<i32> = Vec::new();
    let mut seg_sis: Vec<i32> = Vec::new();
    let mut bcnames2d: Vec<String> = Vec::new();
    let mut topo_edges: Vec<[PointIndex; 2]> = Vec::new();
    let mut have_curved = false;

    while let Some(tok) = is.word() {
        match tok {
            "dimension" => {
                let d = is.int()?;
                mesh.set_dimension_raw(d);
            }
            "geomtype" => mesh.geomtype = GeomType(is.int()?),
            "facedescriptors" => {
                has_facedescriptors = true;
                for _ in 0..count(is)? {
                    let (surfnr, domin, domout, tlosurf, bcprop) =
                        (is.int()?, is.int()?, is.int()?, is.int()?, is.int()?);
                    let mut fd = FaceRegion::new(surfnr, domin, domout, tlosurf);
                    fd.set_bcproperty(bcprop);
                    mesh.add_face_descriptor(fd);
                }
            }
            "surfaceelements" | "surfaceelementsgi" | "surfaceelementsuv" => {
                let geominfo = tok == "surfaceelementsgi";
                let uv = tok == "surfaceelementsuv";
                for _ in 0..count(is)? {
                    let (surfnr, bcp, domin, domout) = (is.int()? - 1, is.int()?, is.int()?, is.int()?);
                    // the last matching face descriptor, like upstream
                    let found = mesh.face_descriptors().iter().rposition(|fd| {
                        fd.surfnr() == surfnr
                            && fd.bcproperty() == bcp
                            && fd.domain_in() == domin
                            && fd.domain_out() == domout
                    });
                    let faceind = match found {
                        Some(k) => FaceRegionIndex::from_usize(k),
                        None => {
                            let mut fd = FaceRegion::new(surfnr, domin, domout, 0);
                            fd.set_bcproperty(bcp);
                            mesh.add_face_descriptor(fd)
                        }
                    };
                    let mut nep = count(is)?;
                    if nep == 0 {
                        nep = 3;
                    }
                    let mut tri = Element2d::from_np(nep).map_err(|e| is.error(e.to_string()))?;
                    tri.set_index(faceind);
                    for j in 0..nep {
                        tri[j] = pindex(is)?;
                    }
                    if geominfo {
                        for j in 0..nep {
                            tri.geominfo_mut()[j].trignum = is.int()?;
                        }
                    }
                    if uv {
                        for j in 0..nep {
                            tri.geominfo_mut()[j].u = is.double()?;
                            tri.geominfo_mut()[j].v = is.double()?;
                        }
                    }
                    mesh.add_surface_element(tri);
                }
            }
            "volumeelements" => {
                for _ in 0..count(is)? {
                    let mut el = Element::new(ElementType::Tet).unwrap_or_else(|_| unreachable!());
                    let mut hi = is.int()?;
                    if hi == 0 {
                        hi = 1;
                    }
                    el.set_index(VolumeRegionIndex::from_nr1(hi));
                    let nep = count(is)?;
                    el.set_np(nep).map_err(|e| is.error(e.to_string()))?;
                    el.set_curved(nep != 4);
                    for j in 0..nep {
                        el[j] = pindex(is)?;
                    }
                    mesh.add_volume_element(el);
                }
            }
            "edgesegments" | "edgesegmentsgi" => {
                for _ in 0..count(is)? {
                    let mut seg = Segment::default();
                    let si = is.int()?;
                    let _hi = is.int()?;
                    seg[0] = pindex(is)?;
                    seg[1] = pindex(is)?;
                    if tok == "edgesegmentsgi" {
                        seg.geominfo_mut(0).trignum = is.int()?;
                        seg.geominfo_mut(1).trignum = is.int()?;
                    }
                    seg.set_index(EdgeRegionIndex::from_nr1(si));
                    mesh.add_segment(seg);
                }
            }
            "edgesegmentsgi2" => {
                for _ in 0..count(is)? {
                    let mut seg = Segment::default();
                    let si = is.int()?;
                    let _hi = is.int()?;
                    seg[0] = pindex(is)?;
                    seg[1] = pindex(is)?;
                    seg.geominfo_mut(0).trignum = is.int()?;
                    seg.geominfo_mut(1).trignum = is.int()?;
                    let (surfnr1, surfnr2, edgenr) = (is.int()?, is.int()?, is.int()?);
                    seg.epgeominfo_mut(0).dist = is.double()?;
                    let _epgi_edgenr = is.int()?;
                    seg.epgeominfo_mut(1).dist = is.double()?;
                    let gt = mesh.geomtype;
                    let index = if gt == GeomType::OCC || gt == GeomType::CSG { edgenr } else { si };
                    seg.set_index(EdgeRegionIndex::from_nr1(index));
                    seg_edgenrs.push(edgenr);
                    seg_surfnrs.push((surfnr1 - 1, surfnr2 - 1));
                    seg_sis.push(si);
                    mesh.add_segment(seg);
                }
            }
            "edgesegmentsgi3" => {
                for _ in 0..count(is)? {
                    let mut seg = Segment::default();
                    seg[0] = pindex(is)?;
                    seg[1] = pindex(is)?;
                    seg.geominfo_mut(0).trignum = is.int()?;
                    seg.geominfo_mut(1).trignum = is.int()?;
                    seg.epgeominfo_mut(0).dist = is.double()?;
                    seg.epgeominfo_mut(1).dist = is.double()?;
                    seg.set_index(EdgeRegionIndex::from_nr0(is.int()?));
                    mesh.add_segment(seg);
                }
            }
            "points" => {
                for _ in 0..count(is)? {
                    let p = Point3::new(is.double()?, is.double()?, is.double()?);
                    mesh.add_point(p);
                }
            }
            "pointelements" => {
                for _ in 0..count(is)? {
                    let pnum = pindex(is)?;
                    let index = VertexRegionIndex::from_nr1(is.int()?);
                    mesh.pointelements.push(Element0d::new(pnum, index));
                }
            }
            "identifications" => {
                for _ in 0..count(is)? {
                    let (pi1, pi2) = (pindex(is)?, pindex(is)?);
                    let ind = is.int()?;
                    if ind < 0 {
                        return Err(is.error(format!("negative identification number {ind}")));
                    }
                    mesh.identifications_mut().add(pi1, pi2, ind);
                }
            }
            "identificationtypes" => {
                for i in 1..=count(is)? as i32 {
                    // ID_TYPE is an unsigned char upstream
                    let t = is.int()? as u8;
                    mesh.identifications_mut().set_type(i, IdType(t));
                }
            }
            "identificationnames" => {
                for i in 1..=count(is)? as i32 {
                    let name = is.word().ok_or_else(|| is.error("expected an identification name"))?;
                    mesh.identifications_mut().set_name(i, name);
                }
            }
            "materials" => {
                for _ in 0..count(is)? {
                    let (nr, mat) = read_number_and_name(is)?;
                    if nr < 1 {
                        return Err(is.error(format!("illegal domain number {nr}")));
                    }
                    mesh.set_material(nr, mat);
                }
            }
            "bcnames" => {
                let n = count(is)?;
                let mut names = vec![DEFAULT_NAME.to_owned(); n];
                for _ in 0..n {
                    let (nr, name) = read_number_and_name(is)?;
                    if nr >= 1 && nr as usize <= n {
                        names[(nr - 1) as usize] = name.to_owned();
                    }
                }
                match mesh.dimension() {
                    3 => {
                        // the file keys names by bc number; only face
                        // descriptors with elements get them, like upstream
                        let fdis: Vec<FaceRegionIndex> = mesh.surface_elements().iter().map(|el| el.index()).collect();
                        for fdi in fdis {
                            if let Some(fd) = mesh.face_descriptor_mut(fdi) {
                                let bcp = fd.bcproperty();
                                let name = if bcp >= 1 && bcp as usize <= n {
                                    &names[(bcp - 1) as usize]
                                } else {
                                    DEFAULT_NAME
                                };
                                fd.name.set(Some(name.to_owned()));
                            }
                        }
                    }
                    2 => bcnames2d = names,
                    _ => {
                        for (i, name) in names.iter().enumerate() {
                            mesh.set_bc_name(i as i32, name);
                        }
                    }
                }
            }
            "cd2names" => {
                for _ in 0..count(is)? {
                    let (nr, name) = read_number_and_name(is)?;
                    if nr < 1 && mesh.dimension() >= 2 {
                        return Err(is.error(format!("illegal cd2 number {nr}")));
                    }
                    mesh.set_cd2_name_compat(nr, name);
                }
                if mesh.dimension() < 2 {
                    return Err(is.error("co dim 2 elements not implemented for dimension < 2"));
                }
            }
            "edgedescriptors" => {
                let n = count(is)?;
                mesh.edge_descriptors_mut().resize(n, Default::default());
                for ii in 0..n {
                    let (ednr, s0, s1) = (is.int()?, is.int()?, is.int()?);
                    let (sl, sr) = (is.double()?, is.double()?);
                    let tlo = is.int()?;
                    // new format: domin domout name [legacy rest]; old: name
                    let (domains, name) = match is.try_int() {
                        Some(di) => {
                            let dout = is.int()?;
                            let name = is.word().unwrap_or("");
                            let _rest = is.line();
                            (Some((di, dout)), name)
                        }
                        None => (None, is.word().unwrap_or("")),
                    };
                    let ed = &mut mesh.edge_descriptors_mut()[ii];
                    ed.set_edgenr(ednr);
                    ed.set_surfnr(0, s0);
                    ed.set_surfnr(1, s1);
                    ed.set_sing_edge_left(sl);
                    ed.set_sing_edge_right(sr);
                    ed.set_tlosurface(tlo);
                    if let Some((di, dout)) = domains {
                        ed.set_domain_in(di);
                        ed.set_domain_out(dout);
                    }
                    ed.name.set(Some(name.to_owned()));
                }
            }
            "cd3names" => {
                let n = count(is)?;
                mesh.set_ncd3_names(n);
                for _ in 0..n {
                    let (nr, name) = read_number_and_name(is)?;
                    let r = usize::try_from(nr - 1).ok().and_then(|i| mesh.vertex_regions_mut().get_mut(i));
                    let r = r.ok_or_else(|| is.error(format!("cd3 number {nr} out of range")))?;
                    r.name.set(Some(name.to_owned()));
                }
                if mesh.dimension() < 3 {
                    return Err(is.error("co dim 3 elements not implemented for dimension < 3"));
                }
            }
            "singular_points" => {
                for _ in 0..count(is)? {
                    let pi = pindex(is)?;
                    let s = is.double()?;
                    let p = mesh.point_mut(pi).ok_or_else(|| is.error(format!("no point {}", pi.nr1())))?;
                    p.set_singularity(s);
                }
            }
            "singular_edge_left" | "singular_edge_right" => {
                for _ in 0..count(is)? {
                    let si = SegmentIndex::from_nr0(is.int()?);
                    let s = is.double()?;
                    let seg = *mesh.segment(si).ok_or_else(|| is.error(format!("no segment {}", si.nr0())))?;
                    if let Some(ed) = mesh.edge_descriptor_mut(seg.index()) {
                        if tok == "singular_edge_left" {
                            ed.set_sing_edge_left(s);
                        } else {
                            ed.set_sing_edge_right(s);
                        }
                    }
                }
            }
            "singular_face_inside" | "singular_face_outside" => {
                for _ in 0..count(is)? {
                    let sei = SurfaceElementIndex::from_nr0(is.int()?);
                    let s = is.double()?;
                    let fdi = mesh.surface_element(sei).map(|el| el.index());
                    let fd = fdi.and_then(|i| mesh.face_descriptor_mut(i));
                    let fd =
                        fd.ok_or_else(|| is.error(format!("no face descriptor for surface element {}", sei.nr0())))?;
                    if tok == "singular_face_inside" {
                        fd.set_domain_in_singular(s);
                    } else {
                        fd.set_domain_out_singular(s);
                    }
                }
            }
            "face_colours" => {
                let nfd = mesh.nfd();
                // with a different count the entries are skipped as unknown tokens
                if count(is)? == nfd {
                    for i in 0..nfd {
                        let surfnr = is.int()? - 1;
                        let c = Vector([is.double()?, is.double()?, is.double()?, 1.0]);
                        set_face_colour(&mut mesh, has_facedescriptors, i, surfnr, |_| c);
                    }
                }
            }
            "face_transparencies" => {
                let nfd = mesh.nfd();
                if count(is)? == nfd {
                    for i in 0..nfd {
                        let surfnr = is.int()? - 1;
                        let transp = is.double()?;
                        set_face_colour(&mut mesh, has_facedescriptors, i, surfnr, |mut c| {
                            c[3] = transp;
                            c
                        });
                    }
                }
            }
            "topology_edges" => {
                let n = count(is)?;
                topo_edges = Vec::with_capacity(n);
                for _ in 0..n {
                    topo_edges.push([pindex(is)?, pindex(is)?]);
                }
            }
            "topology_faces" => {
                let n = count(is)?;
                let mut faces = Vec::with_capacity(n);
                for _ in 0..n {
                    let mut f = [PointIndex::INVALID; 4];
                    for v in &mut f {
                        let nr = is.int()?;
                        if nr > 0 {
                            *v = PointIndex::from_nr1(nr);
                        }
                    }
                    faces.push(f);
                }
                mesh.topology_numbering = TopologyNumbering { edges: std::mem::take(&mut topo_edges), faces };
            }
            "curvedelements" => {
                let mut c = crate::curved::CurvedElements::new();
                let ints = |is: &mut Istream| -> Result<Vec<i32>, ParseError> {
                    let n = is.int()?;
                    (0..n).map(|_| is.int()).collect()
                };
                c.edgeorder = ints(is)?;
                c.faceorder = ints(is)?;
                c.edgecoeffsindex = ints(is)?;
                c.facecoeffsindex = ints(is)?;
                let vecs = |is: &mut Istream| -> Result<Vec<netgen_gprim::Vec3>, ParseError> {
                    let n = is.int()?;
                    (0..n).map(|_| Ok(netgen_gprim::Vec3::new(is.double()?, is.double()?, is.double()?))).collect()
                };
                c.edgecoeffs = vecs(is)?;
                c.facecoeffs = vecs(is)?;
                let n = is.int()?;
                c.edgeweight = (0..n).map(|_| is.double()).collect::<Result<_, _>>()?;
                c.order = is.int()?;
                let flag = |is: &mut Istream| is.word().is_some_and(|w| w == "t");
                c.rational = flag(is);
                c.ishighorder = flag(is);
                mesh.curved = c;
                have_curved = true;
            }
            "endmesh" => break,
            _ => {}
        }
    }

    mesh.calc_surfaces_of_node();
    mesh.update_topology();
    if have_curved {
        mesh.update_curved_flags();
    }

    if mesh.edge_descriptors().is_empty() {
        mesh.reconstruct_edge_descriptors(Some(&seg_surfnrs), Some(&seg_edgenrs));
    } else if !seg_edgenrs.is_empty() {
        match_legacy_segments(&mut mesh, &seg_surfnrs, &seg_edgenrs, &seg_sis);
    }

    for (i, name) in bcnames2d.iter().enumerate() {
        mesh.set_bc_name(i as i32, name);
    }

    mesh.rebuild_fd_indices();
    Ok(mesh)
}

/// Colour updates of `face_colours` / `face_transparencies`: by position if
/// the file has face descriptors, else on all face descriptors of the
/// surface (only for `surfnr > 0`).
fn set_face_colour(
    mesh: &mut Mesh,
    has_facedescriptors: bool,
    i: usize,
    surfnr: i32,
    f: impl Fn(Vector<4>) -> Vector<4>,
) {
    if has_facedescriptors {
        let fd = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(i)).unwrap_or_else(|| unreachable!());
        fd.set_surfcolour(f(fd.surfcolour()));
    } else if surfnr > 0 {
        for k in 0..mesh.nfd() {
            let fd = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(k)).unwrap_or_else(|| unreachable!());
            if fd.surfnr() == surfnr {
                fd.set_surfcolour(f(fd.surfcolour()));
            }
        }
    }
}

/// `edgesegmentsgi2` files with edge descriptors: matches each segment to a
/// descriptor by edge number and surfaces.
fn match_legacy_segments(mesh: &mut Mesh, seg_surfnrs: &[(i32, i32)], seg_edgenrs: &[i32], seg_sis: &[i32]) {
    for segi in 0..mesh.segments().len() {
        let seg_edgenr = seg_edgenrs.get(segi).copied().unwrap_or(-1);
        let (snr1, snr2) = seg_surfnrs.get(segi).copied().unwrap_or((-1, -1));
        let mut best: Option<usize> = None;
        let mut best_no_fdi: Option<usize> = None;
        for (j, ed) in mesh.edge_descriptors().iter().enumerate() {
            if ed.edgenr() == seg_edgenr {
                if ed.surfnr(0) == snr1 && ed.surfnr(1) == snr2 {
                    let seg_si = seg_sis.get(segi).copied().unwrap_or(-1);
                    if ed.index().is_valid() && ed.index().nr1() == seg_si {
                        best = Some(j);
                        break;
                    }
                    if best_no_fdi.is_none() {
                        best_no_fdi = Some(j);
                    }
                }
                if best.is_none() && best_no_fdi.is_none() {
                    best_no_fdi = Some(j);
                }
            }
        }
        if let Some(j) = best.or(best_no_fdi) {
            let seg = mesh.segment_mut(SegmentIndex::from_usize(segi)).unwrap_or_else(|| unreachable!());
            seg.set_index(EdgeRegionIndex::from_usize(j));
        }
    }
}

impl Mesh {
    /// Merges a `.vol` file into this mesh (`Mesh::Merge(filename,
    /// surfindex_offset)`): its points, elements and descriptors are
    /// appended, surface numbers shifted past this mesh's (at least to
    /// `surfindex_offset`), domains past this mesh's domains.
    ///
    /// # Errors
    ///
    /// If the file cannot be read.
    pub fn merge_vol(&mut self, path: impl AsRef<Path>, surfindex_offset: i32) -> Result<(), VolError> {
        // upstream reads any file as plain text
        merge(self, &std::fs::read_to_string(path.as_ref())?, surfindex_offset);
        Ok(())
    }
}

/// `Mesh::Merge(istream&, surfindex_offset)`. Like upstream, reading stops
/// at the first malformed number, keeping what was read.
pub fn merge(mesh: &mut Mesh, text: &str, surfindex_offset: i32) {
    use crate::region::EdgeRegion;
    let is = &mut Istream::new(text);
    let first_new_seg = mesh.segments().len();
    // per-segment data of the merged segments, aligned with the segments
    let mut seg_surfnrs: Vec<(i32, i32)> = vec![(-1, -1); first_new_seg];
    let mut seg_edgenrs: Vec<i32> = vec![-1; first_new_seg];
    let mut seg_sis: Vec<i32> = vec![-1; first_new_seg];

    let oldnp = mesh.points().len() as i32;
    let oldne = mesh.segments().len() as i32;
    let oldnd = mesh.n_domains();
    let oldned = mesh.edge_descriptors().len() as i32;
    let mut has_gi2 = false;

    let mut max_surfnr = mesh.face_descriptors().iter().map(|fd| fd.surfnr()).fold(0, i32::max);
    max_surfnr += 1;
    max_surfnr = max_surfnr.max(surfindex_offset);
    let pshift =
        |is: &mut Istream<'_>| -> Result<PointIndex, ParseError> { Ok(PointIndex::from_nr1(is.int()? + oldnp)) };

    let mut section = |mesh: &mut Mesh, tok: &str, is: &mut Istream<'_>| -> Result<bool, ParseError> {
        match tok {
            "surfaceelementsgi" | "surfaceelements" => {
                let n = is.int()?;
                for _ in 0..n {
                    let (mut surfnr, bcp, mut domin, mut domout) = (is.int()?, is.int()?, is.int()?, is.int()?);
                    surfnr -= 1;
                    if domin > 0 {
                        domin += oldnd;
                    }
                    if domout > 0 {
                        domout += oldnd;
                    }
                    surfnr += max_surfnr;
                    // the last matching face descriptor
                    let found = mesh.face_descriptors().iter().rposition(|fd| {
                        fd.surfnr() == surfnr
                            && fd.bcproperty() == bcp
                            && fd.domain_in() == domin
                            && fd.domain_out() == domout
                    });
                    let faceind = match found {
                        Some(k) => FaceRegionIndex::from_usize(k),
                        None => {
                            let mut fd = FaceRegion::new(surfnr, domin, domout, 0);
                            fd.set_bcproperty(if mesh.dimension() == 2 { bcp + 1 } else { bcp });
                            mesh.add_face_descriptor(fd)
                        }
                    };
                    let mut nep = is.int()?;
                    if nep == 0 {
                        nep = 3;
                    }
                    let nep = usize::try_from(nep).map_err(|_| is.error("negative count"))?;
                    let mut tri = Element2d::from_np(nep).map_err(|e| is.error(e.to_string()))?;
                    tri.set_index(faceind);
                    for j in 0..nep {
                        tri[j] = pshift(is)?;
                    }
                    if tok == "surfaceelementsgi" {
                        for j in 0..nep {
                            is.int()?;
                            tri.geominfo_mut()[j].trignum = -1;
                        }
                    }
                    mesh.add_surface_element(tri);
                }
            }
            "edgesegments" | "edgesegmentsgi" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut seg = Segment::default();
                    let si = is.int()?;
                    is.int()?;
                    seg[0] = pshift(is)?;
                    seg[1] = pshift(is)?;
                    if tok == "edgesegmentsgi" {
                        seg.geominfo_mut(0).trignum = is.int()?;
                        seg.geominfo_mut(1).trignum = is.int()?;
                    }
                    seg.set_index(EdgeRegionIndex::from_nr1(si));
                    mesh.add_segment(seg);
                }
            }
            "edgesegmentsgi2" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut seg = Segment::default();
                    let si = is.int()?;
                    is.int()?;
                    seg[0] = pshift(is)?;
                    seg[1] = pshift(is)?;
                    seg.geominfo_mut(0).trignum = is.int()?;
                    seg.geominfo_mut(1).trignum = is.int()?;
                    let (mut s1, mut s2, edgenr) = (is.int()? - 1, is.int()? - 1, is.int()?);
                    seg.epgeominfo_mut(0).dist = is.double()?;
                    is.int()?;
                    seg.epgeominfo_mut(1).dist = is.double()?;
                    seg.set_index(EdgeRegionIndex::from_nr1(si));
                    if s1 >= 0 {
                        s1 += max_surfnr;
                    }
                    if s2 >= 0 {
                        s2 += max_surfnr;
                    }
                    seg_edgenrs.push(edgenr + oldne);
                    seg_surfnrs.push((s1, s2));
                    seg_sis.push(si);
                    mesh.add_segment(seg);
                    has_gi2 = true;
                }
            }
            "edgesegmentsgi3" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut seg = Segment::default();
                    seg[0] = pshift(is)?;
                    seg[1] = pshift(is)?;
                    seg.geominfo_mut(0).trignum = is.int()?;
                    seg.geominfo_mut(1).trignum = is.int()?;
                    seg.epgeominfo_mut(0).dist = is.double()?;
                    seg.epgeominfo_mut(1).dist = is.double()?;
                    // the merged file's edge descriptors are appended below
                    seg.set_index(EdgeRegionIndex::from_nr1(is.int()? + 1 + oldned));
                    mesh.add_segment(seg);
                }
            }
            "edgedescriptors" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut ed = EdgeRegion::default();
                    let (mut ednr, mut s0, mut s1) = (is.int()?, is.int()?, is.int()?);
                    let (sl, sr) = (is.double()?, is.double()?);
                    let tlo = is.int()?;
                    if ednr >= 0 {
                        ednr += oldne;
                    }
                    if s0 >= 0 {
                        s0 += max_surfnr;
                    }
                    if s1 >= 0 {
                        s1 += max_surfnr;
                    }
                    ed.set_edgenr(ednr);
                    ed.set_surfnr(0, s0);
                    ed.set_surfnr(1, s1);
                    ed.set_sing_edge_left(sl);
                    ed.set_sing_edge_right(sr);
                    ed.set_tlosurface(tlo);
                    let name = match is.try_int() {
                        Some(di) => {
                            let dout = is.int()?;
                            let name = is.word().unwrap_or("");
                            ed.set_domain_in(if di > 0 { di + oldnd } else { di });
                            ed.set_domain_out(if dout > 0 { dout + oldnd } else { dout });
                            let _rest = is.line();
                            name
                        }
                        None => is.word().unwrap_or(""),
                    };
                    ed.name.set(Some(name.to_owned()));
                    mesh.edge_descriptors_mut().push(ed);
                }
            }
            "volumeelements" => {
                let n = is.int()?;
                for _ in 0..n {
                    let mut el = Element::new(ElementType::Tet).unwrap_or_else(|_| unreachable!());
                    let mut hi = is.int()?;
                    if hi == 0 {
                        hi = 1;
                    }
                    el.set_index(VolumeRegionIndex::from_nr1(hi + oldnd));
                    let nep = usize::try_from(is.int()?).map_err(|_| is.error("negative count"))?;
                    el.set_np(nep).map_err(|e| is.error(e.to_string()))?;
                    for j in 0..nep {
                        el[j] = pshift(is)?;
                    }
                    mesh.add_volume_element(el);
                }
            }
            "points" => {
                let n = is.int()?;
                for _ in 0..n {
                    let p = Point3::new(is.double()?, is.double()?, is.double()?);
                    mesh.add_point(p);
                }
            }
            "endmesh" => return Ok(true),
            "materials" => {
                let n = is.int()?;
                for _ in 0..n {
                    let nr = is.int()?;
                    let mat = is.word().unwrap_or("");
                    mesh.set_material(nr + oldnd, mat);
                }
            }
            _ => {}
        }
        Ok(false)
    };
    while let Some(tok) = is.word() {
        match section(mesh, tok, is) {
            Ok(false) => {}
            Ok(true) | Err(_) => break,
        }
    }

    mesh.calc_surfaces_of_node();
    mesh.update_topology();
    if mesh.edge_descriptors().is_empty() {
        mesh.reconstruct_edge_descriptors(Some(&seg_surfnrs), Some(&seg_edgenrs));
    } else if has_gi2 {
        let (s, e, i) = (&seg_surfnrs[first_new_seg..], &seg_edgenrs[first_new_seg..], &seg_sis[first_new_seg..]);
        match_new_segments(mesh, first_new_seg, s, e, i);
    }
    mesh.rebuild_fd_indices();
}

/// Matches the merged `edgesegmentsgi2` segments from `first` on to edge
/// descriptors, like [`match_legacy_segments`].
fn match_new_segments(mesh: &mut Mesh, first: usize, seg_surfnrs: &[(i32, i32)], seg_edgenrs: &[i32], seg_sis: &[i32]) {
    for segi in first..mesh.segments().len() {
        let k = segi - first;
        let seg_edgenr = seg_edgenrs.get(k).copied().unwrap_or(-1);
        let (snr1, snr2) = seg_surfnrs.get(k).copied().unwrap_or((-1, -1));
        let mut best: Option<usize> = None;
        let mut best_no_fdi: Option<usize> = None;
        for (j, ed) in mesh.edge_descriptors().iter().enumerate() {
            if ed.edgenr() == seg_edgenr {
                if ed.surfnr(0) == snr1 && ed.surfnr(1) == snr2 {
                    let seg_si = seg_sis.get(k).copied().unwrap_or(-1);
                    if ed.index().is_valid() && ed.index().nr1() == seg_si {
                        best = Some(j);
                        break;
                    }
                    if best_no_fdi.is_none() {
                        best_no_fdi = Some(j);
                    }
                }
                if best.is_none() && best_no_fdi.is_none() {
                    best_no_fdi = Some(j);
                }
            }
        }
        if let Some(j) = best.or(best_no_fdi) {
            let seg = mesh.segment_mut(SegmentIndex::from_usize(segi)).unwrap_or_else(|| unreachable!());
            seg.set_index(EdgeRegionIndex::from_usize(j));
        }
    }
}
