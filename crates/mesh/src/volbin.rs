//! netgen's binary mesh archives (`.vol.bin`): `Mesh::Save` / `Mesh::Load`
//! with a `.vol.bin` name run `Mesh::DoArchive` (`meshclass.cpp`) through
//! ngcore's `BinaryOutArchive` / `BinaryInArchive` (`core/archive.hpp`).
//!
//! # The format
//!
//! A binary archive is the raw little-endian sequence of what `DoArchive`
//! visits: `int` 4 bytes, `size_t` 8, `double` 8, `short` 2, `bool` and
//! `unsigned char` 1; a string is its `int` length and its bytes; an
//! `Array` its `size_t` size and its entries; an `optional` a `bool` and the
//! value if set; a pointer `-2` for null, or `-1` and the object for a new
//! one, or the number of an earlier one. Point and region numbers are
//! 1-based. In order:
//!
//! 1. the dimension; the points (coordinates, layer, singularity, type);
//!    the surface and the volume elements (count, the array's point slot
//!    width, then per element a packed header and its points); the
//!    segments (in the layout of netgen's old `Segment`: points, the edge
//!    descriptor in the old `si` slot, the other fields `-1`/`0` and a
//!    null name pointer); the point elements;
//! 2. the face descriptors with their names; the region names of the
//!    volumes and vertices;
//! 3. the cached vertex count, the identifications (largest number, the two
//!    `ClosedHashTable`s as raw slot arrays, the pairs per number as a raw
//!    `TABLE`, the types and names), the MPI partitions, the geometry
//!    (`shared_ptr<NetgenGeometry>`), the curved elements, the edge
//!    descriptors and the topology numbering unless it is canonical.
//!
//! There is no header. Which fields are there depends on the netgen
//! version that reads or writes the archive (`GetLibraryVersion`, compared
//! as [`Version`]s), and the topology on the archive format version
//! (`HasFormat(1)`). Both are a parameter here, [`ArchiveFormat`]; reading
//! and writing implement every version branch of `DoArchive`:
//!
//! | netgen version | |
//! |---|---|
//! | `>= v6.2.2103-1` | the partitions |
//! | `>= v6.2.2404-23` | the point elements |
//! | `> v6.2.2404-66` | the identification names |
//! | `< v6.2.2406-89`, reading | the identifications as old `INDEX_2`/`INDEX_3` hash tables |
//! | `< v6.2.2602-10`, reading | the segment's edge descriptor from the old `edgenr` slot |
//! | `>= v6.2.2604-1` | the edge descriptors (else rebuilt from the segments) |
//! | `>= v6.2.2607-105` | region names as `optional`s per dimension (else the old name arrays of materials, bc names, cd2 and cd3 names) |
//! | `< v6.2.2607-128` / `v6.2.2607-149`, reading | volume / surface elements without the width |
//!
//! Like upstream, the writer writes the current layout of identifications,
//! segments and element arrays whatever the version, so an archive written
//! as a version before `v6.2.2607-149` cannot be read back as that version
//! (neither by upstream nor here). The C++ golden build reports `v6.2.0`
//! (its build found no git tag) and crashes reading its own archives; the
//! default here is therefore [`ArchiveFormat::LATEST`], the last layout
//! change, and [`ArchiveFormat::GOLDEN_BUILD`] is what that build writes.
//!
//! # Differences
//!
//! - Byte-identical output to upstream is impossible: the hash tables'
//!   value arrays are written whole, and upstream's unused slots hold
//!   uninitialized memory. These slots are written as `0` here; reading
//!   ignores them. Everything else is byte-identical (`tests/volbin.rs`
//!   checks it against archives of the C++ build, made with zeroed memory).
//! - Geometries are not supported: a mesh is written with a null geometry,
//!   and reading an archive that holds one (CSG, OCC, STL, 2D spline: a
//!   registered class archived through its own `DoArchive`) is an error.
//!   The Rust mesh does not own a geometry, and upstream's plain
//!   `NetgenGeometry` (what a mesh loaded from a `.vol` file reports) is not
//!   archivable either; a mesh loaded from a `.vol` file has no geometry.
//! - The MPI partitions are read and dropped (they describe a distribution
//!   that the Rust port does not do), and written empty. The cached vertex
//!   count is written as computed now (upstream's is that of the last
//!   topology update, which loading and meshing do) and ignored when
//!   reading: the Rust mesh computes it when needed.
//! - The `geomtype` of the mesh is not archived; a mesh read from an
//!   archive has none, like upstream's.
//! - Writing as a version before `v6.2.2607-105` leaves the mesh unchanged;
//!   upstream's compatibility code for the old name arrays runs on output
//!   too and resets the names of its mesh (volume names, vertex names, and
//!   in 2D the face descriptor names), without changing the archive.
//! - Malformed input is an error (with the offset), where upstream throws
//!   on truncation but otherwise runs into undefined behaviour. The point
//!   numbers of elements, the face descriptors of surface elements and the
//!   element types are checked.
//! - The point index base of the C++ build matters in one place: the pairs
//!   per identification number are archived as raw bytes holding the
//!   1-based number plus `NETGEN_POINTINDEX_BASE` (see
//!   [`ArchiveFormat::pointindex_base`]).

use std::cmp::Ordering;
use std::fmt;
use std::str::FromStr;

use netgen_gprim::{Point3, Vec3, Vector};

use crate::element::{
    Element, Element0d, Element2d, ElementType, MeshPoint, PointType, Segment, ELEMENT2D_MAXPOINTS, ELEMENT_MAXPOINTS,
};
use crate::hashtable::ClosedHashTable;
use crate::identifications::{IdType, Identifications};
use crate::index::{EdgeRegionIndex, FaceRegionIndex, PointIndex, VertexRegionIndex, VolumeRegionIndex};
use crate::mesh::{Mesh, TopologyNumbering};
use crate::region::{EdgeRegion, FaceRegion, DEFAULT_NAME};

/// A library version as ngcore compares them (`VersionInfo`):
/// `v<major>.<minor>.<release>-<patch>-<hash>`, compared by the four
/// numbers; the hash is ignored.
#[derive(Clone, Debug, Default)]
pub struct Version {
    /// Major version.
    pub major: u64,
    /// Minor version.
    pub minor: u64,
    /// Release: year and month for netgen, e.g. `2607`.
    pub release: u64,
    /// Commits since the release.
    pub patch: u64,
    /// The git hash, if any.
    pub hash: String,
}

impl Version {
    /// The version `v<major>.<minor>.<release>-<patch>`.
    pub const fn new(major: u64, minor: u64, release: u64, patch: u64) -> Self {
        Self { major, minor, release, patch, hash: String::new() }
    }

    fn key(&self) -> (u64, u64, u64, u64) {
        (self.major, self.minor, self.release, self.patch)
    }
}

impl PartialEq for Version {
    fn eq(&self, other: &Self) -> bool {
        self.key() == other.key()
    }
}

impl Eq for Version {}

impl PartialOrd for Version {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Version {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key().cmp(&other.key())
    }
}

impl fmt::Display for Version {
    /// Like `VersionInfo::to_string`: trailing zero parts are left out.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "v{}", self.major)?;
        let hash = !self.hash.is_empty();
        if self.minor != 0 || self.release != 0 || self.patch != 0 || hash {
            write!(f, ".{}", self.minor)?;
            if self.release != 0 || self.patch != 0 || hash {
                write!(f, ".{}", self.release)?;
                if self.patch != 0 || hash {
                    write!(f, "-{}", self.patch)?;
                    if hash {
                        write!(f, "-{}", self.hash)?;
                    }
                }
            }
        }
        Ok(())
    }
}

/// A version string that does not parse.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VersionError(pub String);

impl fmt::Display for VersionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "invalid version {:?}", self.0)
    }
}

impl std::error::Error for VersionError {}

impl FromStr for Version {
    type Err = VersionError;

    /// Parses like `VersionInfo(string)`: an optional `v`, then major,
    /// minor and release separated by `.`, then patch and hash separated
    /// by `-`; missing parts are 0. (Upstream's `stoi` also accepts trailing
    /// garbage in a number; that is an error here.)
    fn from_str(s: &str) -> std::result::Result<Self, VersionError> {
        let err = || VersionError(s.to_owned());
        let num = |t: &str| t.parse::<u64>().map_err(|_| err());
        let rest = s.strip_prefix('v').unwrap_or(s);
        let mut v = Version::default();
        let (major, rest) = rest.split_once('.').map_or((rest, None), |(a, b)| (a, Some(b)));
        v.major = num(major)?;
        let Some(rest) = rest.filter(|r| !r.is_empty()) else { return Ok(v) };
        let (minor, rest) = rest.split_once('.').map_or((rest, None), |(a, b)| (a, Some(b)));
        v.minor = num(minor)?;
        let Some(rest) = rest.filter(|r| !r.is_empty()) else { return Ok(v) };
        let (release, rest) = rest.split_once('-').map_or((rest, None), |(a, b)| (a, Some(b)));
        v.release = num(release)?;
        let Some(rest) = rest.filter(|r| !r.is_empty()) else { return Ok(v) };
        let (patch, rest) = rest.split_once('-').map_or((rest, None), |(a, b)| (a, Some(b)));
        v.patch = num(patch)?;
        v.hash = rest.unwrap_or_default().to_owned();
        Ok(v)
    }
}

/// The netgen build whose archives to read or write: the versions that
/// `DoArchive` branches on, and the point index base.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ArchiveFormat {
    /// `GetVersion("netgen")`: the version of the netgen library.
    pub netgen: Version,
    /// `GetVersion("netgen_archive")`: the archive format version
    /// (`NETGEN_ARCHIVE_VERSION`); from 1 on, the topology numbering is
    /// archived.
    pub netgen_archive: Version,
    /// `NETGEN_POINTINDEX_BASE` of the build (1 by default, 0 is
    /// experimental). The pairs per identification number are archived as
    /// raw point indices converted to "1-based numbers" by
    /// `FromNr0(p.Nr1())`, which is the 1-based number plus this base.
    /// Netgen releases from before the base option store the plain 1-based
    /// number: use 0 for them.
    pub pointindex_base: i32,
}

impl ArchiveFormat {
    /// netgen `v6.2.2607-149`, archive format 1, point index base 1: the
    /// current layout (the last change was the surface element width).
    pub const LATEST: Self =
        Self { netgen: Version::new(6, 2, 2607, 149), netgen_archive: Version::new(1, 0, 0, 0), pointindex_base: 1 };

    /// What the C++ golden build reports, netgen `v6.2.0`, archive format
    /// 1, point index base 1. It takes the oldest branches; see the
    /// [module docs](self).
    pub const GOLDEN_BUILD: Self =
        Self { netgen: Version::new(6, 2, 0, 0), netgen_archive: Version::new(1, 0, 0, 0), pointindex_base: 1 };

    fn at_least(&self, major: u64, minor: u64, release: u64, patch: u64) -> bool {
        self.netgen >= Version::new(major, minor, release, patch)
    }

    fn has_partitions(&self) -> bool {
        self.at_least(6, 2, 2103, 1)
    }
    fn has_pointelements(&self) -> bool {
        self.at_least(6, 2, 2404, 23)
    }
    fn has_ident_names(&self) -> bool {
        self.netgen > Version::new(6, 2, 2404, 66)
    }
    fn has_ident_closed_hashtables(&self) -> bool {
        self.at_least(6, 2, 2406, 89)
    }
    fn has_segment_index_slot(&self) -> bool {
        self.at_least(6, 2, 2602, 10)
    }
    fn has_edge_descriptors(&self) -> bool {
        self.at_least(6, 2, 2604, 1)
    }
    fn has_names_in_descriptors(&self) -> bool {
        self.at_least(6, 2, 2607, 105)
    }
    fn has_volume_width(&self) -> bool {
        self.at_least(6, 2, 2607, 128)
    }
    fn has_surface_width(&self) -> bool {
        self.at_least(6, 2, 2607, 149)
    }
    fn has_topology(&self) -> bool {
        self.netgen_archive >= Version::new(1, 0, 0, 0)
    }
}

impl Default for ArchiveFormat {
    /// [`ArchiveFormat::LATEST`].
    fn default() -> Self {
        Self::LATEST
    }
}

/// Error reading a binary mesh archive.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VolBinError {
    /// The archive ends early, or a count is larger than the rest of it.
    Truncated {
        /// Byte offset of the read that failed.
        offset: usize,
    },
    /// The archive is malformed (or of another version).
    Malformed {
        /// Byte offset of the malformed data.
        offset: usize,
        /// What is wrong.
        what: String,
    },
    /// The archive contains a geometry, which is not supported.
    Geometry(String),
}

impl fmt::Display for VolBinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Truncated { offset } => {
                write!(f, "mesh archive truncated at byte {offset} (or written by another netgen version)")
            }
            Self::Malformed { offset, what } => write!(f, "malformed mesh archive at byte {offset}: {what}"),
            Self::Geometry(what) => write!(f, "mesh archive with a geometry ({what}): geometries are not supported"),
        }
    }
}

impl std::error::Error for VolBinError {}

type Result<T> = std::result::Result<T, VolBinError>;

// ---------------------------------------------------------------- reading

struct In<'a> {
    data: &'a [u8],
    pos: usize,
    /// the strings behind the archived `string*` pointers, by pointer number
    strings: Vec<Option<String>>,
}

impl<'a> In<'a> {
    fn malformed(&self, offset: usize, what: impl Into<String>) -> VolBinError {
        VolBinError::Malformed { offset, what: what.into() }
    }

    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self.pos.checked_add(n).filter(|&e| e <= self.data.len());
        let end = end.ok_or(VolBinError::Truncated { offset: self.pos })?;
        let s = &self.data[self.pos..end];
        self.pos = end;
        Ok(s)
    }

    fn bytes<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut b = [0; N];
        b.copy_from_slice(self.take(N)?);
        Ok(b)
    }

    fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.bytes()?))
    }
    fn i16(&mut self) -> Result<i16> {
        Ok(i16::from_le_bytes(self.bytes()?))
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.bytes::<1>()?[0])
    }
    fn bool(&mut self) -> Result<bool> {
        Ok(self.u8()? != 0)
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.bytes()?))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.bytes()?))
    }

    /// A `size_t` count of entries of at least `elsize` bytes each, checked
    /// against the rest of the archive.
    fn count(&mut self, elsize: usize) -> Result<usize> {
        let offset = self.pos;
        let n = self.u64()?;
        let left = (self.data.len() - self.pos) / elsize.max(1);
        usize::try_from(n).ok().filter(|&n| n <= left).ok_or(VolBinError::Truncated { offset })
    }

    fn string(&mut self) -> Result<String> {
        let offset = self.pos;
        let len = self.i32()?;
        let len = usize::try_from(len).map_err(|_| self.malformed(offset, format!("string of length {len}")))?;
        let bytes = self.take(len)?;
        String::from_utf8(bytes.to_vec()).map_err(|_| self.malformed(offset, "string is not UTF-8"))
    }

    /// A `string*` (`Archive::operator&(T*&)`): null, a new string, or an
    /// earlier one.
    fn string_ptr(&mut self) -> Result<Option<String>> {
        let offset = self.pos;
        match self.i32()? {
            -2 => Ok(None),
            -1 => {
                let s = self.string()?;
                self.strings.push(Some(s.clone()));
                Ok(Some(s))
            }
            nr if nr >= 0 => {
                let _downcasted = self.bool()?;
                let _name = self.string()?;
                let s = self
                    .strings
                    .get(nr as usize)
                    .ok_or_else(|| self.malformed(offset, format!("pointer number {nr}")))?;
                Ok(s.clone())
            }
            nr => Err(self.malformed(offset, format!("string pointer tag {nr}"))),
        }
    }

    fn i32_array(&mut self) -> Result<Vec<i32>> {
        let n = self.count(4)?;
        (0..n).map(|_| self.i32()).collect()
    }

    fn f64_array(&mut self) -> Result<Vec<f64>> {
        let n = self.count(8)?;
        (0..n).map(|_| self.f64()).collect()
    }

    fn vec3_array(&mut self) -> Result<Vec<Vec3>> {
        let n = self.count(24)?;
        (0..n).map(|_| Ok(Vector([self.f64()?, self.f64()?, self.f64()?]))).collect()
    }

    fn opt_string_array(&mut self) -> Result<Vec<Option<String>>> {
        let n = self.count(1)?;
        (0..n).map(|_| if self.bool()? { self.string().map(Some) } else { Ok(None) }).collect()
    }

    /// An ngcore `TABLE` (`BASE_TABLE::DoArchive`) of entries of `ints`
    /// ints each: rows of raw entries.
    fn table(&mut self, ints: usize) -> Result<Vec<Vec<i32>>> {
        let rows = self.count(4)?;
        let _entries = self.u64()?;
        let mut table = Vec::with_capacity(rows);
        for _ in 0..rows {
            let offset = self.pos;
            let len = self.i32()?;
            let len = usize::try_from(len).map_err(|_| self.malformed(offset, format!("table row of size {len}")))?;
            let n = len.checked_mul(ints).ok_or(VolBinError::Truncated { offset })?;
            if n.saturating_mul(4) > self.data.len() - self.pos {
                return Err(VolBinError::Truncated { offset });
            }
            table.push((0..n).map(|_| self.i32()).collect::<Result<_>>()?);
        }
        Ok(table)
    }

    fn pindex(&mut self) -> Result<PointIndex> {
        Ok(PointIndex::from_nr1(self.i32()?))
    }

    fn element_type(&mut self, dim: usize) -> Result<ElementType> {
        let offset = self.pos;
        let typ = self.i16()?;
        u8::try_from(typ)
            .ok()
            .and_then(ElementType::from_u8)
            .filter(|t| t.dim() == dim)
            .ok_or_else(|| self.malformed(offset, format!("element type {typ} in the {dim}D elements")))
    }
}

/// Reads an archive (`Mesh::DoArchive` of a `BinaryInArchive`) as written
/// by the netgen build `format`.
///
/// # Errors
///
/// If the archive is truncated or malformed (which is what an archive of
/// another version usually looks like), or holds a geometry.
pub fn read(data: &[u8], format: &ArchiveFormat) -> Result<Mesh> {
    let r = &mut In { data, pos: 0, strings: Vec::new() };
    let mut mesh = Mesh::new();

    let dim = r.i32()?;
    mesh.set_dimension_raw(dim);

    let np = r.count(37)?;
    mesh.points.reserve(np);
    for _ in 0..np {
        let p = Point3::new(r.f64()?, r.f64()?, r.f64()?);
        let layer = r.i32()?;
        let singular = r.f64()?;
        let offset = r.pos;
        let typ = match r.u8()? {
            1 => PointType::Fixed,
            2 => PointType::Edge,
            3 => PointType::Surface,
            4 => PointType::Inner,
            t => return Err(r.malformed(offset, format!("point type {t}"))),
        };
        let mut mp = MeshPoint::new(p, layer, typ);
        mp.set_singularity(singular);
        mesh.points.push(mp);
    }
    let check_point = |r: &In, offset: usize, pi: PointIndex| -> Result<PointIndex> {
        if pi.idx().is_some_and(|i| i < np) {
            Ok(pi)
        } else {
            Err(r.malformed(offset, format!("point number {} of {np}", pi.nr1())))
        }
    };

    // surface elements: StridedElementArray::DoArchive
    let nse = if format.has_surface_width() {
        let n = r.count(23)?;
        element_width(r, ELEMENT2D_MAXPOINTS)?;
        n
    } else {
        r.count(23)?
    };
    mesh.surfelements.reserve(nse);
    for _ in 0..nse {
        let _np = r.i16()?;
        let typ = r.element_type(2)?;
        let index = r.i32()?;
        let curved = r.bool()?;
        let visible = r.bool()?;
        let deleted = r.bool()?;
        let mut el = Element2d::new(typ).map_err(|e| r.malformed(r.pos, e.to_string()))?;
        el.set_index(FaceRegionIndex::from_nr1(index));
        el.set_curved(curved);
        el.flags.visible = visible;
        el.flags.deleted = deleted;
        for k in 0..el.np() {
            let offset = r.pos;
            let pi = r.pindex()?;
            el.pnums_mut()[k] = check_point(r, offset, pi)?;
        }
        mesh.surfelements.push(el);
    }

    // volume elements
    let ne = if format.has_volume_width() {
        let n = r.count(25)?;
        element_width(r, ELEMENT_MAXPOINTS)?;
        n
    } else {
        r.count(25)?
    };
    mesh.volelements.reserve(ne);
    for _ in 0..ne {
        let _np = r.i16()?;
        let typ = r.element_type(3)?;
        let index = r.i32()?;
        let curved = r.bool()?;
        let mut el = Element::new(typ).map_err(|e| r.malformed(r.pos, e.to_string()))?;
        el.set_index(VolumeRegionIndex::from_nr1(index));
        el.set_curved(curved);
        for k in 0..el.np() {
            let offset = r.pos;
            let pi = r.pindex()?;
            el.pnums_mut()[k] = check_point(r, offset, pi)?;
        }
        mesh.volelements.push(el);
    }

    // segments: Segment::DoArchive, the old layout
    let nseg = r.count(72)?;
    mesh.segments.reserve(nseg);
    for _ in 0..nseg {
        let mut seg = Segment::default();
        for k in 0..3 {
            let offset = r.pos;
            let pi = r.pindex()?;
            seg[k] = if k == 2 && !pi.is_valid() { pi } else { check_point(r, offset, pi)? };
        }
        let edgenr = r.i32()?;
        let _singedge_left = r.f64()?;
        let _singedge_right = r.f64()?;
        let _si = r.i32()?;
        let index = r.i32()?;
        for _ in 0..5 {
            let _domin_domout_tlosurf_surfnr1_surfnr2 = r.i32()?;
        }
        let _bcname = r.string_ptr()?;
        let _epgi_edgenr = (r.i32()?, r.i32()?);
        let index = if format.has_segment_index_slot() { index } else { edgenr };
        seg.set_index(EdgeRegionIndex::from_nr1(index));
        mesh.segments.push(seg);
    }

    if format.has_pointelements() {
        let n = r.count(8)?;
        for _ in 0..n {
            let offset = r.pos;
            let pi = r.pindex()?;
            let pnum = check_point(r, offset, pi)?;
            let index = VertexRegionIndex::from_nr1(r.i32()?);
            mesh.pointelements.push(Element0d::new(pnum, index));
        }
    }

    // face descriptors: Region<2>::DoArchive
    let nfd = r.count(72)?;
    for _ in 0..nfd {
        let (surfnr, domin, domout, tlosurf, bcprop) = (r.i32()?, r.i32()?, r.i32()?, r.i32()?, r.i32()?);
        let colour = Vector([r.f64()?, r.f64()?, r.f64()?, r.f64()?]);
        let name = r.string()?;
        let (sing_in, sing_out) = (r.f64()?, r.f64()?);
        let mut fd = FaceRegion::new(surfnr, domin, domout, tlosurf);
        fd.set_bcproperty(bcprop);
        fd.set_surfcolour(colour);
        fd.name.set(Some(name));
        fd.set_domain_in_singular(sing_in);
        fd.set_domain_out_singular(sing_out);
        mesh.add_face_descriptor(fd);
    }

    let mut bcnames2d_compat = Vec::new();
    if format.has_names_in_descriptors() {
        let names3 = r.opt_string_array()?;
        set_region_names(mesh.volume_regions_mut(), names3, |r, n| r.name.set(n));
        let names0 = r.opt_string_array()?;
        set_region_names(mesh.vertex_regions_mut(), names0, |r, n| r.name.set(n));
    } else {
        // ReadRegionNamesCompat: materials, bc names, cd2 names, cd3 names
        let mut arrays: [Vec<Option<String>>; 4] = Default::default();
        for a in &mut arrays {
            let n = r.count(4)?;
            *a = (0..n).map(|_| r.string_ptr()).collect::<Result<_>>()?;
        }
        let [mats, bcnames, cd2names, cd3names] = arrays;
        if dim == 2 {
            // old 2D meshes: the material goes by bc number, the descriptor
            // carries a boundary name
            for k in 0..mesh.nfd() {
                let fd = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(k)).expect("face descriptor");
                let nr = fd.bcproperty();
                let mat = usize::try_from(nr - 1).ok().and_then(|i| mats.get(i)).cloned().flatten();
                fd.name.set(Some(mat.unwrap_or_else(|| DEFAULT_NAME.to_owned())));
            }
        } else if dim == 3 {
            // SetDomainNames
            set_region_names(mesh.volume_regions_mut(), mats, |r, n| r.name.set(n));
        } else {
            for (i, m) in mats.iter().enumerate() {
                if let Some(m) = m {
                    mesh.set_material(i as i32 + 1, m);
                }
            }
        }
        if dim == 1 {
            set_region_names(mesh.vertex_regions_mut(), bcnames, |r, n| r.name.set(n));
        } else if dim == 2 {
            bcnames2d_compat = bcnames;
        } else if dim == 3 {
            set_region_names(mesh.vertex_regions_mut(), cd3names, |r, n| r.name.set(n));
        }
        for (i, n) in cd2names.iter().enumerate() {
            if let Some(n) = n {
                mesh.set_cd2_name_compat(i as i32 + 1, n);
            }
        }
    }

    let _numvertices = r.i32()?;

    mesh.ident = read_identifications(r, format)?;

    if format.has_partitions() {
        for _ in 0..3 {
            let _partition = r.i32_array()?;
        }
    }

    read_geometry(r)?;

    let c = &mut mesh.curved;
    c.edgeorder = r.i32_array()?;
    c.faceorder = r.i32_array()?;
    c.edgecoeffsindex = r.i32_array()?;
    c.facecoeffsindex = r.i32_array()?;
    c.edgecoeffs = r.vec3_array()?;
    c.facecoeffs = r.vec3_array()?;
    c.edgeweight = r.f64_array()?;
    c.order = r.i32()?;
    c.rational = r.bool()?;
    c.ishighorder = r.bool()?;

    if format.has_edge_descriptors() {
        let n = r.count(44)?;
        for _ in 0..n {
            let (edgenr, surfnr1, surfnr2) = (r.i32()?, r.i32()?, r.i32()?);
            let name = r.string()?;
            let (left, right) = (r.f64()?, r.f64()?);
            let (tlosurf, domin, domout) = (r.i32()?, r.i32()?, r.i32()?);
            let mut ed = EdgeRegion::new(edgenr, surfnr1, surfnr2, domin, domout, tlosurf);
            ed.set_sing_edge_left(left);
            ed.set_sing_edge_right(right);
            ed.name.set(Some(name));
            mesh.add_edge_descriptor(ed);
        }
    }

    if format.has_topology() && !r.bool()? {
        let offset = r.pos;
        let (e2v, f2v) = (r.i32_array()?, r.i32_array()?);
        let point = |nr: i32| PointIndex::from_nr1(nr);
        let edges: Vec<[PointIndex; 2]> = e2v.chunks_exact(2).map(|e| [point(e[0]), point(e[1])]).collect();
        let faces: Vec<[PointIndex; 4]> = f2v
            .chunks_exact(4)
            .map(|f| {
                let mut face = [PointIndex::INVALID; 4];
                for (v, &nr) in face.iter_mut().zip(f) {
                    if nr > 0 {
                        *v = point(nr);
                    }
                }
                face
            })
            .collect();
        let in_range = |p: &PointIndex| p.idx().is_some_and(|i| i < np);
        if !edges.iter().flatten().all(in_range)
            || !faces.iter().all(|f| f[..3].iter().all(in_range) && (!f[3].is_valid() || in_range(&f[3])))
        {
            return Err(r.malformed(offset, "topology numbering with invalid points"));
        }
        mesh.topology_numbering = TopologyNumbering { edges, faces };
    }

    // the post-processing of DoArchive
    let nfd = mesh.nfd();
    if let Some(el) = mesh.surfelements.iter().find(|el| !el.index().idx().is_some_and(|i| i < nfd)) {
        let what = format!("surface element on face descriptor {} of {nfd}", el.index().nr1());
        return Err(r.malformed(r.pos, what));
    }
    mesh.rebuild_surface_element_lists();
    if mesh.edge_descriptors().is_empty() {
        mesh.reconstruct_edge_descriptors(None, None);
    }
    for (i, name) in bcnames2d_compat.iter().enumerate() {
        if let Some(name) = name {
            mesh.set_bc_name(i as i32, name);
        }
    }
    mesh.rebuild_fd_indices();
    mesh.calc_surfaces_of_node();
    mesh.update_topology();
    Ok(mesh)
}

/// The point slot width of an element array, at most `max`.
fn element_width(r: &mut In, max: usize) -> Result<()> {
    let offset = r.pos;
    let w = r.u64()?;
    if w > max as u64 {
        return Err(
            r.malformed(offset, format!("element width {w}, at most {max} (an archive of an older netgen version?)"))
        );
    }
    Ok(())
}

/// `SetRegionNames<D>`: as many regions as names, each with its name.
fn set_region_names<R: Default + Clone>(
    regions: &mut Vec<R>,
    names: Vec<Option<String>>,
    set: impl Fn(&mut R, Option<String>),
) {
    regions.resize(names.len(), R::default());
    for (r, n) in regions.iter_mut().zip(names) {
        set(r, n);
    }
}

/// `Identifications::DoArchive`.
fn read_identifications(r: &mut In, format: &ArchiveFormat) -> Result<Identifications> {
    let maxidentnr = r.i32()?;
    let (identifiedpoints, identifiedpoints_nr) = if format.has_ident_closed_hashtables() {
        let a = read_hashtable(r, 8, |r| Ok([r.pindex()?, r.pindex()?]))?;
        let b = read_hashtable(r, 12, |r| Ok(([r.pindex()?, r.pindex()?], r.i32()?)))?;
        (a, b)
    } else {
        // old INDEX_2/INDEX_3 hashtables: bag tables of keys and values,
        // 1-based points
        let offset = r.pos;
        let (hash2, cont2, hash3, cont3) = (r.table(2)?, r.table(1)?, r.table(3)?, r.table(1)?);
        let shape = |h: &Vec<Vec<i32>>, c: &Vec<Vec<i32>>, n: usize| {
            h.len() == c.len() && h.iter().zip(c).all(|(h, c)| h.len() == n * c.len())
        };
        if !shape(&hash2, &cont2, 2) || !shape(&hash3, &cont3, 3) {
            return Err(r.malformed(offset, "identification tables of different shapes"));
        }
        let pnt = PointIndex::from_nr1;
        let mut a = ClosedHashTable::new(100);
        for (h, c) in hash2.iter().zip(&cont2) {
            for (k, &v) in h.chunks_exact(2).zip(c) {
                a.set([pnt(k[0]), pnt(k[1])], v);
            }
        }
        let mut b = ClosedHashTable::new(100);
        for (h, c) in hash3.iter().zip(&cont3) {
            for (k, &v) in h.chunks_exact(3).zip(c) {
                b.set(([pnt(k[0]), pnt(k[1])], k[2]), v);
            }
        }
        (a, b)
    };
    // the pairs per number: raw point indices holding nr1 + BASE
    let base = format.pointindex_base;
    let table: Vec<Vec<[PointIndex; 2]>> = r
        .table(2)?
        .into_iter()
        .map(|row| row.chunks_exact(2).map(|p| [p[0], p[1]].map(|raw| PointIndex::from_nr1(raw - base))).collect())
        .collect();
    let n = r.count(1)?;
    let types = (0..n).map(|_| r.u8().map(IdType)).collect::<Result<_>>()?;
    let names = if format.has_ident_names() {
        let n = r.count(4)?;
        (0..n).map(|_| r.string()).collect::<Result<_>>()?
    } else {
        Vec::new()
    };
    Ok(Identifications::from_archive_parts(maxidentnr, identifiedpoints, identifiedpoints_nr, table, types, names))
}

/// `ClosedHashTable::DoArchive`: the key and value arrays, size, mask and
/// number of used slots.
fn read_hashtable<K: crate::hashtable::ChtKey>(
    r: &mut In,
    keysize: usize,
    key: impl Fn(&mut In) -> Result<K>,
) -> Result<ClosedHashTable<K, i32>> {
    let offset = r.pos;
    let n = r.count(keysize)?;
    let hash = (0..n).map(|_| key(r)).collect::<Result<Vec<_>>>()?;
    let cont = r.i32_array()?;
    let (size, mask, used) = (r.u64()?, r.u64()?, r.u64()?);
    let size = usize::try_from(size).unwrap_or(usize::MAX);
    let (mask, used) = (usize::try_from(mask).unwrap_or(usize::MAX), usize::try_from(used).unwrap_or(usize::MAX));
    ClosedHashTable::from_raw(hash, cont, size, mask, used)
        .ok_or_else(|| r.malformed(offset, "inconsistent identification hash table"))
}

/// `archive & shared_ptr<NetgenGeometry>`: only null is supported.
fn read_geometry(r: &mut In) -> Result<()> {
    let offset = r.pos;
    match r.i32()? {
        -2 => Ok(()),
        -1 => {
            let _needed_downcast = r.bool()?;
            match r.i32()? {
                -3 => Err(VolBinError::Geometry(r.string()?)),
                -1 => Err(VolBinError::Geometry("NetgenGeometry".to_owned())),
                nr => Err(r.malformed(offset, format!("geometry pointer tag {nr}"))),
            }
        }
        nr => Err(r.malformed(offset, format!("geometry pointer tag {nr}"))),
    }
}

// ---------------------------------------------------------------- writing

#[derive(Default)]
struct Out(Vec<u8>);

impl Out {
    fn i32(&mut self, v: i32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn i16(&mut self, v: i16) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn u8(&mut self, v: u8) {
        self.0.push(v);
    }
    fn bool(&mut self, v: bool) {
        self.0.push(u8::from(v));
    }
    fn f64(&mut self, v: f64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn size(&mut self, v: usize) {
        self.0.extend_from_slice(&(v as u64).to_le_bytes());
    }
    fn string(&mut self, s: &str) {
        let len = i32::try_from(s.len()).expect("string longer than 2 GB");
        self.i32(len);
        self.0.extend_from_slice(s.as_bytes());
    }
    fn i32_array(&mut self, v: &[i32]) {
        self.size(v.len());
        for &x in v {
            self.i32(x);
        }
    }
}

/// Writes `mesh` as an archive (`Mesh::DoArchive` of a
/// `BinaryOutArchive`) of the netgen build `format`.
///
/// # Panics
///
/// If a name is longer than `i32::MAX` bytes.
pub fn write(mesh: &Mesh, format: &ArchiveFormat) -> Vec<u8> {
    let mut o = Out::default();
    o.i32(mesh.dimension());

    o.size(mesh.points.len());
    for p in &mesh.points {
        for k in 0..3 {
            o.f64(p[k]);
        }
        o.i32(p.layer());
        o.f64(p.singularity());
        o.u8(p.typ() as u8);
    }

    // the width of upstream's element arrays: the largest element appended
    let ses = mesh.surface_elements();
    o.size(ses.len());
    o.size(ses.iter().map(Element2d::np).max().unwrap_or(0));
    for el in ses {
        o.i16(el.np() as i16);
        o.i16(i16::from(el.typ() as u8));
        o.i32(el.index().nr1());
        o.bool(el.is_curved());
        o.bool(el.flags.visible);
        o.bool(el.flags.deleted);
        for p in el.pnums() {
            o.i32(p.nr1());
        }
    }

    let els = mesh.volume_elements();
    o.size(els.len());
    o.size(els.iter().map(Element::np).max().unwrap_or(0));
    for el in els {
        o.i16(el.np() as i16);
        o.i16(i16::from(el.typ() as u8));
        o.i32(el.index().nr1());
        o.bool(el.is_curved());
        for p in el.pnums() {
            o.i32(p.nr1());
        }
    }

    o.size(mesh.segments.len());
    for seg in &mesh.segments {
        for k in 0..3 {
            o.i32(seg[k].nr1());
        }
        o.i32(-1); // edgenr
        o.f64(0.0); // singedge_left
        o.f64(0.0); // singedge_right
        o.i32(-1); // si
        o.i32(seg.index().nr1());
        for _ in 0..5 {
            o.i32(-1); // domin, domout, tlosurf, surfnr1, surfnr2
        }
        o.i32(-2); // bcname: null pointer
        o.i32(-1); // epgeominfo edgenrs
        o.i32(-1);
    }

    if format.has_pointelements() {
        o.size(mesh.pointelements.len());
        for el in &mesh.pointelements {
            o.i32(el.pnum.nr1());
            o.i32(el.index.nr1());
        }
    }

    o.size(mesh.nfd());
    for fd in mesh.face_descriptors() {
        for v in [fd.surfnr(), fd.domain_in(), fd.domain_out(), fd.tlosurface(), fd.bcproperty()] {
            o.i32(v);
        }
        for c in fd.surfcolour().0 {
            o.f64(c);
        }
        o.string(fd.name.get());
        o.f64(fd.domain_in_singular());
        o.f64(fd.domain_out_singular());
    }

    if format.has_names_in_descriptors() {
        let names3: Vec<Option<&str>> = mesh.volume_regions().iter().map(|r| r.name.opt()).collect();
        let names0: Vec<Option<&str>> = mesh.vertex_regions().iter().map(|r| r.name.opt()).collect();
        for names in [names3, names0] {
            o.size(names.len());
            for n in names {
                o.bool(n.is_some());
                if let Some(n) = n {
                    o.string(n);
                }
            }
        }
    } else {
        // ReadRegionNamesCompat on output: four empty arrays
        for _ in 0..4 {
            o.size(0);
        }
    }

    // numvertices, as every topology update computes it
    o.i32(i32::try_from(mesh.compute_nvertices()).expect("too many vertices"));

    write_identifications(&mut o, mesh, format);

    if format.has_partitions() {
        for _ in 0..3 {
            o.size(0);
        }
    }

    o.i32(-2); // geometry: null

    let c = &mesh.curved;
    for v in [&c.edgeorder, &c.faceorder, &c.edgecoeffsindex, &c.facecoeffsindex] {
        o.i32_array(v);
    }
    for v in [&c.edgecoeffs, &c.facecoeffs] {
        o.size(v.len());
        for x in v {
            for k in 0..3 {
                o.f64(x[k]);
            }
        }
    }
    o.size(c.edgeweight.len());
    for &w in &c.edgeweight {
        o.f64(w);
    }
    o.i32(c.order);
    o.bool(c.rational);
    o.bool(c.ishighorder);

    if format.has_edge_descriptors() {
        o.size(mesh.edge_descriptors().len());
        for ed in mesh.edge_descriptors() {
            o.i32(ed.edgenr());
            o.i32(ed.surfnr(0));
            o.i32(ed.surfnr(1));
            o.string(ed.name.get());
            o.f64(ed.sing_edge_left());
            o.f64(ed.sing_edge_right());
            o.i32(ed.tlosurface());
            o.i32(ed.domain_in());
            o.i32(ed.domain_out());
        }
    }

    if format.has_topology() {
        // MeshTopology::DoArchive: updates first, the numbering unless
        // canonical
        let t = mesh.updated_topology();
        let canonical = mesh.is_canonical_numbering(&t);
        o.bool(canonical);
        if !canonical {
            let e2v: Vec<i32> = t.edges.iter().flatten().map(|p| p.nr1()).collect();
            let f2v: Vec<i32> = t.faces.iter().flatten().map(|p| if p.is_valid() { p.nr1() } else { 0 }).collect();
            o.i32_array(&e2v);
            o.i32_array(&f2v);
        }
    }
    o.0
}

/// `Identifications::DoArchive` on output: always the current layout.
fn write_identifications(o: &mut Out, mesh: &Mesh, format: &ArchiveFormat) {
    let (maxidentnr, ip, ipnr, table, types, names) = mesh.ident.archive_parts();
    o.i32(maxidentnr);

    let (hash, cont, size, mask, used) = ip.raw();
    o.size(hash.len());
    for k in hash {
        o.i32(k[0].nr1());
        o.i32(k[1].nr1());
    }
    write_values(o, hash, cont);
    o.size(size);
    o.size(mask);
    o.size(used);

    let (hash, cont, size, mask, used) = ipnr.raw();
    o.size(hash.len());
    for (k, nr) in hash {
        o.i32(k[0].nr1());
        o.i32(k[1].nr1());
        o.i32(*nr);
    }
    write_values(o, hash, cont);
    o.size(size);
    o.size(mask);
    o.size(used);

    // TABLE<PointIndices<2>> as raw bytes, nr1 + BASE
    let base = format.pointindex_base;
    o.size(table.len());
    o.size(table.iter().map(Vec::len).sum());
    for row in table {
        o.i32(i32::try_from(row.len()).expect("identification table row too long"));
        for p in row {
            o.i32(p[0].nr1() + base);
            o.i32(p[1].nr1() + base);
        }
    }

    o.size(types.len());
    for t in types {
        o.u8(t.0);
    }
    if format.has_ident_names() {
        o.size(names.len());
        for n in names {
            o.string(n);
        }
    }
}

/// The value array of a hash table, `0` in the unused slots (uninitialized
/// memory upstream).
fn write_values<K: crate::hashtable::ChtKey>(o: &mut Out, hash: &[K], cont: &[i32]) {
    o.size(cont.len());
    for (k, &v) in hash.iter().zip(cont) {
        o.i32(if *k == K::invalid() { 0 } else { v });
    }
}

impl Mesh {
    /// Reads a binary archive (`.vol.bin`) of the netgen build `format`;
    /// see [`volbin::read`](fn@read).
    ///
    /// # Errors
    ///
    /// If the archive is malformed or holds a geometry.
    pub fn from_volbin(data: &[u8], format: &ArchiveFormat) -> Result<Mesh> {
        read(data, format)
    }

    /// The mesh as a binary archive (`.vol.bin`) of the netgen build
    /// `format`; see [`volbin::write`](fn@write).
    pub fn to_volbin(&self, format: &ArchiveFormat) -> Vec<u8> {
        write(self, format)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn versions_parse_and_compare_like_ngcore() {
        let v: Version = "v6.2.2607-149-gabc".parse().unwrap();
        assert_eq!(v, Version::new(6, 2, 2607, 149));
        assert_eq!(v.to_string(), "v6.2.2607-149-gabc");
        assert_eq!("6.2.0".parse::<Version>().unwrap().to_string(), "v6.2");
        assert_eq!("1".parse::<Version>().unwrap(), Version::new(1, 0, 0, 0));
        assert!(Version::new(6, 2, 2404, 23) > "v6.2.2404-22".parse().unwrap());
        assert!(Version::new(6, 2, 2405, 0) > Version::new(6, 2, 2404, 99));
        assert!("v6.x".parse::<Version>().is_err());
        assert!(ArchiveFormat::LATEST.has_surface_width() && !ArchiveFormat::GOLDEN_BUILD.has_partitions());
    }

    fn sample() -> Mesh {
        let mut mesh = Mesh::new();
        for p in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            mesh.add_point(Point3::new(p[0], p[1], p[2]));
        }
        let pi = PointIndex::from_nr1;
        mesh.add_face_descriptor(FaceRegion::new(1, 1, 0, 1));
        let mut el = Element2d::trig([pi(1), pi(3), pi(2)]);
        el.set_index(FaceRegionIndex::from_nr1(1));
        mesh.add_surface_element(el);
        let mut tet = Element::tet([pi(1), pi(2), pi(3), pi(4)]);
        tet.set_index(VolumeRegionIndex::from_nr1(1));
        mesh.add_volume_element(tet);
        let mut seg = Segment::new(pi(1), pi(2));
        seg.set_index(EdgeRegionIndex::from_nr1(1));
        mesh.add_segment(seg);
        mesh.set_material(1, "steel");
        mesh.identifications_mut().add(pi(1), pi(4), 1);
        mesh.reconstruct_edge_descriptors(None, None);
        mesh
    }

    /// Round trip through every layout that can be read back as itself.
    #[test]
    fn round_trips() {
        let mesh = sample();
        for format in
            [ArchiveFormat::LATEST, ArchiveFormat { netgen_archive: Version::new(0, 0, 0, 0), ..ArchiveFormat::LATEST }]
        {
            let bin = write(&mesh, &format);
            let back = read(&bin, &format).unwrap();
            assert_eq!(crate::vol::write(&back, "x"), crate::vol::write(&mesh, "x"));
            assert_eq!(write(&back, &format), bin);
        }
    }

    #[test]
    fn errors() {
        let bin = write(&sample(), &ArchiveFormat::LATEST);
        for n in [0, 3, 50, bin.len() - 1] {
            assert!(read(&bin[..n], &ArchiveFormat::LATEST).is_err(), "{n}");
        }
        // the null geometry (-2, then the empty curved element arrays):
        // replace it by a registered class
        let mut geo = bin.clone();
        let mut pattern = (-2i32).to_le_bytes().to_vec();
        pattern.extend_from_slice(&0u64.to_le_bytes());
        let pos = bin.windows(12).rposition(|w| w == pattern).unwrap();
        let mut tail = Vec::new();
        tail.extend_from_slice(&(-1i32).to_le_bytes());
        tail.push(1);
        tail.extend_from_slice(&(-3i32).to_le_bytes());
        tail.extend_from_slice(&10i32.to_le_bytes());
        tail.extend_from_slice(b"CSGeometry");
        geo.splice(pos..pos + 4, tail);
        match read(&geo, &ArchiveFormat::LATEST) {
            Err(VolBinError::Geometry(name)) => assert_eq!(name, "CSGeometry"),
            other => panic!("{other:?}"),
        }
    }

    /// The old layouts (only upstream releases write them): elements without
    /// width, segment index in the edgenr slot, old name arrays,
    /// identifications as tables.
    #[test]
    fn reads_old_layouts() {
        let format = ArchiveFormat { netgen: Version::new(6, 2, 2404, 0), ..ArchiveFormat::LATEST };
        let mut o = Out::default();
        o.i32(3);
        o.size(4);
        for p in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            for x in p {
                o.f64(x);
            }
            o.i32(1);
            o.f64(0.0);
            o.u8(4);
        }
        // one trig without width
        o.size(1);
        o.i16(3);
        o.i16(10);
        o.i32(1);
        o.bool(false);
        o.bool(true);
        o.bool(false);
        for p in [1, 3, 2] {
            o.i32(p);
        }
        // one tet without width
        o.size(1);
        o.i16(4);
        o.i16(20);
        o.i32(1);
        o.bool(false);
        for p in [1, 2, 3, 4] {
            o.i32(p);
        }
        // a segment with its edge descriptor 2 in the edgenr slot and a name
        o.size(1);
        for p in [1, 2, 0] {
            o.i32(p);
        }
        o.i32(2);
        o.f64(0.0);
        o.f64(0.0);
        o.i32(-1);
        o.i32(7);
        for _ in 0..5 {
            o.i32(-1);
        }
        o.i32(-1);
        o.string("bc");
        o.i32(-1);
        o.i32(-1);
        // no point elements before v6.2.2404-23; one face descriptor
        o.size(1);
        for v in [1, 1, 0, 1, 1] {
            o.i32(v);
        }
        for c in [0.0, 1.0, 0.0, 1.0] {
            o.f64(c);
        }
        o.string("default");
        o.f64(0.0);
        o.f64(0.0);
        // old names: materials ["steel"], bcnames [], cd2names [earlier "bc"], cd3names [null]
        o.size(1);
        o.i32(-1);
        o.string("steel");
        o.size(0);
        o.size(1);
        o.i32(0); // pointer 0: the segment's name
        o.bool(false);
        o.string("std::string");
        o.size(1);
        o.i32(-2);
        o.i32(-1); // numvertices
                   // identifications: maxidentnr, then TABLEs (hash2, cont2, hash3, cont3)
        o.i32(1);
        let table = |o: &mut Out, rows: &[&[i32]], ints: i32| {
            o.size(rows.len());
            o.size(rows.iter().map(|r| r.len()).sum::<usize>() / ints as usize);
            for r in rows {
                o.i32(r.len() as i32 / ints);
                for &x in *r {
                    o.i32(x);
                }
            }
        };
        table(&mut o, &[&[1, 4]], 2);
        table(&mut o, &[&[1]], 1);
        table(&mut o, &[&[1, 4, 1]], 3);
        table(&mut o, &[&[1]], 1);
        table(&mut o, &[&[], &[2, 5]], 2); // idpoints_table, nr1 + 1
        o.size(1);
        o.u8(2);
        // partitions, geometry, curved elements
        for _ in 0..3 {
            o.size(0);
        }
        o.i32(-2);
        for _ in 0..7 {
            o.size(0);
        }
        o.i32(1);
        o.bool(false);
        o.bool(false);
        // topology: canonical
        o.bool(true);

        let mesh = read(&o.0, &format).unwrap();
        assert_eq!(mesh.surface_elements().len(), 1);
        assert_eq!(mesh.volume_elements()[0].np(), 4);
        assert_eq!(mesh.segments()[0].index(), EdgeRegionIndex::from_nr1(2));
        assert_eq!(mesh.material(1), "steel");
        // the cd2 name names edge descriptor 1, so edge descriptors are
        // not rebuilt from the segments
        assert_eq!(mesh.edge_descriptors().len(), 1);
        assert_eq!(mesh.edge_descriptors()[0].name.get(), "bc");
        assert_eq!(mesh.vertex_regions().len(), 1);
        let ident = mesh.identifications();
        assert_eq!(ident.get(PointIndex::from_nr1(1), PointIndex::from_nr1(4)), 1);
        assert_eq!(ident.typ(1), IdType::PERIODIC);
        assert_eq!(ident.map(1, 4, false)[0], PointIndex::from_nr1(4));
    }
}
