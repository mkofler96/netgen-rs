//! Mesh file formats (`libsrc/interface`): the user formats netgen writes
//! and reads, byte for byte like upstream.
//!
//! [`write_user_format`] dispatches on upstream's format names, like
//! `WriteUserFormat`.

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::Mesh;

pub mod abaqus;
pub mod chemnitz;
pub mod diffpack;
pub mod dolfin;
pub mod elmer;
pub mod feap_fluent;
pub mod gmsh;
pub mod jcm;
pub mod medit;
pub mod openfoam;
pub mod permas_tochnog;
pub mod readfnf;
pub mod readtet;
pub mod readuser;
pub mod tecplot;
pub mod tet;
pub mod writeuser;

/// An error of writing or reading a mesh file.
#[derive(Debug)]
pub enum FormatError {
    /// File system error.
    Io(std::io::Error),
    /// The mesh cannot be written in this format; upstream throws.
    Unsupported(String),
}

impl std::fmt::Display for FormatError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io(e) => write!(f, "{e}"),
            Self::Unsupported(s) => f.write_str(s),
        }
    }
}

impl std::error::Error for FormatError {}

impl From<std::io::Error> for FormatError {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e)
    }
}

/// Options upstream takes from the global meshing parameters.
#[derive(Clone, Copy, Debug, Default)]
pub struct WriteOptions {
    /// Invert volume elements (`mparam.inverttets`).
    pub inverttets: bool,
    /// Invert surface elements (`mparam.inverttrigs`).
    pub inverttrigs: bool,
}

/// A path as `ostream << filesystem::path` prints it: quoted, with `"`
/// and `\\` escaped (`std::quoted`).
pub fn quoted(path: &Path) -> String {
    let mut s = String::from("\"");
    for c in path.to_string_lossy().chars() {
        if c == '"' || c == '\\' {
            s.push('\\');
        }
        s.push(c);
    }
    s.push('"');
    s
}

pub(crate) fn save(path: &Path, o: Ostream) -> Result<(), FormatError> {
    std::fs::write(path, o.into_string())?;
    Ok(())
}

/// A writer function.
pub type Writer = fn(&Mesh, &Path, &WriteOptions) -> Result<(), FormatError>;

/// The writable formats: upstream's name, first extension and writer.
pub fn write_formats() -> Vec<(&'static str, &'static str, Writer)> {
    vec![
        ("Abaqus Format", ".mesh", abaqus::write_abaqus_format),
        ("Chemnitz Format", "*", chemnitz::write_chemnitz_format),
        ("DIFFPACK Format", ".mesh", diffpack::write_diffpack_format),
        ("EdgeElement Format", "*", writeuser::write_edge_element_format),
        ("Elmer Format", "*", elmer::write_elmer_format),
        ("FEAP Format", ".mesh", feap_fluent::write_feap_format),
        ("Fepp Format", "*", writeuser::write_fepp_format),
        ("Fluent Format", ".mesh", feap_fluent::write_fluent_format),
        ("Gmsh Format", ".gmsh", gmsh::write_gmsh_format),
        ("Gmsh2 Format", ".gmsh2", gmsh::write_gmsh2_format),
        ("JCMwave Format", ".jcm", jcm::write_jcm_format),
        ("Medit Format", ".mesh", medit::write_medit_format),
        ("Neutral Format", ".mesh", writeuser::write_neutral_format),
        ("OpenFOAM 1.5+ Compressed", "*", openfoam::write_openfoam_compressed),
        ("OpenFOAM 1.5+ Format", "*", openfoam::write_openfoam_format),
        ("Permas Format", ".mesh", permas_tochnog::write_permas_format),
        ("STL Extended Format", ".stl", writeuser::write_stl_ext_format),
        ("STL Format", ".stl", writeuser::write_stl_format),
        ("Surface Mesh Format", ".mesh", writeuser::write_surface_format),
        ("TET Format", ".tet", tet::write_tet_format),
        ("TecPlot Format", ".mesh", tecplot::write_tecplot_format),
        ("Tochnog Format", ".mesh", permas_tochnog::write_tochnog_format),
        ("VRML Format", ".*", writeuser::write_vrml_lineset),
        ("VRML Format Faces", ".*", writeuser::write_vrml_faceset),
    ]
}

/// A reader function.
pub type Reader = fn(&mut Mesh, &Path) -> Result<(), FormatError>;

/// The readable formats: upstream's name, first extension and reader.
pub fn read_formats() -> Vec<(&'static str, &'static str, Reader)> {
    vec![
        ("Medit Format", ".mesh", medit::read_medit_format),
        ("Neutral Format", ".mesh", readuser::read_file),
        ("Olaf Format", ".emt", readuser::read_file),
        ("Pro/ENGINEER Format", ".fnf", readfnf::read_fnf_format),
        ("STL Format", ".stl", readuser::read_file),
        ("Surface Mesh Format", ".mesh", readuser::read_file),
        ("TET Format", ".tet", readtet::read_tet_format),
        ("Universial Format", ".unv", readuser::read_file),
    ]
}

/// Reads `path` into `mesh` in the format named `format`, or by its
/// extension for an empty name (`ReadUserFormat`).
///
/// # Errors
///
/// For unknown formats and unreadable files.
pub fn read_user_format(mesh: &mut Mesh, path: &Path, format: &str) -> Result<(), FormatError> {
    if format.is_empty() {
        return readuser::read_file(mesh, path);
    }
    match read_formats().into_iter().find(|(n, _, _)| *n == format) {
        Some((_, _, r)) => r(mesh, path),
        None => Err(FormatError::Unsupported(format!("Unknown format: {format}"))),
    }
}

/// Writes `mesh` in the format named `format` (`WriteUserFormat`); `None`
/// for an unknown format.
pub fn write_user_format(
    format: &str,
    mesh: &Mesh,
    path: &Path,
    opts: &WriteOptions,
) -> Option<Result<(), FormatError>> {
    write_formats().into_iter().find(|(n, _, _)| *n == format).map(|(_, _, w)| w(mesh, path, opts))
}
