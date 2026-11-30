//! Boundary conditions from face colours (`bcfunctions.cpp`).

use netgen_gprim::Vector;
use netgen_mesh::index::FaceRegionIndex;
use netgen_mesh::Mesh;

const DEFAULT_COLOUR: [f64; 4] = [0.0, 1.0, 0.0, 1.0];
const DEFAULT_BCNUM: i32 = 1;
const DEFAULT_EPS: f64 = 2.5e-05;

/// `ColourMatch`: squared distance below `eps` (the default for
/// `eps <= 0`).
pub fn colour_match(col1: Vector<4>, col2: Vector<4>, eps: f64) -> bool {
    let eps = if eps <= 0.0 { DEFAULT_EPS } else { eps };
    (col1 - col2).length2() < eps
}

fn matches(a: Vector<4>, b: Vector<4>) -> bool {
    colour_match(a, b, DEFAULT_EPS)
}

/// `GetFaceColours`: the distinct face colours, the first face
/// descriptor's first.
pub fn face_colours(mesh: &Mesh) -> Vec<Vector<4>> {
    let fds = mesh.face_descriptors();
    let mut cols = vec![fds[0].surfcolour()];
    for fd in fds {
        let c = fd.surfcolour();
        if !cols.iter().any(|&k| matches(k, c)) {
            cols.push(c);
        }
    }
    cols
}

/// Errors of a boundary colour profile.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ColourProfileError(pub String);

impl std::fmt::Display for ColourProfileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ColourProfileError {}

/// `AutoColourAlg_UserProfile`: boundary numbers from a colour profile
/// (`boundary_colours n` then `bcnum r g b` per entry); faces of the
/// default colour get 1, unlisted colours new numbers.
///
/// Upstream leaves the profile colours' alpha uninitialized, which in
/// practice is 0: profile colours then never match opaque faces, which all
/// get new numbers. That is kept (alpha 0). Upstream clamps the colour of entry `bcnum` instead of the
/// entry just read; that is kept where the entry exists.
///
/// # Errors
///
/// For a profile without header or with too few entries.
pub fn auto_colour_user_profile(mesh: &mut Mesh, profile: &str) -> Result<(), ColourProfileError> {
    let mut toks = profile.split_whitespace();
    if !toks.any(|t| t == "boundary_colours") {
        return Err(ColourProfileError(
            "AutoColourAlg_UserProfile: Invalid or empty Boundary Colour Profile file\n".into(),
        ));
    }
    let numentries: i32 = toks.next().and_then(|t| t.parse().ok()).unwrap_or(0);
    if numentries <= 0 {
        return Ok(());
    }
    let n = numentries as usize;
    let mut bc_colours = vec![Vector::<4>::from([0.0, 0.0, 0.0, 0.0]); n];
    let mut bc_num = vec![0i32; n];
    let mut bc_used = vec![false; n];
    let err = || {
        ColourProfileError("Boundary Colour file error: Number of entries do not match specified list size!!\n".into())
    };
    for i in 0..n {
        let mut bcnum: i32 = toks.next().and_then(|t| t.parse().ok()).ok_or_else(err)?;
        if bcnum < DEFAULT_BCNUM + 1 {
            bcnum = DEFAULT_BCNUM + 1;
        }
        bc_num[i] = bcnum;
        for k in 0..3 {
            bc_colours[i][k] = toks.next().and_then(|t| t.parse().ok()).ok_or_else(err)?;
        }
        if let Some(c) = bc_colours.get_mut((bcnum - 1) as usize) {
            for k in 0..3 {
                c[k] = c[k].min(1.0).max(0.0);
            }
        }
    }
    let mut max_bcnum = bc_num.iter().copied().fold(DEFAULT_BCNUM, i32::max);
    let default = Vector::from(DEFAULT_COLOUR);
    for fi in 0..mesh.nfd() {
        let fd = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(fi)).expect("face descriptor");
        let fc = fd.surfcolour();
        if matches(fc, default) {
            fd.set_bcproperty(DEFAULT_BCNUM);
            continue;
        }
        if let Some(ci) = bc_colours.iter().position(|&c| matches(fc, c)) {
            fd.set_bcproperty(bc_num[ci]);
            bc_used[ci] = true;
        } else {
            max_bcnum += 1;
            bc_num.push(max_bcnum);
            bc_colours.push(fc);
            bc_used.push(true);
            fd.set_bcproperty(max_bcnum);
        }
    }
    Ok(())
}

/// `AutoColourAlg_Sorted`: boundary numbers by the number of surface
/// elements per colour, ascending; the default colour gets 1.
pub fn auto_colour_sorted(mesh: &mut Mesh) {
    let default = Vector::from(DEFAULT_COLOUR);
    let mut all_colours = face_colours(mesh);
    if let Some(i) = all_colours.iter().position(|&c| matches(c, default)) {
        all_colours.remove(i);
    }
    if all_colours.is_empty() {
        return;
    }
    let nc = all_colours.len();
    let mut faces_sorted = vec![0usize; nc + 1];
    let mut colours_sorted: Vec<usize> = (0..=nc).collect();
    let mut no_colour_faces = 0;
    let nfd = mesh.nfd();
    for fi in 0..nfd {
        let n = mesh.surface_elements_of_face(FaceRegionIndex::from_usize(fi)).len();
        let fc = mesh.face_descriptors()[fi].surfcolour();
        if matches(fc, default) {
            no_colour_faces += n;
        } else {
            for i in 1..=nc {
                if matches(fc, all_colours[i - 1]) {
                    faces_sorted[i] += n;
                }
            }
        }
    }
    // ngcore's BubbleSort with an index array
    for i in 0..faces_sorted.len() {
        for j in i + 1..faces_sorted.len() {
            if faces_sorted[i] > faces_sorted[j] {
                faces_sorted.swap(i, j);
                colours_sorted.swap(i, j);
            }
        }
    }
    faces_sorted[0] = no_colour_faces;
    for fi in 0..nfd {
        let fd = mesh.face_descriptor_mut(FaceRegionIndex::from_usize(fi)).expect("face descriptor");
        let fc = fd.surfcolour();
        if matches(fc, default) {
            fd.set_bcproperty(DEFAULT_BCNUM);
            continue;
        }
        for (i, &cs) in colours_sorted.iter().enumerate() {
            // upstream compares with an uninitialized colour at index 0
            let reference = if i != 0 && cs > 0 { all_colours[cs - 1] } else { Vector::from([0.0, 0.0, 0.0, 0.0]) };
            if matches(fc, reference) {
                fd.set_bcproperty(i as i32 + DEFAULT_BCNUM);
            }
        }
    }
}

/// `AutoColourBcProps`: by the profile text if given, else sorted.
///
/// # Errors
///
/// For a malformed profile.
pub fn auto_colour_bc_props(mesh: &mut Mesh, profile: Option<&str>) -> Result<(), ColourProfileError> {
    match profile {
        None => {
            auto_colour_sorted(mesh);
            Ok(())
        }
        Some(p) => auto_colour_user_profile(mesh, p),
    }
}
