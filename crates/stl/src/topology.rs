//! Triangles, topology edges and the topology of the triangulation
//! (`stltopology.hpp` / `stltopology.cpp`, the triangle functions of
//! `stltool.cpp`): reading STL files, identifying equal points, and finding
//! neighbouring triangles.

use std::collections::HashMap;
use std::fmt;
use std::path::Path;

use netgen_gprim::{dist, dist2, math, max2, BBox, Mat, Point3, PointTree3, Vec3};

use crate::geom::{StlGeometry, StlStatus};
use crate::line::ED_UNDEFINED;
use crate::tool::{get_dist_from_line, max3, STLDOCTOR_GEOM_TOL_FACT};

/// A triangle of the triangulation (`STLTriangle`).
#[derive(Clone, Debug)]
pub struct StlTriangle {
    pub(crate) topedges: [i32; 3],
    pub(crate) nbtrigs: [[i32; 3]; 2],
    pub(crate) normal: Vec3,
    pub(crate) pts: [i32; 3],
    /// Bounding box.
    pub bbox: BBox<3>,
    /// Centroid.
    pub center: Point3,
    /// Largest distance of a corner from the centroid.
    pub rad: f64,
    /// Face number.
    pub facenum: i32,
    pub(crate) toperror: bool,
}

impl Default for StlTriangle {
    fn default() -> Self {
        Self {
            topedges: [0; 3],
            nbtrigs: [[0; 3]; 2],
            normal: Vec3::default(),
            pts: [0; 3],
            bbox: BBox::empty(),
            center: Point3::default(),
            rad: 0.0,
            facenum: 0,
            toperror: false,
        }
    }
}

impl StlTriangle {
    /// Point `i` (0-based) (`operator[]`).
    pub fn p(&self, i: usize) -> i32 {
        self.pts[i]
    }
    /// Point `i` (1-based) (`PNum`).
    pub fn pnum(&self, i: i32) -> i32 {
        self.pts[i as usize - 1]
    }
    /// Point `i` (1-based, cyclic) (`PNumMod`).
    pub fn pnum_mod(&self, i: i32) -> i32 {
        self.pts[((i - 1) % 3) as usize]
    }
    /// The topology edge opposite point `i` (1-based) (`EdgeNum`).
    pub fn edge_num(&self, i: i32) -> i32 {
        self.topedges[i as usize - 1]
    }
    /// The neighbour across edge `i` (1-based) (`NBTrigNum`).
    pub fn nb_trig_num(&self, i: i32) -> i32 {
        self.nbtrigs[0][i as usize - 1]
    }
    /// The normal (`Normal`).
    pub fn normal(&self) -> Vec3 {
        self.normal
    }

    /// `SetNormal`: normalized, `(1, 0, 0)` for a zero vector.
    /// Reverses the orientation: normal flipped, first two points swapped
    /// (`ChangeOrientation`).
    pub(crate) fn change_orientation(&mut self) {
        for c in 0..3 {
            self.normal[c] *= -1.0;
        }
        self.pts.swap(0, 1);
    }

    pub(crate) fn set_normal(&mut self, n: Vec3) {
        if n.length() > 0.0 {
            self.normal = n;
            self.normal.normalize();
        } else {
            self.normal = Vec3::new(1.0, 0.0, 0.0);
        }
    }

    /// Do `t` and this triangle share an edge with opposite orientation?
    /// (`IsNeighbourFrom`)
    pub fn is_neighbour_from(&self, t: &StlTriangle) -> bool {
        for i in 0..3 {
            for j in 0..3 {
                if t.pts[(i + 1) % 3] == self.pts[j] && t.pts[i] == self.pts[(j + 1) % 3] {
                    return true;
                }
            }
        }
        false
    }

    /// Do `t` and this triangle share an edge with the same orientation?
    /// (`IsWrongNeighbourFrom`)
    pub fn is_wrong_neighbour_from(&self, t: &StlTriangle) -> bool {
        for i in 0..3 {
            for j in 0..3 {
                if t.pts[(i + 1) % 3] == self.pts[(j + 1) % 3] && t.pts[i] == self.pts[j] {
                    return true;
                }
            }
        }
        false
    }

    /// The common edge with neighbour `t`, in this triangle's orientation
    /// (`GetNeighbourPoints`); `(0, 0)` if there is none (upstream leaves
    /// the outputs unchanged).
    pub fn neighbour_points(&self, t: &StlTriangle) -> (i32, i32) {
        for i in 1..=3 {
            for j in 1..=3 {
                if t.pnum_mod(i + 1) == self.pnum_mod(j) && t.pnum_mod(i) == self.pnum_mod(j + 1) {
                    return (self.pnum_mod(j), self.pnum_mod(j + 1));
                }
            }
        }
        (0, 0)
    }

    /// The common edge with neighbour `t` and the opposite point
    /// (`GetNeighbourPointsAndOpposite`).
    pub fn neighbour_points_and_opposite(&self, t: &StlTriangle) -> Option<(i32, i32, i32)> {
        for i in 1..=3 {
            for j in 1..=3 {
                if t.pnum_mod(i + 1) == self.pnum_mod(j) && t.pnum_mod(i) == self.pnum_mod(j + 1) {
                    return Some((self.pnum_mod(j), self.pnum_mod(j + 1), self.pnum_mod(j + 2)));
                }
            }
        }
        None
    }

    /// The unnormalized normal from the corners (`GeomNormal`).
    pub fn geom_normal(&self, ap: &[Point3]) -> Vec3 {
        let p1 = ap[self.pts[0] as usize - 1];
        let p2 = ap[self.pts[1] as usize - 1];
        let p3 = ap[self.pts[2] as usize - 1];
        (p2 - p1).cross(&(p3 - p1))
    }

    /// `Area`.
    pub fn area(&self, ap: &[Point3]) -> f64 {
        0.5 * self.geom_normal(ap).length()
    }

    /// The longest side (`MaxLength`).
    pub fn max_length(&self, ap: &[Point3]) -> f64 {
        let p = |i: usize| ap[self.pts[i] as usize - 1];
        max3(dist(&p(0), &p(1)), dist(&p(1), &p(2)), dist(&p(2), &p(0)))
    }

    /// Projects `pp` along `nproj` into the triangle's plane, returning the
    /// local coordinates `pp = P1 + lam0 v1 + lam1 v2 + lam2 n`
    /// (`ProjectInPlain (ap, nproj, pp, lam)`); never fails upstream.
    pub fn project_in_plain_lam(&self, ap: &[Point3], nproj: &Vec3, pp: &mut Point3) -> Vec3 {
        let p1 = ap[self.pts[0] as usize - 1];
        let p2 = ap[self.pts[1] as usize - 1];
        let p3 = ap[self.pts[2] as usize - 1];
        let v1 = p2 - p1;
        let v2 = p3 - p1;
        let mut mat: Mat<3, 3> = Mat::splat(0.0);
        for i in 0..3 {
            mat[(i, 0)] = v1[i];
            mat[(i, 1)] = v2[i];
            mat[(i, 2)] = nproj[i];
        }
        let lam = mat.solve(&(*pp - p1));
        pp[0] = p1[0] + lam[0] * v1[0] + lam[1] * v2[0];
        pp[1] = p1[1] + lam[0] * v1[1] + lam[1] * v2[1];
        pp[2] = p1[2] + lam[0] * v1[2] + lam[1] * v2[2];
        lam
    }

    /// Projects `pp` along `n` into the triangle's plane
    /// (`ProjectInPlain (ap, n, pp)`).
    pub fn project_in_plain_dir(&self, ap: &[Point3], n: &Vec3, pp: &mut Point3) {
        let p1 = ap[self.pts[0] as usize - 1];
        let p2 = ap[self.pts[1] as usize - 1];
        let p3 = ap[self.pts[2] as usize - 1];
        let nt = (p2 - p1).cross(&(p3 - p1));
        let c = -(p1[0] * nt[0] + p1[1] * nt[1] + p1[2] * nt[2]);
        let prod = *n * nt;
        if prod.abs() == 0.0 {
            *pp = Point3::new(1e20, 1e20, 1e20);
            return;
        }
        let nfact = -(pp[0] * nt[0] + pp[1] * nt[1] + pp[2] * nt[2] + c) / prod;
        *pp += nfact * *n;
    }

    /// Projects `pp` orthogonally into the triangle's plane
    /// (`ProjectInPlain (ap, pp)`).
    pub fn project_in_plain(&self, ap: &[Point3], pp: &mut Point3) {
        let p1 = ap[self.pts[0] as usize - 1];
        let p2 = ap[self.pts[1] as usize - 1];
        let p3 = ap[self.pts[2] as usize - 1];
        let nt = (p2 - p1).cross(&(p3 - p1));
        let c = -(p1[0] * nt[0] + p1[1] * nt[1] + p1[2] * nt[2]);
        let prod = nt * nt;
        let nfact = -(pp[0] * nt[0] + pp[1] * nt[1] + pp[2] * nt[2] + c) / prod;
        *pp += nfact * nt;
    }

    /// Is `pp` (in the plane) inside the triangle? (`PointInside`)
    pub fn point_inside(&self, ap: &[Point3], pp: &Point3) -> bool {
        let p1 = ap[self.pts[0] as usize - 1];
        let p2 = ap[self.pts[1] as usize - 1];
        let p3 = ap[self.pts[2] as usize - 1];
        let v1 = p2 - p1;
        let v2 = p3 - p1;
        let v = *pp - p1;
        let mut ez = self.geom_normal(ap);
        ez /= ez.length();
        let mut ex = v1;
        ex /= ex.length();
        let ey = ez.cross(&ex);
        let v1p = [v1 * ex, v1 * ey];
        let v2p = [v2 * ex, v2 * ey];
        let vp = [v * ex, v * ey];
        let det = v2p[1] * v1p[0] - v2p[0] * v1p[1];
        if det.abs() == 0.0 {
            return false;
        }
        let l2 = (vp[1] * v1p[0] - vp[0] * v1p[1]) / det;
        let l1 = if v1p[0] != 0.0 {
            (vp[0] - l2 * v2p[0]) / v1p[0]
        } else if v1p[1] != 0.0 {
            (vp[1] - l2 * v2p[1]) / v1p[1]
        } else {
            return false;
        };
        l1 >= -1e-10 && l2 >= -1e-10 && l1 + l2 <= 1. + 1e-10
    }

    /// Moves `p3d` to the nearest point of the triangle and returns the
    /// distance (`GetNearestPoint`).
    pub fn nearest_point(&self, ap: &[Point3], p3d: &mut Point3) -> f64 {
        let mut p = *p3d;
        self.project_in_plain(ap, &mut p);
        let d = (p - *p3d).length();
        if self.point_inside(ap, &p) {
            *p3d = p;
            return d;
        }
        let mut pf = Point3::default();
        let mut nearest = 1e50;
        for j in 1..=3 {
            p = *p3d;
            let d = get_dist_from_line(&ap[self.pnum(j) as usize - 1], &ap[self.pnum_mod(j + 1) as usize - 1], &mut p);
            if d < nearest {
                nearest = d;
                pf = p;
            }
        }
        *p3d = pf;
        nearest
    }

    /// Does the triangle contain the oriented edge `p1 p2`? (`HasEdge`)
    pub fn has_edge(&self, p1: i32, p2: i32) -> bool {
        (1..=3).any(|i| p1 == self.pnum(i) && p2 == self.pnum_mod(i + 1))
    }
}

/// An edge of the triangulation (`STLTopEdge`).
#[derive(Clone, Copy, Debug)]
pub struct StlTopEdge {
    pub(crate) pts: [i32; 2],
    pub(crate) trigs: [i32; 2],
    pub(crate) cosangle: f64,
    pub(crate) status: i32,
}

impl StlTopEdge {
    fn new(p1: i32, p2: i32, trig1: i32, trig2: i32) -> Self {
        Self { pts: [p1, p2], trigs: [trig1, trig2], cosangle: 1.0, status: ED_UNDEFINED }
    }
    /// Point `i` (0-based).
    pub fn p(&self, i: usize) -> i32 {
        self.pts[i]
    }
    /// Triangle `i` (1-based; the second is 0 at the boundary) (`TrigNum`).
    pub fn trig_num(&self, i: i32) -> i32 {
        self.trigs[i as usize - 1]
    }
    /// Cosine of the angle between the triangles' normals (`CosAngle`).
    pub fn cos_angle(&self) -> f64 {
        self.cosangle
    }
    /// Status (`GetStatus`).
    pub fn status(&self) -> i32 {
        self.status
    }
}

/// A file that could not be loaded.
#[derive(Debug)]
pub enum LoadError {
    /// The file could not be read.
    Io(std::io::Error),
    /// The contents are malformed.
    Format(String),
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "{e}"),
            Self::Format(s) => f.write_str(s),
        }
    }
}

impl std::error::Error for LoadError {}

/// A triangle as read (`STLReadTriangle`).
#[derive(Clone, Copy, Debug)]
pub struct ReadTriangle {
    /// The corners.
    pub pts: [Point3; 3],
    /// The normal as given.
    pub normal: Vec3,
}

impl ReadTriangle {
    /// A triangle with its normal.
    pub fn new(pts: [Point3; 3], normal: Vec3) -> Self {
        Self { pts, normal }
    }
}

fn is_blank(c: u8) -> bool {
    c == b' ' || c == b'\t'
}

impl StlGeometry {
    /// Loads an ASCII or binary STL file (`STLTopology::Load`).
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn load(path: impl AsRef<Path>, surface: bool) -> Result<Self, LoadError> {
        let bytes = std::fs::read(path).map_err(LoadError::Io)?;
        Self::load_bytes(&bytes, surface)
    }

    /// Loads the contents of an ASCII or binary STL file.
    ///
    /// # Errors
    ///
    /// If the contents are malformed.
    pub fn load_bytes(bytes: &[u8], surface: bool) -> Result<Self, LoadError> {
        const BUFLEN: usize = 80;
        let mut binary = bytes.len() < BUFLEN;
        if !binary {
            let buf = &bytes[..BUFLEN];
            let mut istart = 0;
            while istart < BUFLEN - 5 && is_blank(buf[istart]) {
                istart += 1;
            }
            if &buf[istart..istart + 5] != b"solid"
                || buf[istart..].iter().any(|&c| !(c.is_ascii_graphic() || c == b' ' || c.is_ascii_whitespace()))
            {
                binary = true;
            }
        }
        let readtrigs = if binary { Self::read_binary(bytes)? } else { Self::read_ascii(bytes)? };
        let mut geo = StlGeometry { surface, ..StlGeometry::default() };
        geo.clear();
        geo.init_stl_geometry(&readtrigs);
        Ok(geo)
    }

    /// Loads an STL file, binary if `binary`, else ASCII or binary as the
    /// contents say (`STLTopology::LoadBinary` / `Load`).
    ///
    /// # Errors
    ///
    /// If the file cannot be read or is malformed.
    pub fn load_as(path: impl AsRef<Path>, binary: bool) -> Result<Self, LoadError> {
        let bytes = std::fs::read(path).map_err(LoadError::Io)?;
        if !binary {
            return Self::load_bytes(&bytes, false);
        }
        let readtrigs = Self::read_binary(&bytes)?;
        let mut geo = StlGeometry::default();
        geo.clear();
        geo.init_stl_geometry(&readtrigs);
        Ok(geo)
    }

    /// Builds the geometry from read triangles, replacing what it had
    /// (`STLGeometry::InitSTLGeometry(readtrias)`).
    pub fn init_from_triangles(&mut self, readtrigs: &[ReadTriangle]) {
        self.init_stl_geometry(readtrigs);
    }

    /// Confirms the edges between the given pairs of points
    /// (`STLGeometry::AddEdges`): each point must be a geometry point
    /// (within the bounding box diameter times 1e-10), else nothing is
    /// changed.
    pub fn add_edges(&mut self, eps: &[Point3]) {
        let ne = eps.len() / 2;
        let mut bb = self.boundingbox;
        bb.increase(1.0);
        let mut ptree: PointTree3<i32> = PointTree3::new(bb.pmin(), bb.pmax());
        let gtol = self.boundingbox.diam() / 1.0e10;
        for i in 1..=self.np() {
            ptree.insert(&self.point(i), i);
        }
        let mut epsi = Vec::new();
        let mut error = false;
        let tol = Vec3::splat(gtol);
        for p in &eps[..2 * ne] {
            let pintersect = ptree.get_intersecting(&(*p - tol), &(*p + tol));
            if pintersect.len() == 1 {
                epsi.push(pintersect[0]);
            } else {
                error = true;
            }
        }
        if error {
            return;
        }
        for i in 0..ne {
            let (a, b) = (epsi[2 * i], epsi[2 * i + 1]);
            if a != b {
                // upstream indexes out of bounds for points without an edge
                let en = self.top_edge_num(a, b);
                if en > 0 {
                    self.top_edge_mut(en).status = crate::line::ED_CONFIRMED;
                }
            }
        }
    }

    fn read_binary(bytes: &[u8]) -> Result<Vec<ReadTriangle>, LoadError> {
        let err = || LoadError::Format("truncated binary STL file".into());
        let rd_u32 = |pos: usize| -> Result<u32, LoadError> {
            let b = bytes.get(pos..pos + 4).ok_or_else(err)?;
            Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
        };
        let rd_f = |pos: usize| -> Result<f64, LoadError> { Ok(f64::from(f32::from_bits(rd_u32(pos)?))) };
        let nofacets = rd_u32(80)? as usize;
        let mut res = Vec::with_capacity(nofacets);
        let mut pos = 84;
        for _ in 0..nofacets {
            let normal = Vec3::new(rd_f(pos)?, rd_f(pos + 4)?, rd_f(pos + 8)?);
            pos += 12;
            let mut pts = [Point3::default(); 3];
            for p in &mut pts {
                *p = Point3::new(rd_f(pos)?, rd_f(pos + 4)?, rd_f(pos + 8)?);
                pos += 12;
            }
            pos += 2;
            res.push(ReadTriangle { pts, normal });
        }
        Ok(res)
    }

    fn read_ascii(bytes: &[u8]) -> Result<Vec<ReadTriangle>, LoadError> {
        let text = String::from_utf8_lossy(bytes);
        let mut words = text.split_ascii_whitespace();
        let mut res = Vec::new();
        let mut pts = [Point3::default(); 3];
        let mut normal = Vec3::default();
        let mut vertex = 0;
        let num = |w: Option<&str>| -> Result<f64, LoadError> {
            w.and_then(|s| s.parse().ok()).ok_or_else(|| LoadError::Format("number expected".into()))
        };
        // skip the first word
        words.next();
        while let Some(w) = words.next() {
            let w = w.to_ascii_lowercase();
            if w == "normal" {
                normal = Vec3::new(num(words.next())?, num(words.next())?, num(words.next())?);
                normal.normalize();
            }
            if w == "vertex" {
                pts[vertex] = Point3::new(num(words.next())?, num(words.next())?, num(words.next())?);
                vertex += 1;
                if vertex == 3 {
                    if normal.length() <= 1e-5 {
                        normal = (pts[1] - pts[0]).cross(&(pts[2] - pts[0]));
                        normal.normalize();
                    }
                    vertex = 0;
                    if dist2(&pts[0], &pts[1]) > 1e-16
                        && dist2(&pts[0], &pts[2]) > 1e-16
                        && dist2(&pts[1], &pts[2]) > 1e-16
                    {
                        res.push(ReadTriangle { pts, normal });
                    }
                }
            }
        }
        Ok(res)
    }

    /// Builds the triangulation from read triangles: equal points (within
    /// the tolerance) identified, the topology found, point normals and
    /// edge angles computed (`STLGeometry::InitSTLGeometry`).
    fn init_stl_geometry(&mut self, readtrigs: &[ReadTriangle]) {
        self.trias.clear();
        self.points.clear();
        if readtrigs.is_empty() {
            return;
        }
        let mut bb = BBox::from_point(readtrigs[0].pts[0]);
        for t in readtrigs {
            for p in &t.pts {
                bb.add(p);
            }
        }
        self.boundingbox = bb;
        let mut bbt = bb;
        bbt.increase(1.0);
        let mut tree: PointTree3<i32> = PointTree3::new(bbt.pmin(), bbt.pmax());
        self.pointtol = bb.diam() * STLDOCTOR_GEOM_TOL_FACT;
        let tol = Vec3::splat(self.pointtol);
        for t in readtrigs {
            let mut st = StlTriangle::default();
            st.set_normal(t.normal);
            for k in 0..3 {
                let p = t.pts[k];
                let pintersect = tree.get_intersecting(&(p - tol), &(p + tol));
                let foundpos = match pintersect.first() {
                    Some(&f) => f,
                    None => {
                        self.points.push(p);
                        let f = self.points.len() as i32;
                        tree.insert(&p, f);
                        f
                    }
                };
                st.pts[k] = foundpos;
            }
            // upstream drops degenerated triangles with an error
            if st.pts[0] != st.pts[1] && st.pts[0] != st.pts[2] && st.pts[1] != st.pts[2] {
                self.add_triangle(st);
            }
        }
        self.pointtree = Some(tree);
        self.find_neighbour_trigs();

        // STLGeometry part
        let np = self.points.len();
        self.normals = vec![Vec3::default(); np];
        let mut normal_cnt = vec![0; np];
        for t in &self.trias {
            let n = t.normal;
            for k in 0..3 {
                let pi = t.pts[k] as usize - 1;
                normal_cnt[pi] += 1;
                self.normals[pi] += n;
            }
        }
        for i in 0..np {
            self.normals[i] = (1. / f64::from(normal_cnt[i])) * self.normals[i];
        }
        self.vicinity = vec![1; self.trias.len()];
        self.markedtrigs = vec![0; self.trias.len()];
        self.calcedgedataanglesnew = false;
        self.edgedatastored = false;
        if self.status == StlStatus::Error {
            return;
        }
        self.calc_edge_data();
        self.calc_edge_data_angles();
        self.clear_line_end_points();
        // CheckGeometryOverlapping only marks triangles for the STL doctor
    }

    /// `AddTriangle`: with bounding box, centroid and radius.
    fn add_triangle(&mut self, mut t: StlTriangle) {
        let p1 = self.point(t.pts[0]);
        let p2 = self.point(t.pts[1]);
        let p3 = self.point(t.pts[2]);
        let mut b = BBox::from_point(p1);
        b.add(&p2);
        b.add(&p3);
        t.bbox = b;
        t.center = netgen_gprim::point::center3(&p1, &p2, &p3);
        let r1 = dist(&p1, &t.center);
        let r2 = dist(&p2, &t.center);
        let r3 = dist(&p3, &t.center);
        t.rad = max2(max2(r1, r2), r3);
        self.trias.push(t);
    }

    /// The point at `p` within the tolerance, 0 if none or several
    /// (`GetPointNum`).
    pub fn point_num(&self, p: &Point3) -> i32 {
        let tol = Vec3::splat(self.pointtol);
        match &self.pointtree {
            Some(t) => {
                let found = t.get_intersecting(&(*p - tol), &(*p + tol));
                if found.len() == 1 {
                    found[0]
                } else {
                    0
                }
            }
            None => 0,
        }
    }

    /// Finds the topology edges and neighbouring triangles, checks topology
    /// and orientation, and sorts the neighbours around non-manifold edges
    /// (`FindNeighbourTrigs`).
    pub(crate) fn find_neighbour_trigs(&mut self) {
        let nt = self.nt();
        self.ht_topedges = HashMap::new();
        self.topedges.clear();
        for i in 1..=nt {
            for j in 1..=3 {
                let trig = self.triangle(i);
                let pi1 = trig.pnum_mod(j + 1);
                let pi2 = trig.pnum_mod(j + 2);
                let i2 = if pi1 < pi2 { (pi1, pi2) } else { (pi2, pi1) };
                if let Some(&enr) = self.ht_topedges.get(&i2) {
                    self.topedges[enr as usize - 1].trigs[1] = i;
                    let othertn = self.topedges[enr as usize - 1].trigs[0];
                    let t = self.triangle_mut(i);
                    t.nbtrigs[0][j as usize - 1] = othertn;
                    t.topedges[j as usize - 1] = enr;
                    let other = self.triangle_mut(othertn);
                    for k in 0..3 {
                        if other.topedges[k] == enr {
                            other.nbtrigs[0][k] = i;
                        }
                    }
                } else {
                    self.topedges.push(StlTopEdge::new(pi1, pi2, i, 0));
                    let enr = self.topedges.len() as i32;
                    self.ht_topedges.insert(i2, enr);
                    self.triangle_mut(i).topedges[j as usize - 1] = enr;
                }
            }
        }

        self.topology_ok = true;
        let ne = self.nte();
        for t in &mut self.trias {
            t.toperror = false;
        }
        for i in 1..=nt {
            for j in 1..=3 {
                let edge = *self.top_edge(self.triangle(i).edge_num(j));
                if edge.trigs[0] != i && edge.trigs[1] != i {
                    self.topology_ok = false;
                    self.triangle_mut(i).toperror = true;
                }
            }
        }
        if !self.surface {
            for i in 1..=ne {
                let edge = *self.top_edge(i);
                if edge.trigs[1] == 0 {
                    self.topology_ok = false;
                    self.triangle_mut(edge.trigs[0]).toperror = true;
                }
            }
        }
        if self.topology_ok {
            let mut ok = true;
            for i in 1..=nt {
                let t = self.triangle(i);
                for j in 1..=3 {
                    if t.nb_trig_num(j) != 0 && !t.is_neighbour_from(self.triangle(t.nb_trig_num(j))) {
                        ok = false;
                    }
                }
            }
            self.orientation_ok = ok;
        } else {
            self.orientation_ok = false;
        }
        self.status = if !self.topology_ok || !self.orientation_ok { StlStatus::Error } else { StlStatus::Good };

        let np = self.points.len();
        self.trigsperpoint = vec![Vec::new(); np];
        for i in 1..=nt {
            for j in 0..3 {
                let p = self.triangle(i).pts[j];
                self.trigsperpoint[p as usize - 1].push(i);
            }
        }
        self.topedgesperpoint = vec![Vec::new(); np];
        for i in 1..=ne {
            for j in 0..2 {
                let p = self.top_edge(i).pts[j];
                self.topedgesperpoint[p as usize - 1].push(i);
            }
        }

        // neighbours sorted by angle around each edge
        for ti in 1..=nt {
            for k in 0..3 {
                let trig = self.triangle(ti);
                let pi = trig.pts[k];
                let pi2 = trig.pts[(k + 1) % 3];
                let pi3 = trig.pts[(k + 2) % 3];
                let mut ve = self.point(pi2) - self.point(pi);
                ve.normalize();
                let mut vt = self.point(pi3) - self.point(pi);
                vt -= (vt * ve) * ve;
                vt.normalize();
                let mut vn = trig.geom_normal(&self.points);
                vn.normalize();
                let mut phimin = 10.0;
                let mut phimax = -1.0;
                let mut nb = trig.nbtrigs;
                for &ti2 in &self.trigsperpoint[pi as usize - 1] {
                    if ti == ti2 {
                        continue;
                    }
                    let trig2 = self.triangle(ti2);
                    if !trig2.pts.contains(&pi2) {
                        continue;
                    }
                    let mut pi4 = 0;
                    for l in 0..3 {
                        if trig2.pts[l] != pi && trig2.pts[l] != pi2 {
                            pi4 = trig2.pts[l];
                        }
                    }
                    let vt2 = self.point(pi4) - self.point(pi);
                    let mut phi = math::atan2(vt2 * vn, vt2 * vt);
                    if phi < 0.0 {
                        phi += 2.0 * std::f64::consts::PI;
                    }
                    if phi < phimin {
                        phimin = phi;
                        nb[0][(k + 2) % 3] = ti2;
                    }
                    if phi > phimax {
                        phimax = phi;
                        nb[1][(k + 2) % 3] = ti2;
                    }
                }
                self.triangle_mut(ti).nbtrigs = nb;
            }
        }

        self.neighbourtrigs = vec![Vec::new(); nt as usize];
        if self.status == StlStatus::Good {
            for i in 1..=nt {
                for k in 1..=3 {
                    let nb = self.triangle(i).nb_trig_num(k);
                    if nb != 0 {
                        self.neighbourtrigs[i as usize - 1].push(nb);
                    }
                }
            }
        } else {
            let mut wrongneighbourfound = 0;
            for i in 1..=nt {
                if self.terminate {
                    // upstream returns here, with the neighbour lists
                    // cleared and the topology not marked as changed
                    return;
                }
                for k in 0..3 {
                    let pk = self.triangle(i).pts[k];
                    for jj in 0..self.trigsperpoint[pk as usize - 1].len() {
                        let tr = self.trigsperpoint[pk as usize - 1][jj];
                        let (ti_, tr_) = (self.triangle(i), self.triangle(tr));
                        if i != tr && (ti_.is_neighbour_from(tr_) || ti_.is_wrong_neighbour_from(tr_)) {
                            if ti_.is_wrong_neighbour_from(tr_) {
                                wrongneighbourfound += 1;
                            }
                            if !self.neighbourtrigs[i as usize - 1].contains(&tr) {
                                self.neighbourtrigs[i as usize - 1].push(tr);
                            }
                        }
                    }
                }
            }
            if wrongneighbourfound > 0 {
                self.status = StlStatus::Error;
                self.terminate = true;
            }
        }
        // TopologyChanged
        self.calcedgedataanglesnew = true;
    }

    /// The triangle left of the oriented edge `p1 p2` (`GetLeftTrig`).
    pub fn left_trig(&self, p1: i32, p2: i32) -> i32 {
        for &t in &self.trigsperpoint[p1 as usize - 1] {
            if self.triangle(t).has_edge(p1, p2) {
                return t;
            }
        }
        0
    }

    /// The triangle right of the oriented edge `p1 p2` (`GetRightTrig`).
    pub fn right_trig(&self, p1: i32, p2: i32) -> i32 {
        self.left_trig(p2, p1)
    }

    /// The topology edge between the points, 0 if none (`GetTopEdgeNum`).
    pub fn top_edge_num(&self, pi1: i32, pi2: i32) -> i32 {
        let i2 = if pi1 < pi2 { (pi1, pi2) } else { (pi2, pi1) };
        self.ht_topedges.get(&i2).copied().unwrap_or(0)
    }

    /// Number of topology edges at point `pn` (`NTopEdgesPerPoint`).
    pub fn n_top_edges_per_point(&self, pn: i32) -> i32 {
        self.topedgesperpoint[pn as usize - 1].len() as i32
    }

    /// Topology edge `ei` (1-based) at point `pn` (`TopEdgePerPoint`).
    pub fn top_edge_per_point(&self, pn: i32, ei: i32) -> i32 {
        self.topedgesperpoint[pn as usize - 1][ei as usize - 1]
    }

    /// The neighbour of `trig` across the edge starting at its point
    /// `edgenum` (1-based) (`NeighbourTrigSorted`).
    pub fn neighbour_trig_sorted(&self, trig: i32, edgenum: i32) -> i32 {
        let psearch = self.triangle(trig).pnum(edgenum);
        for i in 1..=3 {
            let nb = self.neighbour_trig(trig, i);
            let (p1, _) = self.triangle(trig).neighbour_points(self.triangle(nb));
            if p1 == psearch {
                return nb;
            }
        }
        0
    }
}
