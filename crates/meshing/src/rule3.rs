//! Volume meshing rules (`vnetrule` in `ruler3.hpp`, `netrule3.cpp`, and
//! the rule parser of `parser3.cpp`).
//!
//! A rule maps a few faces of the front (in reference coordinates) to new
//! points, faces and elements. It is applicable if no other front point or
//! face enters its free zone, a convex region given per tolerance class.
//!
//! Coefficients of the rule files are read in single precision (`float`
//! upstream), and several intermediate values are `float` too; the port keeps
//! those roundings.

use netgen_gprim::{dist, Box3d, Point3, Vec3};
use netgen_mesh::cpp_io::{Istream, ParseError};
use netgen_mesh::ElementType;

use crate::index::RulePointIndex;
use crate::linalg::{vec_add, vec_scale, DenseMatrix};
use crate::mini::{MiniElement, MiniElement2d};

/// A face in rule numbering (`RuleElement2d`).
pub type RuleElement2d = MiniElement2d<RulePointIndex>;
/// A volume element in rule numbering (`RuleElement`).
pub type RuleElement = MiniElement<RulePointIndex>;

/// `INT_MAX / 10`
const NEAR_INF: i32 = i32::MAX / 10;

/// A volume meshing rule (`vnetrule`).
#[derive(Clone, Debug)]
pub struct VNetRule {
    quality: i32,
    name: String,
    points: Vec<Point3>,
    faces: Vec<RuleElement2d>,
    edges: Vec<[i32; 2]>,
    freezone: Vec<Point3>,
    freezonelimit: Vec<Point3>,
    freezonepi: Vec<i32>,
    freefaces: Vec<Vec<[i32; 3]>>,
    freesets: Vec<Vec<i32>>,
    transfreezone: Vec<Point3>,
    freeedges: Vec<Vec<[i32; 2]>>,
    delfaces: Vec<i32>,
    elements: Vec<RuleElement>,
    tolerances: Vec<f64>,
    oldutonewu: DenseMatrix,
    oldutofreezone: DenseMatrix,
    oldutofreezonelimit: DenseMatrix,
    freefaceinequ: Vec<DenseMatrix>,
    orientations: Vec<[RulePointIndex; 4]>,
    flags: Vec<u8>,
    fnearness: Vec<i32>,
    pnearness: Vec<i32>,
    maxpnearness: i32,
    noldp: usize,
    noldf: usize,
    /// Bounding box of the transformed free zone, enlarged.
    pub fzbox: Box3d,
}

fn rpi(is: &mut Istream<'_>) -> Result<RulePointIndex, ParseError> {
    Ok(RulePointIndex::from_nr1(is.int()?))
}

fn ch(is: &mut Istream<'_>) -> Result<u8, ParseError> {
    is.char().ok_or_else(|| is.error("unexpected end of rule"))
}

fn point(is: &mut Istream<'_>) -> Result<Point3, ParseError> {
    let x = is.double()?;
    ch(is)?;
    let y = is.double()?;
    ch(is)?;
    let z = is.double()?;
    ch(is)?;
    Ok(Point3::new(x, y, z))
}

/// `LoadVMatrixLine`: `{ f X1, f Y2, f P3, ... }` into row `line` (1-based)
/// of `m`; the opening brace is already consumed.
fn load_vmatrix_line(is: &mut Istream<'_>, m: &mut DenseMatrix, line: usize) -> Result<(), ParseError> {
    let mut c = ch(is)?;
    while c != b'}' {
        is.putback();
        let f = f64::from(is.float()?);
        c = ch(is)?;
        let pnum = is.int()? as usize;
        match c {
            b'x' | b'X' => m.set(line, 3 * pnum - 2, f),
            b'y' | b'Y' => m.set(line, 3 * pnum - 1, f),
            b'z' | b'Z' => m.set(line, 3 * pnum, f),
            b'p' | b'P' => {
                m.set(line, 3 * pnum - 2, f);
                m.set(line + 1, 3 * pnum - 1, f);
                m.set(line + 2, 3 * pnum, f);
            }
            _ => {}
        }
        c = ch(is)?;
        if c == b',' {
            c = ch(is)?;
        }
    }
    Ok(())
}

/// Reads `(a, b, c[, d])` after the opening parenthesis into a face.
fn face(is: &mut Istream<'_>, face: &mut RuleElement2d) -> Result<(), ParseError> {
    face.set_np(3);
    face[0] = rpi(is)?;
    ch(is)?;
    face[1] = rpi(is)?;
    ch(is)?;
    face[2] = rpi(is)?;
    if ch(is)? == b',' {
        face.set_np(4);
        face[3] = rpi(is)?;
        ch(is)?;
    }
    Ok(())
}

/// Skips to the `;` ending an entry and reads the next character.
fn skip_entry(is: &mut Istream<'_>) -> Result<u8, ParseError> {
    let mut c = ch(is)?;
    while c != b';' {
        c = ch(is)?;
    }
    ch(is)
}

impl VNetRule {
    fn empty() -> Self {
        Self {
            quality: 0,
            name: String::new(),
            points: Vec::new(),
            faces: Vec::new(),
            edges: Vec::new(),
            freezone: Vec::new(),
            freezonelimit: Vec::new(),
            freezonepi: Vec::new(),
            freefaces: Vec::new(),
            freesets: Vec::new(),
            transfreezone: Vec::new(),
            freeedges: Vec::new(),
            delfaces: Vec::new(),
            elements: Vec::new(),
            tolerances: Vec::new(),
            oldutonewu: DenseMatrix::default(),
            oldutofreezone: DenseMatrix::default(),
            oldutofreezonelimit: DenseMatrix::default(),
            freefaceinequ: Vec::new(),
            orientations: Vec::new(),
            flags: Vec::new(),
            fnearness: Vec::new(),
            pnearness: Vec::new(),
            maxpnearness: 0,
            noldp: 0,
            noldf: 0,
            fzbox: Box3d::default(),
        }
    }

    /// Reads one rule after its `rule` keyword, up to `endrule`
    /// (`vnetrule::LoadRule`), and derives the free zone, its faces and
    /// edges and the nearness tables.
    ///
    /// # Errors
    ///
    /// If the rule text is malformed.
    pub fn load(is: &mut Istream<'_>) -> Result<Self, ParseError> {
        let mut r = Self::empty();
        let mut tempoldutonewu = DenseMatrix::new(30, 20);
        let mut tfz = DenseMatrix::new(20, 20);
        let mut tfzl = DenseMatrix::new(20, 20);
        let mut f = RuleElement2d::new(3);

        is.get_until(b'"');
        is.get_char();
        r.name = is.get_until(b'"').to_owned();
        is.get_char();

        while let Some(buf) = is.word() {
            match buf {
                "quality" => r.quality = is.int()?,
                "flags" => {
                    let mut c = ch(is)?;
                    while c != b';' {
                        r.flags.push(c);
                        c = ch(is)?;
                    }
                }
                "mappoints" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        r.points.push(point(is)?);
                        r.noldp += 1;
                        r.tolerances.resize(r.noldp, 0.0);
                        let last = r.noldp - 1;
                        r.tolerances[last] = 1.0;
                        c = ch(is)?;
                        while c != b';' {
                            if c == b'{' {
                                r.tolerances[last] = is.double()?;
                                ch(is)?;
                            }
                            c = ch(is)?;
                        }
                        c = ch(is)?;
                    }
                    is.putback();
                }
                "mapfaces" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        face(is, &mut f)?;
                        r.faces.push(f);
                        r.noldf += 1;
                        c = ch(is)?;
                        while c != b';' {
                            if c == b'd' {
                                r.delfaces.push(r.noldf as i32);
                                ch(is)?;
                                ch(is)?;
                            }
                            c = ch(is)?;
                        }
                        c = ch(is)?;
                    }
                    is.putback();
                }
                "mapedges" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let e0 = is.int()?;
                        ch(is)?;
                        let e1 = is.int()?;
                        ch(is)?;
                        r.edges.push([e0, e1]);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "newpoints" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        r.points.push(point(is)?);
                        let row = 3 * (r.points.len() - r.noldp);
                        c = ch(is)?;
                        while c != b';' {
                            if c == b'{' {
                                load_vmatrix_line(is, &mut tempoldutonewu, row - 2)?;
                                ch(is)?;
                                load_vmatrix_line(is, &mut tempoldutonewu, row - 1)?;
                                ch(is)?;
                                load_vmatrix_line(is, &mut tempoldutonewu, row)?;
                            }
                            c = ch(is)?;
                        }
                        c = ch(is)?;
                    }
                    is.putback();
                }
                "newfaces" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        face(is, &mut f)?;
                        r.faces.push(f);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "freezone" => {
                    // explicit free zone points; their matrix rows are read
                    // but, like upstream, never used (tfz stays empty)
                    let mut tempoldutofreezone = DenseMatrix::new(30, 20);
                    let mut c = ch(is)?;
                    while c == b'(' {
                        r.freezone.push(point(is)?);
                        let row = 3 * r.freezone.len();
                        c = ch(is)?;
                        while c != b';' {
                            if c == b'{' {
                                load_vmatrix_line(is, &mut tempoldutofreezone, row - 2)?;
                                ch(is)?;
                                load_vmatrix_line(is, &mut tempoldutofreezone, row - 1)?;
                                ch(is)?;
                                load_vmatrix_line(is, &mut tempoldutofreezone, row)?;
                            }
                            c = ch(is)?;
                        }
                        c = ch(is)?;
                    }
                    is.putback();
                }
                "freezone2" | "freezonelimit" => {
                    let limit = buf == "freezonelimit";
                    let mut nfp = 0;
                    let mut c = ch(is)?;
                    let mut hm1 = DenseMatrix::new(3, 50);
                    while c == b'{' {
                        hm1.fill(0.0);
                        nfp += 1;
                        load_vmatrix_line(is, &mut hm1, 1)?;
                        let target = if limit { &mut tfzl } else { &mut tfz };
                        for i in 1..=r.points.len() {
                            target.set(nfp, i, hm1.get(1, 3 * i - 2));
                        }
                        let mut p = Point3::splat(0.0);
                        for (k, rp) in r.points.iter().enumerate() {
                            let w = hm1.get(1, 3 * (k + 1) - 2);
                            p[0] += w * rp[0];
                            p[1] += w * rp[1];
                            p[2] += w * rp[2];
                        }
                        if limit {
                            r.freezonelimit[nfp - 1] = p;
                        } else {
                            r.freezone.push(p);
                            r.freezonelimit.push(p);
                        }
                        while c != b';' {
                            c = ch(is)?;
                        }
                        c = ch(is)?;
                    }
                    if !limit {
                        tfzl = tfz.clone();
                    }
                    is.putback();
                }
                "freeset" => {
                    r.freesets.push(Vec::new());
                    let mut c = ch(is)?;
                    while c != b';' {
                        is.putback();
                        let i = is.int()?;
                        r.freesets.last_mut().unwrap_or_else(|| unreachable!()).push(i);
                        c = ch(is)?;
                    }
                }
                "elements" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let mut el = RuleElement::default();
                        el[0] = rpi(is)?;
                        c = ch(is)?;
                        let types = [
                            None,
                            None,
                            Some(ElementType::Tet),
                            Some(ElementType::Pyramid),
                            Some(ElementType::Prism),
                            Some(ElementType::Hex),
                            Some(ElementType::Hex),
                        ];
                        for (k, t) in types.iter().enumerate() {
                            if c != b',' {
                                break;
                            }
                            if let Some(t) = t {
                                el.set_typ(*t);
                            }
                            el[k + 1] = rpi(is)?;
                            c = ch(is)?;
                        }
                        r.elements.push(el);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "orientations" => {
                    let mut c = ch(is)?;
                    while c == b'(' {
                        let mut o = [RulePointIndex::INVALID; 4];
                        for v in &mut o {
                            *v = rpi(is)?;
                            ch(is)?;
                        }
                        r.orientations.push(o);
                        c = skip_entry(is)?;
                    }
                    is.putback();
                }
                "endrule" => break,
                // upstream reports unknown tokens and goes on
                _ => {}
            }
        }

        let np = r.points.len();
        let noldp = r.noldp;
        r.oldutonewu = DenseMatrix::new(3 * (np - noldp), 3 * noldp);
        for i in 1..=r.oldutonewu.height() {
            for j in 1..=r.oldutonewu.width() {
                r.oldutonewu.set(i, j, tempoldutonewu.get(i, j));
            }
        }

        let nfz = r.freezone.len();
        r.oldutofreezone = DenseMatrix::new(nfz, np);
        r.oldutofreezonelimit = DenseMatrix::new(nfz, np);
        for i in 1..=nfz {
            for j in 1..=np {
                // only non-zero entries are copied, so -0.0 becomes +0.0
                if tfz.get(i, j) != 0.0 {
                    r.oldutofreezone.set(i, j, tfz.get(i, j));
                }
                if tfzl.get(i, j) != 0.0 {
                    r.oldutofreezonelimit.set(i, j, tfzl.get(i, j));
                }
            }
        }

        r.freezonepi = vec![0; nfz];
        for i in 0..nfz {
            for pj in 0..noldp {
                if dist(&r.freezone[i], &r.points[pj]) < 1e-8 {
                    r.freezonepi[i] = pj as i32 + 1;
                }
            }
        }

        for el in &r.elements {
            if el.np() == 4 {
                r.orientations.push([el[0], el[1], el[2], el[3]]);
            }
            if el.np() == 5 {
                r.orientations.push([el[0], el[1], el[2], el[4]]);
                r.orientations.push([el[0], el[2], el[3], el[4]]);
            }
        }

        if r.freesets.is_empty() {
            r.freesets.push((1..=nfz as i32).collect());
        }

        if r.quality < 100 {
            let mut vp = vec![0.0; np];
            let mut vfp = vec![0.0; nfz];
            for i in 0..3 {
                for (pj, p) in r.points.iter().enumerate() {
                    vp[pj] = p[i];
                }
                r.oldutofreezone.mult(&vp, &mut vfp);
                for j in 0..nfz {
                    r.freezone[j][i] = vfp[j];
                }
            }
        }

        for freeset in &r.freesets {
            let mut freesetfaces = Vec::new();
            let n = freeset.len();
            for ii1 in 1..=n {
                for ii2 in 1..=n {
                    for ii3 in 1..=n {
                        if ii1 < ii2 && ii1 < ii3 && ii2 != ii3 {
                            let (i1, i2, i3) = (freeset[ii1 - 1], freeset[ii2 - 1], freeset[ii3 - 1]);
                            let fz = |i: i32| r.freezone[(i - 1) as usize];
                            let v1 = fz(i3) - fz(i1);
                            let v2 = fz(i2) - fz(i1);
                            let mut nv = v1.cross(&v2);
                            nv /= nv.length();
                            let mut ok = true;
                            for &i in freeset {
                                if i != i1 && i != i2 && i != i3 && (fz(i) - fz(i1)) * nv < 0.0 {
                                    ok = false;
                                }
                            }
                            if ok {
                                freesetfaces.push([i1, i2, i3]);
                            }
                        }
                    }
                }
            }
            r.freefaces.push(freesetfaces);
        }
        r.freefaceinequ = r.freefaces.iter().map(|ff| DenseMatrix::new(ff.len(), 4)).collect();

        r.compute_nearness();
        r.compute_free_edges();
        Ok(r)
    }

    fn compute_nearness(&mut self) {
        let noldp = self.noldp;
        let mut pn = vec![NEAR_INF; noldp];
        let at = |pn: &[i32], pi: RulePointIndex| pn[pi.idx().expect("invalid rule point")];
        for j in 1..=self.np_of(1) {
            pn[self.point_nr(1, j).idx().expect("invalid rule point")] = 0;
        }
        loop {
            let mut ok = true;
            for i in 1..=self.noldf {
                let mut minn = NEAR_INF;
                for j in 1..=self.np_of(i) {
                    minn = minn.min(at(&pn, self.point_nr(i, j)));
                }
                for j in 1..=self.np_of(i) {
                    let k = self.point_nr(i, j).idx().expect("invalid rule point");
                    if pn[k] > minn + 1 {
                        ok = false;
                        pn[k] = minn + 1;
                    }
                }
            }
            for e in &self.edges {
                let (a, b) = ((e[0] - 1) as usize, (e[1] - 1) as usize);
                if pn[a] > pn[b] + 1 {
                    ok = false;
                    pn[a] = pn[b] + 1;
                }
                if pn[b] > pn[a] + 1 {
                    ok = false;
                    pn[b] = pn[a] + 1;
                }
            }
            for el in &self.elements {
                if el.np() == 6 {
                    for j in 1..=3 {
                        let a = el.pnum(j).idx().expect("invalid rule point");
                        let b = el[j + 2].idx().expect("invalid rule point");
                        if pn[a] > pn[b] + 1 {
                            ok = false;
                            pn[a] = pn[b] + 1;
                        }
                        if pn[b] > pn[a] + 1 {
                            ok = false;
                            pn[b] = pn[a] + 1;
                        }
                    }
                }
            }
            if ok {
                break;
            }
        }
        self.maxpnearness = pn.iter().fold(0, |m, &v| if m > v { m } else { v });
        self.fnearness =
            (1..=self.noldf).map(|i| (1..=self.np_of(i)).map(|j| at(&pn, self.point_nr(i, j))).sum()).collect();
        self.pnearness = pn;
    }

    /// `NeighbourTrianglePoint`: if the triangles share an edge, the point of
    /// `t2` opposite to it (the last such match), else 0.
    fn neighbour_triangle_point(t1: &[i32; 3], t2: &[i32; 3]) -> i32 {
        let mut ret = 0;
        for i in 1..=3 {
            for j in 1..=3 {
                if (t1[i - 1] == t2[j - 1] && t1[i % 3] == t2[j % 3])
                    || (t1[i - 1] == t2[j % 3] && t1[i % 3] == t2[j - 1])
                {
                    ret = t2[(j + 1) % 3];
                }
            }
        }
        ret
    }

    fn compute_free_edges(&mut self) {
        let mut all = Vec::new();
        for ff in &self.freefaces {
            let mut freesetedges = Vec::new();
            for k in 1..=ff.len() {
                for l in k + 1..=ff.len() {
                    let mut ind = Self::neighbour_triangle_point(&ff[k - 1], &ff[l - 1]);
                    if ind == 0 {
                        continue;
                    }
                    let (f1, f2) = (ff[k - 1], ff[l - 1]);
                    let mut ed = [RulePointIndex::INVALID; 2];
                    for f11 in 0..3 {
                        for f12 in 0..3 {
                            if f11 != f12 {
                                for f21 in 0..3 {
                                    for f22 in 0..3 {
                                        if f1[f11] == f2[f21] && f1[f12] == f2[f22] {
                                            ed = [RulePointIndex::from_nr1(f1[f11]), RulePointIndex::from_nr1(f1[f12])];
                                        }
                                    }
                                }
                            }
                        }
                    }
                    for eli in 1..=self.noldf {
                        if self.np_of(eli) == 4 {
                            for elr in 1..=4 {
                                if self.point_nr_mod(eli, elr) == ed[0] && self.point_nr_mod(eli, elr + 2) == ed[1] {
                                    ind = 0;
                                }
                            }
                        }
                    }
                    if ind != 0 {
                        freesetedges.push([k as i32, ind]);
                    }
                }
            }
            all.push(freesetedges);
        }
        self.freeedges = all;
    }

    /// Checks the rule's topology: every point of a deleted or new face is
    /// used twice, and the deleted and new faces close up (`TestOk`).
    pub fn test_ok(&self) -> bool {
        let mut cntpused = vec![0; self.points.len()];
        let mut delf = vec![false; self.faces.len()];
        for &d in &self.delfaces {
            delf[(d - 1) as usize] = true;
        }
        for (i, f) in self.faces.iter().enumerate() {
            if delf[i] || i + 1 > self.noldf {
                for &p in f.pnums() {
                    cntpused[p.idx().expect("invalid rule point")] += 1;
                }
            }
        }
        if cntpused.iter().any(|&c| c > 0 && c < 2) {
            return false;
        }
        let mut edge1: Vec<RulePointIndex> = Vec::new();
        let mut edge2: Vec<RulePointIndex> = Vec::new();
        for (i, f) in self.faces.iter().enumerate() {
            for j in 1..=f.np() {
                let mut pi1 = RulePointIndex::INVALID;
                let mut pi2 = RulePointIndex::INVALID;
                if delf[i] {
                    pi1 = f.pnum_mod(j);
                    pi2 = f.pnum_mod(j + 1);
                }
                if i + 1 > self.noldf {
                    pi1 = f.pnum_mod(j + 1);
                    pi2 = f.pnum_mod(j);
                }
                if pi1.is_valid() {
                    let mut found = false;
                    let mut k = 0;
                    while k < edge1.len() {
                        if edge1[k] == pi1 && edge2[k] == pi2 {
                            found = true;
                            // ngcore's DeleteElement moves the last entry here
                            edge1.swap_remove(k);
                            edge2.swap_remove(k);
                        } else {
                            k += 1;
                        }
                    }
                    if !found {
                        edge1.push(pi2);
                        edge2.push(pi1);
                    }
                }
            }
        }
        edge1.is_empty()
    }

    // ---- accessors ----

    /// Name of the rule (`Name`).
    pub fn name(&self) -> &str {
        &self.name
    }
    /// Lowest quality class the rule is used for (`GetQuality`).
    pub fn quality(&self) -> i32 {
        self.quality
    }
    /// Number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.points.len()
    }
    /// Number of faces (`GetNF`).
    pub fn nf(&self) -> usize {
        self.faces.len()
    }
    /// Number of elements (`GetNE`).
    pub fn ne(&self) -> usize {
        self.elements.len()
    }
    /// Number of orientation checks (`GetNO`).
    pub fn no(&self) -> usize {
        self.orientations.len()
    }
    /// Number of map edges (`GetNEd`).
    pub fn ned(&self) -> usize {
        self.edges.len()
    }
    /// Number of mapped points (`GetNOldP`).
    pub fn noldp(&self) -> usize {
        self.noldp
    }
    /// Number of mapped faces (`GetNOldF`).
    pub fn noldf(&self) -> usize {
        self.noldf
    }
    /// Number of faces to delete (`GetNDelF`).
    pub fn ndelf(&self) -> usize {
        self.delfaces.len()
    }
    /// Topological distance of mapped face `fi` (1-based) to the base face
    /// (`GetFNearness`).
    pub fn fnearness(&self, fi: usize) -> i32 {
        self.fnearness[fi - 1]
    }
    /// Topological distance of mapped point `pi` to the base face
    /// (`GetPNearness`).
    pub fn pnearness(&self, pi: RulePointIndex) -> i32 {
        self.pnearness[pi.idx().expect("invalid rule point")]
    }
    /// Largest point nearness (`GetMaxPNearness`).
    pub fn max_pnearness(&self) -> i32 {
        self.maxpnearness
    }
    /// Reference coordinates of point `pi` (`GetPoint`).
    pub fn point(&self, pi: RulePointIndex) -> &Point3 {
        &self.points[pi.idx().expect("invalid rule point")]
    }
    /// Face `i`, 1-based (`GetFace`).
    pub fn face(&self, i: usize) -> &RuleElement2d {
        &self.faces[i - 1]
    }
    /// Element `i`, 1-based (`GetElement`).
    pub fn element(&self, i: usize) -> &RuleElement {
        &self.elements[i - 1]
    }
    /// Map edge `i`, 1-based (`GetEdge`).
    pub fn edge(&self, i: usize) -> [i32; 2] {
        self.edges[i - 1]
    }
    /// Face to delete `i`, 1-based (`GetDelFace`).
    pub fn del_face(&self, i: usize) -> i32 {
        self.delfaces[i - 1]
    }
    /// Is face `fn` deleted by the rule? (`IsDelFace`)
    pub fn is_del_face(&self, f: i32) -> bool {
        self.delfaces.contains(&f)
    }
    /// Number of points of face `fi`, 1-based (`GetNP(fn)`).
    pub fn np_of(&self, fi: usize) -> usize {
        self.faces[fi - 1].np()
    }
    /// Point `endp` (1-based) of face `fi` (`GetPointNr`).
    pub fn point_nr(&self, fi: usize, endp: usize) -> RulePointIndex {
        self.faces[fi - 1].pnum(endp)
    }
    /// Point `endp` (1-based, cyclic) of face `fi` (`GetPointNrMod`).
    pub fn point_nr_mod(&self, fi: usize, endp: usize) -> RulePointIndex {
        self.faces[fi - 1].pnum_mod(endp)
    }
    /// Orientation check `i`, 1-based (`GetOrientation`).
    pub fn orientation(&self, i: usize) -> [RulePointIndex; 4] {
        self.orientations[i - 1]
    }
    /// Does the rule carry flag `flag`? (`TestFlag`)
    pub fn test_flag(&self, flag: u8) -> bool {
        self.flags.contains(&flag)
    }
    /// Map from mapped-point deviations to new-point deviations
    /// (`GetOldUToNewU`).
    pub fn old_u_to_new_u(&self) -> &DenseMatrix {
        &self.oldutonewu
    }
    /// Tolerance factor of mapped point `pi` (`PointDistFactor`).
    pub fn point_dist_factor(&self, pi: RulePointIndex) -> f64 {
        self.tolerances[pi.idx().expect("invalid rule point")]
    }
    /// The transformed free zone (`GetTransFreeZone`).
    pub fn trans_free_zone(&self) -> &[Point3] {
        &self.transfreezone
    }
    /// Free zone points in reference coordinates.
    pub fn freezone(&self) -> &[Point3] {
        &self.freezone
    }
    /// Free zone points for tolerance class to infinity.
    pub fn freezonelimit(&self) -> &[Point3] {
        &self.freezonelimit
    }
    /// Rule point number (1-based) of each free zone point, 0 if none.
    pub fn freezonepi(&self) -> &[i32] {
        &self.freezonepi
    }
    /// The convex parts of the free zone, as free zone point numbers.
    pub fn freesets(&self) -> &[Vec<i32>] {
        &self.freesets
    }
    /// Faces of each convex part.
    pub fn freefaces(&self) -> &[Vec<[i32; 3]>] {
        &self.freefaces
    }
    /// Edges of each convex part: (face, opposite point).
    pub fn freeedges(&self) -> &[Vec<[i32; 2]>] {
        &self.freeedges
    }
    /// Point tolerances.
    pub fn tolerances(&self) -> &[f64] {
        &self.tolerances
    }
    /// Rule flags.
    pub fn flags(&self) -> &[u8] {
        &self.flags
    }
    /// The free zone matrix.
    pub fn old_u_to_free_zone(&self) -> &DenseMatrix {
        &self.oldutofreezone
    }
    /// The free zone matrix for tolerance class to infinity.
    pub fn old_u_to_free_zone_limit(&self) -> &DenseMatrix {
        &self.oldutofreezonelimit
    }
    /// The face inequalities of each convex part (after
    /// [`set_free_zone_transformation`](Self::set_free_zone_transformation)).
    pub fn free_face_inequalities(&self) -> &[DenseMatrix] {
        &self.freefaceinequ
    }
    /// The faces to delete (1-based).
    pub fn delfaces(&self) -> &[i32] {
        &self.delfaces
    }
    /// Map edges.
    pub fn edges(&self) -> &[[i32; 2]] {
        &self.edges
    }

    /// `tolerances[pi] * |p - point(pi)|^2`, with the differences rounded to
    /// `float` and the result returned as `float` (`CalcPointDist`).
    pub fn calc_point_dist(&self, pi: RulePointIndex, p: &Point3) -> f32 {
        let rp = self.point(pi);
        let dx = (p[0] - rp[0]) as f32;
        let dy = (p[1] - rp[1]) as f32;
        let dz = (p[2] - rp[2]) as f32;
        (self.point_dist_factor(pi) * f64::from(dx * dx + dy * dy + dz * dz)) as f32
    }

    /// Places the free zone for the mapped points `allp` (x, y, z per rule
    /// point) at tolerance class `tolclass`, between the free zone and its
    /// limit, and sets up the face inequalities (`SetFreeZoneTransformation`).
    pub fn set_free_zone_transformation(&mut self, allp: &[f64], tolclass: i32) {
        let lam1 = 1.0 / f64::from(2 * tolclass - 1);
        let lam2 = 1.0 - lam1;
        let np = self.points.len();
        let nfp = self.freezone.len();
        self.transfreezone.resize(nfp, Point3::default());
        let mut vp = vec![0.0; np];
        let mut vfp1 = vec![0.0; nfp];
        let mut vfp2 = vec![0.0; nfp];
        for i in 1..=3 {
            for j in 1..=np {
                vp[j - 1] = allp[i + 3 * j - 3 - 1];
            }
            self.oldutofreezone.mult(&vp, &mut vfp1);
            self.oldutofreezonelimit.mult(&vp, &mut vfp2);
            vec_scale(&mut vfp1, lam1);
            vec_add(&mut vfp1, lam2, &vfp2);
            for j in 0..nfp {
                self.transfreezone[j][i - 1] = vfp1[j];
            }
        }

        self.fzbox.set_point(&self.transfreezone[0]);
        for p in &self.transfreezone[1..] {
            self.fzbox.add_point(p);
        }
        self.fzbox.increase_rel(1e-8);

        for fs in 0..self.freesets.len() {
            let ineq = &mut self.freefaceinequ[fs];
            for (i, ti) in self.freefaces[fs].iter().enumerate() {
                let p1 = self.transfreezone[(ti[0] - 1) as usize];
                let p2 = self.transfreezone[(ti[1] - 1) as usize];
                let p3 = self.transfreezone[(ti[2] - 1) as usize];
                let v1: Vec3 = p2 - p1;
                let v2: Vec3 = p3 - p1;
                let n = v1.cross(&v2);
                let nl = n.length();
                if nl < 1e-10 {
                    // quirk kept from upstream: row 1, not row i
                    ineq.set(1, 1, 0.0);
                    ineq.set(1, 2, 0.0);
                    ineq.set(1, 3, 0.0);
                    ineq.set(1, 4, -1.0);
                } else {
                    let i = i + 1;
                    ineq.set(i, 1, n[0] / nl);
                    ineq.set(i, 2, n[1] / nl);
                    ineq.set(i, 3, n[2] / nl);
                    ineq.set(i, 4, -(p1[0] * n[0] + p1[1] * n[1] + p1[2] * n[2]) / nl);
                }
            }
        }
    }

    /// Is the transformed free zone convex? (`ConvexFreeZone`)
    pub fn convex_free_zone(&self) -> bool {
        let mut ret = true;
        for fs in 0..self.freesets.len() {
            let ineq = &self.freefaceinequ[fs];
            for e in &self.freeedges[fs] {
                let (j, k) = (e[0] as usize, e[1] as usize);
                let p = &self.transfreezone[k - 1];
                if ineq.get(j, 1) * p[0] + ineq.get(j, 2) * p[1] + ineq.get(j, 3) * p[2] + ineq.get(j, 4) > 0.0 {
                    ret = false;
                }
            }
        }
        ret
    }

    /// Is `p` strictly inside one convex part of the free zone?
    /// (`IsInFreeZone`)
    pub fn is_in_free_zone(&self, p: &Point3) -> bool {
        for fs in 0..self.freesets.len() {
            let ineq = &self.freefaceinequ[fs];
            let inthis = (1..=self.freefaces[fs].len())
                .all(|i| ineq.get(i, 1) * p[0] + ineq.get(i, 2) * p[1] + ineq.get(i, 3) * p[2] + ineq.get(i, 4) <= 0.0);
            if inthis {
                return true;
            }
        }
        false
    }

    /// Free zone point numbers of rule points `pi` (0 for none), restricted to
    /// free set `fs`.
    fn freeset_points<const N: usize>(&self, pi: &[i32; N]) -> [i32; N] {
        let mut pfi = [0; N];
        for i in 0..N {
            if pi[i] != 0 {
                for (j, &fp) in self.freezonepi.iter().enumerate() {
                    if fp == pi[i] {
                        pfi[i] = j as i32 + 1;
                    }
                }
            }
        }
        pfi
    }

    fn restrict_to_set<const N: usize>(&self, pfi: &[i32; N], fs: usize) -> [i32; N] {
        let mut pfi2 = [0; N];
        for i in 0..N {
            if self.freesets[fs].contains(&pfi[i]) {
                pfi2[i] = pfi[i];
            }
        }
        pfi2
    }

    /// Does the triangle enter the free zone? 1 yes, 0 no, -1 undecided
    /// (`IsTriangleInFreeZone`). `pi` are the rule point numbers (1-based, 0
    /// for none) the corners coincide with.
    pub fn is_triangle_in_free_zone(&self, p1: &Point3, p2: &Point3, p3: &Point3, pi: &[i32; 3], newone: bool) -> i32 {
        let pfi = self.freeset_points(pi);
        let mut cannot = 0;
        for fs in 0..self.freesets.len() {
            let pfi2 = self.restrict_to_set(&pfi, fs);
            match self.is_triangle_in_free_set(p1, p2, p3, fs, &pfi2, newone) {
                1 => return 1,
                -1 => cannot = -1,
                _ => {}
            }
        }
        cannot
    }

    /// Like [`is_triangle_in_free_zone`](Self::is_triangle_in_free_zone) for
    /// a quadrilateral (`IsQuadInFreeZone`).
    pub fn is_quad_in_free_zone(
        &self,
        p1: &Point3,
        p2: &Point3,
        p3: &Point3,
        p4: &Point3,
        pi: &[i32; 4],
        newone: bool,
    ) -> i32 {
        let pfi = self.freeset_points(pi);
        let mut cannot = 0;
        for fs in 0..self.freesets.len() {
            let pfi2 = self.restrict_to_set(&pfi, fs);
            match self.is_quad_in_free_set(p1, p2, p3, p4, fs, &pfi2, newone) {
                1 => return 1,
                -1 => cannot = -1,
                _ => {}
            }
        }
        cannot
    }

    fn is_quad_in_free_set(
        &self,
        p1: &Point3,
        p2: &Point3,
        p3: &Point3,
        p4: &Point3,
        fs: usize,
        pi: &[i32; 4],
        newone: bool,
    ) -> i32 {
        let cnt = pi.iter().filter(|&&p| p != 0).count();
        if cnt >= 3 {
            return 1;
        }
        let res = self.is_triangle_in_free_set(p1, p2, p3, fs, &[pi[0], pi[1], pi[2]], newone);
        if res != 0 {
            return res;
        }
        let res = self.is_triangle_in_free_set(p2, p3, p4, fs, &[pi[1], pi[2], pi[3]], newone);
        if res != 0 {
            return res;
        }
        let res = self.is_triangle_in_free_set(p3, p4, p1, fs, &[pi[2], pi[3], pi[0]], newone);
        if res != 0 {
            return res;
        }
        self.is_triangle_in_free_set(p4, p1, p2, fs, &[pi[3], pi[0], pi[1]], newone)
    }

    /// `IsTriangleInFreeSet`: 1 inside, 0 outside, -1 undecided (the
    /// minimization did not converge).
    fn is_triangle_in_free_set(
        &self,
        p1: &Point3,
        p2: &Point3,
        p3: &Point3,
        fs: usize,
        pi: &[i32; 3],
        newone: bool,
    ) -> i32 {
        let freesetfaces = &self.freefaces[fs];
        let ineq = &self.freefaceinequ[fs];
        let row = |i: usize| Vec3::new(ineq.get(i, 1), ineq.get(i, 2), ineq.get(i, 3));

        let mut cnt = pi.iter().filter(|&&p| p != 0).count();
        if !newone {
            cnt = 0;
        }

        if cnt == 1 {
            let mut upi = 0;
            let mut lpiu = 0;
            for i in 1..=3 {
                if pi[i - 1] != 0 {
                    upi = i;
                    lpiu = pi[i - 1];
                }
            }
            let (mut v1, mut v2): (Vec3, Vec3) = match upi {
                1 => (*p2 - *p1, *p3 - *p1),
                2 => (*p3 - *p2, *p1 - *p2),
                _ => (*p1 - *p3, *p2 - *p3),
            };
            v1 /= v1.length();
            v2 /= v2.length();
            let mut n = v1.cross(&v2);
            n /= n.length();

            for (i, f) in freesetfaces.iter().enumerate() {
                if f[0] == lpiu || f[1] == lpiu || f[2] == lpiu {
                    let a = row(i + 1);
                    let mut an = a.cross(&n);
                    let lan = an.length();
                    if lan < 1e-10 {
                        continue;
                    }
                    an /= lan;

                    let eps = 1e-10;
                    let av1 = a * v1;
                    let av2 = a * v2;
                    let inplane = av1.abs() <= eps && av2.abs() <= eps;
                    let out1 = !inplane && av1 > -eps;
                    let out2 = !inplane && av2 > -eps;
                    if out1 && out2 {
                        return 0;
                    }
                    if !out1 && !out2 {
                        continue;
                    }

                    let vii11 = v1 * v1;
                    let vii12 = v1 * v2;
                    let vii22 = v2 * v2;
                    let det = vii11 * vii22 - vii12 * vii12;
                    if det.abs() < 1e-10 {
                        continue;
                    }
                    let rs1 = an * v1;
                    let rs2 = an * v2;
                    let lambda1 = rs1 * vii22 - rs2 * vii12;
                    let lambda2 = rs2 * vii11 - rs1 * vii12;
                    if lambda1.abs() > lambda2.abs() {
                        if lambda1 < 0.0 {
                            an *= -1.0;
                        }
                    } else if lambda2 < 0.0 {
                        an *= -1.0;
                    }
                    if out1 {
                        v1 = an;
                    } else {
                        v2 = an;
                    }
                }
            }
            return 1;
        }

        if cnt == 2 {
            let mut pi1 = 0;
            let mut pi2 = 0;
            let mut pi3 = 0;
            for i in 1..=3 {
                if pi[i - 1] != 0 {
                    pi2 = pi1;
                    pi1 = pi[i - 1];
                } else {
                    pi3 = i;
                }
            }
            let trivec: Vec3 = match pi3 {
                1 => *p1 - *p2,
                2 => *p2 - *p3,
                _ => *p3 - *p2,
            };
            let mut lpi = vec![0; self.freezonepi.len()];
            lpi[(pi1 - 1) as usize] = 1;
            lpi[(pi2 - 1) as usize] = 1;
            let mut ff1 = 0;
            let mut ff2 = 0;
            for (i, f) in freesetfaces.iter().enumerate() {
                if lpi[(f[0] - 1) as usize] + lpi[(f[1] - 1) as usize] + lpi[(f[2] - 1) as usize] == 2 {
                    ff2 = ff1;
                    ff1 = i + 1;
                }
            }
            if ff2 == 0 {
                return 1;
            }
            let a1 = row(ff1);
            let a2 = row(ff2);
            let eps = 1e-10 * trivec.length();
            if (a1 * trivec) > eps || (a2 * trivec) > eps {
                return 0;
            }
            return 1;
        }

        if cnt == 3 {
            let mut lpi = vec![0; self.freezonepi.len()];
            for &p in pi {
                lpi[(p - 1) as usize] = 1;
            }
            for f in freesetfaces {
                if lpi[(f[0] - 1) as usize] + lpi[(f[1] - 1) as usize] + lpi[(f[2] - 1) as usize] == 3 {
                    return 0;
                }
            }
            return 1;
        }

        // no common points: is any point inside?
        let mut os = [false; 3];
        let mut activefaces = Vec::new();
        for i in 1..=freesetfaces.len() {
            let side = |p: &Point3| {
                ineq.get(i, 1) * p[0] + ineq.get(i, 2) * p[1] + ineq.get(i, 3) * p[2] + ineq.get(i, 4) > -1e-5
            };
            let hos = [side(p1), side(p2), side(p3)];
            if hos[0] && hos[1] && hos[2] {
                return 0;
            }
            for k in 0..3 {
                if hos[k] {
                    os[k] = true;
                }
            }
            if hos[0] || hos[1] || hos[2] {
                activefaces.push(i);
            }
        }
        if !os[0] || !os[1] || !os[2] {
            return 1;
        }

        let (v1x, v1y, v1z) = (p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]);
        let (v2x, v2y, v2z) = (p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]);
        let mut n = Vec3::new(v1y * v2z - v1z * v2y, v1z * v2x - v1x * v2z, v1x * v2y - v1y * v2x);
        n /= n.length();

        let mut allleft = true;
        let mut allright = true;
        for p in &self.transfreezone {
            if !(allleft || allright) {
                break;
            }
            let scal = ((p[0] - p1[0]) * n[0] + (p[1] - p1[1]) * n[1] + (p[2] - p1[2]) * n[2]) as f32;
            if scal > 1e-8 {
                allleft = false;
            }
            if scal < -1e-8 {
                allright = false;
            }
        }
        if allleft || allright {
            return 0;
        }

        let mut lam1 = 1.0 / 3.0;
        let mut lam2 = 1.0 / 3.0;
        let mut lam1old = lam1;
        let mut lam2old = lam2;
        let mut it = 0;
        let mut fold = 1e10;

        loop {
            it += 1;
            if it > 1000 {
                return -1;
            }
            if lam1 < 0.0 {
                lam1 = 0.0;
            }
            if lam2 < 0.0 {
                lam2 = 0.0;
            }
            if lam1 + lam2 > 1.0 {
                lam1 = 1.0 - lam2;
            }

            let hpx = p1[0] + lam1 * v1x + lam2 * v2x;
            let hpy = p1[1] + lam1 * v1y + lam2 * v2y;
            let hpz = p1[2] + lam1 * v1z + lam2 * v2z;

            let mut f = 0.0;
            let (mut h11, mut h12, mut h22, mut dflam1, mut dflam2) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let mut isin = true;
            for &ii in &activefaces {
                let mut hf = ineq.get(ii, 1) * hpx + ineq.get(ii, 2) * hpy + ineq.get(ii, 3) * hpz + ineq.get(ii, 4);
                if hf > -1e-7 {
                    isin = false;
                }
                hf += 1e-4;
                if hf > 0.0 {
                    f += hf * hf;
                    let v1n = ineq.get(ii, 1) * v1x + ineq.get(ii, 2) * v1y + ineq.get(ii, 3) * v1z;
                    let v2n = ineq.get(ii, 1) * v2x + ineq.get(ii, 2) * v2y + ineq.get(ii, 3) * v2z;
                    h11 += 2.0 * v1n * v1n;
                    h12 += 2.0 * v1n * v2n;
                    h22 += 2.0 * v2n * v2n;
                    dflam1 += 2.0 * hf * v1n;
                    dflam2 += 2.0 * hf * v2n;
                }
            }
            if isin {
                return 1;
            }

            if f >= fold {
                lam1 = 0.100000000000000 * lam1 + 0.9000000000000000 * lam1old;
                lam2 = 0.100000000000000 * lam2 + 0.9000000000000000 * lam2old;
            } else {
                lam1old = lam1;
                lam2old = lam2;
                fold = f;

                if f < 1e-9 {
                    return 1;
                }

                h11 += 1e-10;
                h22 += 1e-10;
                let mut c1 = -(h22 * dflam1 - h12 * dflam2) / (h11 * h22 - h12 * h12);
                let mut c2 = -(-h12 * dflam1 + h11 * dflam2) / (h11 * h22 - h12 * h12);
                let mut alpha = 1.0;

                let act1 = lam1 <= 1e-6 && c1 <= 0.0;
                let act2 = lam2 <= 1e-6 && c2 <= 0.0;
                let act3 = lam1 + lam2 >= 1.0 - 1e-6 && c1 + c2 >= 0.0;

                if (act1 && act2) || (act1 && act3) || (act2 && act3) {
                    return 0;
                }
                if act1 {
                    c1 = 0.0;
                    c2 = -dflam2 / h22;
                }
                if act2 {
                    c1 = -dflam1 / h11;
                    c2 = 0.0;
                }
                if act3 {
                    c1 = -(dflam1 - dflam2) / (h11 + h22 - 2.0 * h12);
                    c2 = -c1;
                }

                if f > 100.0 * (c1 * c1 + c2 * c2).sqrt() {
                    return 0;
                }

                if lam1 + alpha * c1 < 0.0 && !act1 {
                    alpha = -lam1 / c1;
                }
                if lam2 + alpha * c2 < 0.0 && !act2 {
                    alpha = -lam2 / c2;
                }
                if lam1 + lam2 + alpha * (c1 + c2) > 1.0 && !act3 {
                    alpha = (1.0 - lam1 - lam2) / (c1 + c2);
                }

                lam1 += alpha * c1;
                lam2 += alpha * c2;
            }
        }
    }
}

/// Reads a rule file (`Meshing3::LoadRules`): the rules and the `tolfak`
/// setting (1 if absent).
///
/// # Errors
///
/// If a rule is malformed or fails its topology check (upstream exits).
pub fn load_rules(text: &str) -> Result<(Vec<VNetRule>, f64), ParseError> {
    let is = &mut Istream::new(text);
    let mut rules = Vec::new();
    let mut tolfak = 1.0;
    while let Some(buf) = is.word() {
        match buf {
            "rule" => {
                let rule = VNetRule::load(is)?;
                if !rule.test_ok() {
                    return Err(is.error(format!("rule {} ({}) not ok", rules.len(), rule.name())));
                }
                rules.push(rule);
            }
            "tolfak" => tolfak = is.double()?,
            _ => {}
        }
    }
    Ok((rules, tolfak))
}

/// The built-in volume rule sets (`rules/*.rls`).
pub mod builtin {
    /// Tetrahedra (`tetrules`).
    pub const TETRULES: &str = include_str!("../rules/tetrules.rls");
    /// Prisms (`prismrules2`).
    pub const PRISMRULES2: &str = include_str!("../rules/prismrules2.rls");
    /// Pyramids (`pyramidrules`).
    pub const PYRAMIDRULES: &str = include_str!("../rules/pyramidrules.rls");
    /// Pyramids connecting to triangles (`pyramidrules2`).
    pub const PYRAMIDRULES2: &str = include_str!("../rules/pyramidrules2.rls");
    /// Hexahedra (`hexrules`).
    pub const HEXRULES: &str = include_str!("../rules/hexrules.rls");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builtin_rules_parse() {
        for text in
            [builtin::TETRULES, builtin::PRISMRULES2, builtin::PYRAMIDRULES, builtin::PYRAMIDRULES2, builtin::HEXRULES]
        {
            let (rules, _) = load_rules(text).expect("rules parse");
            assert!(!rules.is_empty());
        }
        let (rules, tolfak) = load_rules(builtin::TETRULES).unwrap();
        assert_eq!(tolfak, 0.5);
        assert_eq!(rules[0].name(), "Free Tetrahedron");
        assert_eq!(rules[0].noldp(), 3);
        assert_eq!(rules[0].np(), 4);
        assert_eq!(rules[0].ne(), 1);
    }
}
