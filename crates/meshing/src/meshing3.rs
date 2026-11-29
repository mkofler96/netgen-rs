//! Advancing front volume meshing (`Meshing3` in `meshing3.hpp` /
//! `meshing3.cpp`, rule application `Meshing3::ApplyRules` in
//! `ruler3.cpp`).
//!
//! The front starts from boundary faces. Each step picks a face, collects
//! its neighbourhood, transforms it to reference coordinates and tries every
//! rule in every rotation of the face; the applicable rule with the best
//! element quality is applied: new points, elements and faces are added and
//! the covered faces removed.
//!
//! Several error measures are `float` upstream (`err`, `minerr`, `teterr`,
//! `minteterr`); the port keeps that precision.

use netgen_gprim::geom3d::ReferenceTransform;
use netgen_gprim::math::cbrt;
use netgen_gprim::point::center3;
use netgen_gprim::{dist, dist2, max2, Box3d, Point3, Vec3};
use netgen_mesh::cpp_io::ParseError;
use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::{Element, Element2d, ElementType, Mesh, PointIndex};

use crate::adfront3::{AdFront3, FrontElement2d, LocalFace};
use crate::findip::find_inner_point;
use crate::index::{Front3PointIndex, LocalPointIndex, RulePointIndex};
use crate::mini::MiniElement;
use crate::params::MeshingParameters;
use crate::rule3::{load_rules, VNetRule};

/// A volume element in local numbering (`LocalElement`).
pub type LocalElement = MiniElement<LocalPointIndex>;

/// Outcome of [`Meshing3::generate_mesh`] (`MESHING3_RESULT`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Meshing3Result {
    /// The front is empty (`MESHING3_OK`).
    Ok,
    /// Gave up (`MESHING3_GIVEUP`).
    GiveUp,
    /// Stopped with faces left (`MESHING3_NEGVOL`, upstream's catch-all).
    NegVol,
    /// Too many outer steps (`MESHING3_OUTERSTEPSEXCEEDED`).
    OuterStepsExceeded,
    /// Terminated (`MESHING3_TERMINATE`).
    Terminate,
    /// Bad surface mesh (`MESHING3_BADSURFACEMESH`).
    BadSurfaceMesh,
}

/// Statistics of a meshing run (`MeshingStat3d`).
#[derive(Clone, Copy, Debug)]
struct MeshingStat3d {
    cntsucc: i32,
    cnttrials: i32,
    cntelem: i32,
    qualclass: i32,
    vol0: f64,
    vol: f64,
}

/// `INT_MAX / 10`
const NEAR_INF: i32 = i32::MAX / 10;

#[inline]
fn li(pi: LocalPointIndex) -> usize {
    pi.idx().expect("invalid local point")
}

#[inline]
fn ri(pi: RulePointIndex) -> usize {
    pi.idx().expect("invalid rule point")
}

fn sorted(a: i32, b: i32) -> [i32; 2] {
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

/// `TetBadnessFromPoints`: `cbrt(l^3 / vol) / 12` with `l` the sum of the
/// edge lengths, `1e10` for (nearly) inverted tets.
fn tet_badness_from_points(p1: &Point3, p2: &Point3, p3: &Point3, p4: &Point3) -> f64 {
    let v1: Vec3 = *p2 - *p1;
    let v2: Vec3 = *p3 - *p1;
    let v3: Vec3 = *p4 - *p1;
    let vol = -(v1.cross(&v2) * v3);
    if vol < 1e-8 {
        return 1e10;
    }
    let l4 = dist(p2, p3);
    let l5 = dist(p2, p4);
    let l6 = dist(p3, p4);
    let l = v1.length() + v2.length() + v3.length() + l4 + l5 + l6;
    cbrt(l * l * l / vol) / 12.0
}

/// `CalcElementBadness`: tets directly, pyramids by the better of the two
/// splits into tets, everything else 0.
fn calc_element_badness(points: &[Point3], elem: &LocalElement) -> f64 {
    let p = |i: usize| &points[li(elem[i])];
    match elem.np() {
        4 => tet_badness_from_points(p(0), p(1), p(2), p(3)),
        5 => {
            // std::max / std::min
            let mx = |a: f64, b: f64| if a < b { b } else { a };
            let mn = |a: f64, b: f64| if b < a { b } else { a };
            let split_a =
                mx(tet_badness_from_points(p(0), p(1), p(2), p(4)), tet_badness_from_points(p(0), p(2), p(3), p(4)));
            let split_b =
                mx(tet_badness_from_points(p(0), p(1), p(3), p(4)), tet_badness_from_points(p(1), p(2), p(3), p(4)));
            mn(split_a, split_b)
        }
        _ => 0.0,
    }
}

/// The volume mesher (`Meshing3`).
#[derive(Clone, Debug)]
pub struct Meshing3 {
    adfront: AdFront3,
    rules: Vec<VNetRule>,
    ruleused: Vec<i32>,
    canuse: Vec<i32>,
    foundmap: Vec<i32>,
    tolfak: f64,
    glob2front: Vec<Front3PointIndex>,
}

impl Meshing3 {
    /// A mesher with the rules of `rules` (a `.rls` text, see
    /// [`crate::rule3::builtin`]) (`Meshing3(const char ** rulep)`).
    ///
    /// # Errors
    ///
    /// If the rules do not parse or fail their check (upstream exits).
    pub fn new(rules: &str) -> Result<Self, ParseError> {
        let (rules, tolfak) = load_rules(rules)?;
        let n = rules.len();
        Ok(Self {
            adfront: AdFront3::new(),
            rules,
            ruleused: vec![0; n],
            canuse: vec![0; n],
            foundmap: vec![0; n],
            tolfak,
            glob2front: Vec::new(),
        })
    }

    /// The front.
    pub fn front(&self) -> &AdFront3 {
        &self.adfront
    }

    /// The front, mutable.
    pub fn front_mut(&mut self) -> &mut AdFront3 {
        &mut self.adfront
    }

    /// How often each rule was used.
    pub fn rule_used(&self) -> &[i32] {
        &self.ruleused
    }

    /// Adds mesh point `globind` at `p` to the front (`AddPoint`).
    pub fn add_point(&mut self, p: Point3, globind: PointIndex) -> Front3PointIndex {
        let fpi = self.adfront.add_point(p, globind);
        let g = globind.idx().expect("invalid mesh point");
        if g >= self.glob2front.len() {
            self.glob2front.resize(g + 1, Front3PointIndex::INVALID);
        }
        self.glob2front[g] = fpi;
        fpi
    }

    /// Adds a boundary face given in mesh point numbers (`AddBoundaryElement`).
    pub fn add_boundary_element(&mut self, elem: &Element2d) {
        let mut mini = FrontElement2d::new(elem.np());
        for j in 0..elem.np() {
            mini[j] = self.glob2front[elem[j].idx().expect("invalid point")];
        }
        self.adfront.add_face(mini);
    }

    /// Requires an element edge between two mesh points (`AddConnectedPair`).
    pub fn add_connected_pair(&mut self, pair: [PointIndex; 2]) {
        let g = |p: PointIndex| self.glob2front[p.idx().expect("invalid point")];
        let fp = [g(pair[0]), g(pair[1])];
        self.adfront.add_connected_pair(fp);
    }

    /// Meshes the region enclosed by the front, adding points and volume
    /// elements to `mesh` (`GenerateMesh`). The mesh size comes from
    /// `mesh`'s mesh size function.
    pub fn generate_mesh(&mut self, mesh: &mut Mesh, mp: &MeshingParameters) -> Meshing3Result {
        let mut locpoints: Vec<Point3> = Vec::new();
        let mut locfaces: Vec<LocalFace> = Vec::new();
        let mut pindex: Vec<Front3PointIndex> = Vec::new();
        let mut allowpoint: Vec<i32> = Vec::new();
        let mut findex: Vec<i32> = Vec::new();
        let mut plainpoints: Vec<Point3> = Vec::new();
        let mut delfaces: Vec<i32> = Vec::new();
        let mut locelements: Vec<LocalElement> = Vec::new();
        let mut inp = Point3::splat(0.0);
        let mut err: f32 = 0.0;
        let mut locfacesplit = 0;
        let uselocalh = mp.uselocalh;

        let mut stat = MeshingStat3d { cntsucc: 0, cnttrials: 0, cntelem: 0, qualclass: 0, vol0: 1.0, vol: 0.0 };

        let mut grouppoints: Vec<Point3> = Vec::new();
        let mut groupfaces: Vec<LocalFace> = Vec::new();
        let mut grouppindex: Vec<Front3PointIndex> = Vec::new();
        let mut groupfindex: Vec<i32> = Vec::new();

        let mut tempnewpoints: Vec<Point3> = Vec::new();
        let mut tempnewfaces: Vec<LocalFace> = Vec::new();
        let mut tempdelfaces: Vec<i32> = Vec::new();
        let mut templocelements: Vec<LocalElement> = Vec::new();

        self.adfront.set_start_front(mp.baseelnp);
        stat.vol0 = self.adfront.volume();
        stat.qualclass = 1;

        loop {
            if mp.baseelnp == 0 && self.adfront.is_empty() {
                break;
            }
            if mp.baseelnp != 0 && self.adfront.is_empty_np(mp.baseelnp) {
                break;
            }

            locpoints.clear();
            locfaces.clear();
            locelements.clear();
            pindex.clear();
            findex.clear();
            let mut connectedpairs = ClosedHashTable::<[i32; 2], i32>::new(100);

            let baseelem = self.adfront.select_base_element();
            if mp.baseelnp != 0 && self.adfront.face(baseelem).np() != mp.baseelnp {
                self.adfront.increment_class(baseelem);
                continue;
            }

            let bel = *self.adfront.face(baseelem);
            let p1 = *self.adfront.point(bel[0]);
            let p2 = *self.adfront.point(bel[1]);
            let p3 = *self.adfront.point(bel[2]);
            let pmid = center3(&p1, &p2, &p3);
            let his = (dist(&p1, &p2) + dist(&p1, &p3) + dist(&p2, &p3)) / 3.0;
            let mut hshould = mesh.get_h(pmid, 1);
            if bel.np() == 4 {
                hshould = max2(his, hshould);
            }
            let hmax = if his > hshould { his } else { hshould };
            let hinner = hmax * f64::from(1 + stat.qualclass);
            let houter = hmax * f64::from(1 + 2 * stat.qualclass);

            stat.qualclass = self.adfront.get_locals(
                baseelem,
                &mut locpoints,
                &mut locfaces,
                &mut pindex,
                &mut findex,
                &mut connectedpairs,
                houter as f32,
                hinner as f32,
                &mut locfacesplit,
            );

            stat.vol = self.adfront.volume();
            if stat.vol < 0.0 {
                break;
            }

            let oldnp = locpoints.len();
            let oldnf = locfaces.len();

            allowpoint.clear();
            allowpoint.resize(locpoints.len(), 2);
            if uselocalh && stat.qualclass <= 3 {
                for (i, lp) in locpoints.iter().enumerate() {
                    allowpoint[i] = if mesh.get_h(*lp, 1) > 0.4 * hshould / f64::from(mp.sloppy) { 2 } else { 1 };
                }
            }

            if stat.qualclass >= mp.starshapeclass && mp.baseelnp != 4 {
                grouppoints.clear();
                groupfaces.clear();
                grouppindex.clear();
                groupfindex.clear();
                self.adfront.get_group(
                    findex[0],
                    &mut grouppoints,
                    &mut groupfaces,
                    &mut grouppindex,
                    &mut groupfindex,
                );
                let onlytri = groupfaces.iter().all(|f| f.np() == 3);
                let mut star = false;
                if onlytri && groupfaces.len() as i32 <= 20 + 2 * stat.qualclass {
                    let tris: Vec<[Point3; 3]> =
                        groupfaces.iter().map(|f| std::array::from_fn(|j| grouppoints[li(f[j])])).collect();
                    let (found_ip, p) = find_inner_point(&tris);
                    inp = p;
                    star = found_ip && !self.adfront.point_inside_group(&grouppindex, &groupfaces);
                }
                if star {
                    for &gfi in &groupfindex {
                        self.adfront.delete_face(gfi);
                    }
                    let mut newel = Element::new(ElementType::Tet).unwrap_or_else(|_| unreachable!());
                    let npi = mesh.add_point(inp);
                    newel[3] = npi;
                    for f in &groupfaces {
                        for j in 0..3 {
                            newel[j] = self.adfront.global_index(grouppindex[li(f[j])]);
                        }
                        mesh.add_volume_element(newel);
                    }
                    continue;
                }
            }

            let mut hasfound = 0;
            let mut minerr: f32 = 1e6;
            let mut impossible = true;

            for rotind in 1..=locfaces[0].np() {
                let f0 = locfaces[0];
                let third = if f0.np() == 3 { 3 } else { 4 };
                let trans = ReferenceTransform::new(
                    &locpoints[li(f0.pnum_mod(1 + rotind))],
                    &locpoints[li(f0.pnum_mod(2 + rotind))],
                    &locpoints[li(f0.pnum_mod(third + rotind))],
                    hshould,
                );
                plainpoints.clear();
                plainpoints.extend(locpoints.iter().map(|p| trans.to_plain(p)));
                for (i, pp) in plainpoints.iter().enumerate() {
                    if pp[2] > 0.0 {
                        allowpoint[i] = 0;
                    }
                }

                stat.cnttrials += 1;

                let mut found = self.apply_rules(
                    &mut plainpoints,
                    &allowpoint,
                    &mut locfaces,
                    locfacesplit,
                    &connectedpairs,
                    &mut locelements,
                    &mut delfaces,
                    stat.qualclass,
                    f64::from(mp.sloppy),
                    rotind,
                    &mut err,
                );

                if found >= 0 {
                    impossible = false;
                }
                if found < 0 {
                    found = 0;
                }
                if found != 0 {
                    stat.cntsucc += 1;
                }

                locpoints.truncate(plainpoints.len());
                for i in oldnp..plainpoints.len() {
                    let p = trans.from_plain(&plainpoints[i]);
                    if i < locpoints.len() {
                        locpoints[i] = p;
                    } else {
                        locpoints.push(p);
                    }
                }

                // avoid meshing from large to small mesh size
                if uselocalh && found != 0 && stat.qualclass <= 3 {
                    for el in &locelements {
                        let mut pmin = locpoints[li(el[0])];
                        let mut pmax = pmin;
                        for j in 2..=4 {
                            let hp = locpoints[li(el.pnum(j))];
                            pmin.set_to_min(&hp);
                            pmax.set_to_max(&hp);
                        }
                        if mesh.get_min_h(pmin, pmax, 1) < 0.4 * hshould / f64::from(mp.sloppy) {
                            found = 0;
                        }
                    }
                }
                if found != 0 {
                    for el in &locelements {
                        for j in 0..4 {
                            if dist(&locpoints[li(el[j])], &pmid) > hinner {
                                found = 0;
                            }
                        }
                    }
                }

                if found != 0 {
                    self.ruleused[(found - 1) as usize] += 1;
                }

                if found != 0 && (hasfound == 0 || err < minerr) {
                    hasfound = found;
                    minerr = err;
                    tempnewpoints.clear();
                    tempnewpoints.extend_from_slice(&locpoints[oldnp..]);
                    tempnewfaces.clear();
                    tempnewfaces.extend_from_slice(&locfaces[oldnf..]);
                    tempdelfaces.clear();
                    tempdelfaces.extend_from_slice(&delfaces);
                    templocelements.clear();
                    templocelements.extend_from_slice(&locelements);
                }

                locpoints.truncate(oldnp);
                locfaces.truncate(oldnf);
                delfaces.clear();
                locelements.clear();
            }

            if hasfound != 0 {
                locpoints.extend_from_slice(&tempnewpoints);
                locfaces.extend_from_slice(&tempnewfaces);
                delfaces.extend_from_slice(&tempdelfaces);
                locelements.extend_from_slice(&templocelements);

                pindex.resize(locpoints.len(), Front3PointIndex::INVALID);
                for i in oldnp..locpoints.len() {
                    let globind = mesh.add_point(locpoints[i]);
                    pindex[i] = self.adfront.add_point(locpoints[i], globind);
                }

                for locel in &locelements {
                    let mut el = Element::new(locel.typ()).unwrap_or_else(|_| unreachable!());
                    for j in 0..locel.np() {
                        el[j] = self.adfront.global_index(pindex[li(locel[j])]);
                    }
                    mesh.add_volume_element(el);
                    stat.cntelem += 1;
                }

                for lf in &locfaces[oldnf..] {
                    let mut frontface = FrontElement2d::new(lf.np());
                    for j in 0..lf.np() {
                        frontface[j] = pindex[li(lf[j])];
                    }
                    self.adfront.add_face(frontface);
                }

                for &d in &delfaces {
                    self.adfront.delete_face(findex[(d - 1) as usize]);
                }
            } else {
                self.adfront.increment_class(findex[0]);
                if impossible && mp.check_impossible {
                    for _ in 0..100 {
                        self.adfront.increment_class(findex[0]);
                    }
                }
            }

            locelements.clear();
            delfaces.clear();

            if stat.qualclass >= mp.giveuptol {
                break;
            }
        }

        if mp.baseelnp == 0 && self.adfront.is_empty() {
            return Meshing3Result::Ok;
        }
        if mp.baseelnp != 0 && self.adfront.is_empty_np(mp.baseelnp) {
            return Meshing3Result::Ok;
        }
        Meshing3Result::NegVol
    }

    /// Tries all rules on the local environment in reference coordinates
    /// (`ApplyRules`). On success returns the 1-based rule number and appends
    /// the new points, faces, faces to delete and elements; returns 0 if no
    /// rule fits and -1 if none can at any quality class. `retminerr` gets
    /// the point tolerance of this class (not the rule's error, like
    /// upstream).
    #[allow(clippy::too_many_arguments)]
    fn apply_rules(
        &mut self,
        lpoints: &mut Vec<Point3>,
        allowpoint: &[i32],
        lfaces: &mut Vec<LocalFace>,
        lfacesplit: usize,
        connectedpairs: &ClosedHashTable<[i32; 2], i32>,
        elements: &mut Vec<LocalElement>,
        delfaces: &mut Vec<i32>,
        tolerance: i32,
        sloppy: f64,
        rotind1: usize,
        retminerr: &mut f32,
    ) -> i32 {
        delfaces.clear();
        elements.clear();

        // topological distance of faces and points to the base face
        let mut pnearness = vec![NEAR_INF; lpoints.len()];
        let mut fnearness = vec![0; lfacesplit];
        for &pi in lfaces[0].pnums() {
            pnearness[li(pi)] = 0;
        }
        for _ in 0..2 {
            for hface in &lfaces[..lfacesplit] {
                let mut minn = i32::MAX - 1;
                for &pi in hface.pnums() {
                    let hi = pnearness[li(pi)];
                    if hi < minn {
                        minn = hi;
                    }
                }
                if minn < NEAR_INF {
                    for &pi in hface.pnums() {
                        if pnearness[li(pi)] > minn + 1 {
                            pnearness[li(pi)] = minn + 1;
                        }
                    }
                }
            }
            for ([e1, e2], _) in connectedpairs.iter() {
                let (e1, e2) = (e1 as usize, e2 as usize);
                if pnearness[e1] > pnearness[e2] + 1 {
                    pnearness[e1] = pnearness[e2] + 1;
                }
                if pnearness[e2] > pnearness[e1] + 1 {
                    pnearness[e2] = pnearness[e1] + 1;
                }
            }
        }
        for i in 0..lfacesplit {
            fnearness[i] = lfaces[i].pnums().iter().map(|&pi| pnearness[li(pi)]).sum();
        }

        // bounding boxes of the faces
        let triboxes: Vec<Box3d> = lfaces
            .iter()
            .map(|face| {
                let mut b = Box3d::from_point(&lpoints[li(face[0])]);
                for j in 1..face.np() {
                    b.add_point(&lpoints[li(face[j])]);
                }
                b
            })
            .collect();

        let useedges = self.rules.iter().any(|r| r.ned() > 0);
        let mut ledges = ClosedHashTable::<[i32; 2], i32>::new(100);
        if useedges {
            ledges.set_size(5 * lfacesplit);
            for face in &lfaces[..lfacesplit] {
                let mut newp = face[face.np() - 1];
                for k in 0..face.np() {
                    let oldp = newp;
                    newp = face[k];
                    ledges.set(sorted(oldp.nr0(), newp.nr0()), 1);
                }
            }
        }

        let mut pused = vec![0i32; lpoints.len()];
        let mut fused = vec![false; lfaces.len()];
        let mut pmap: Vec<LocalPointIndex> = Vec::new();
        let mut pfixed: Vec<bool> = Vec::new();
        let mut fmapi: Vec<i32> = Vec::new();
        let mut fmapr: Vec<usize> = Vec::new();

        let mut tempnewpoints: Vec<Point3> = Vec::new();
        let mut tempnewfaces: Vec<LocalFace> = Vec::new();
        let mut tempdelfaces: Vec<i32> = Vec::new();
        let mut tempelements: Vec<LocalElement> = Vec::new();

        let mut found = 0;
        let minerr: f32 = (self.tolfak * f64::from(tolerance) * f64::from(tolerance)) as f32;
        let mut minteterr: f32 = (sloppy * f64::from(tolerance)) as f32;
        let mut impossible = true;

        for rim in 0..self.rules.len() {
            let rule = &mut self.rules[rim];
            if rule.np_of(1) != lfaces[0].np() {
                continue;
            }
            if rule.quality() > tolerance {
                if rule.quality() < 100 {
                    impossible = false;
                }
                continue;
            }

            pmap.clear();
            pmap.resize(rule.np(), LocalPointIndex::INVALID);
            fmapi.clear();
            fmapi.resize(rule.nf(), 0);
            fmapr.clear();
            fmapr.extend((1..=rule.nf()).map(|i| rule.np_of(i)));
            fused.fill(false);
            pused.fill(0);

            fused[0] = true;
            fmapi[0] = 1;
            fmapr[0] = rotind1;
            for j in 1..=lfaces[0].np() {
                let locpi = lfaces[0].pnum_mod(j + rotind1);
                pmap[ri(rule.point_nr(1, j))] = locpi;
                pused[li(locpi)] += 1;
            }

            let noldf = rule.noldf();
            let noldp = rule.noldp();
            let mut nfok = 2;
            while nfok >= 2 {
                if nfok <= noldf {
                    // not all faces mapped
                    let mut ok = false;
                    let mut locfi = fmapi[nfok - 1] as usize;
                    let mut locfr = fmapr[nfok - 1];
                    let actfnp = rule.np_of(nfok);

                    while !ok {
                        locfr += 1;
                        if locfr == actfnp + 1 {
                            locfr = 1;
                            locfi += 1;
                            if locfi > lfacesplit {
                                break;
                            }
                        }
                        if fnearness[locfi - 1] > rule.fnearness(nfok)
                            || fused[locfi - 1]
                            || actfnp != lfaces[locfi - 1].np()
                        {
                            // face not feasible in any rotation
                            locfr = actfnp;
                        } else {
                            ok = true;
                            let locface = &lfaces[locfi - 1];
                            // reference point already mapped differently?
                            for j in 1..=actfnp {
                                if !ok {
                                    break;
                                }
                                let locpi = pmap[ri(rule.point_nr(nfok, j))];
                                if locpi.is_valid() && locpi != locface.pnum_mod(j + locfr) {
                                    ok = false;
                                }
                            }
                            // local point already used or outside tolerance?
                            for j in 1..=actfnp {
                                if !ok {
                                    break;
                                }
                                let refpi = rule.point_nr(nfok, j);
                                if !pmap[ri(refpi)].is_valid() {
                                    let locpi = locface.pnum_mod(j + locfr);
                                    if pused[li(locpi)] != 0 {
                                        ok = false;
                                    } else {
                                        let lp = &lpoints[li(locpi)];
                                        let rp = rule.point(refpi);
                                        if dist2(lp, rp) * rule.point_dist_factor(refpi) > f64::from(minerr) {
                                            impossible = false;
                                            ok = false;
                                        }
                                    }
                                }
                            }
                        }
                    }

                    if ok {
                        // map face nfok
                        fmapi[nfok - 1] = locfi as i32;
                        fmapr[nfok - 1] = locfr;
                        fused[locfi - 1] = true;
                        let locface = lfaces[locfi - 1];
                        for j in 1..=rule.np_of(nfok) {
                            let locpi = locface.pnum_mod(j + locfr);
                            pmap[ri(rule.point_nr(nfok, j))] = locpi;
                            pused[li(locpi)] += 1;
                        }
                        nfok += 1;
                    } else {
                        // backtrack one face
                        fmapi[nfok - 1] = 0;
                        fmapr[nfok - 1] = rule.np_of(nfok);
                        nfok -= 1;
                        fused[(fmapi[nfok - 1] - 1) as usize] = false;
                        for j in 1..=rule.np_of(nfok) {
                            let refpi = rule.point_nr(nfok, j);
                            let lp = li(pmap[ri(refpi)]);
                            pused[lp] -= 1;
                            if pused[lp] == 0 {
                                pmap[ri(refpi)].invalidate();
                            }
                        }
                    }
                } else {
                    // all faces mapped, now map the isolated points
                    let mut npok: i32 = 0;
                    let mut incnpok = true;
                    pfixed.clear();
                    pfixed.extend(pmap.iter().map(|p| p.is_valid()));

                    while npok >= 0 {
                        if (npok as usize) < noldp {
                            let np_ = npok as usize;
                            if pfixed[np_] {
                                if incnpok {
                                    npok += 1;
                                } else {
                                    npok -= 1;
                                }
                            } else {
                                let mut locpi = pmap[np_];
                                let mut ok = false;
                                if locpi.is_valid() {
                                    pused[li(locpi)] -= 1;
                                }
                                while !ok && locpi.nr0() < lpoints.len() as i32 - 1 {
                                    ok = true;
                                    locpi = locpi.next();
                                    let l = li(locpi);
                                    if pused[l] != 0 || pnearness[l] > rule.pnearness(RulePointIndex::from_usize(np_)) {
                                        ok = false;
                                    } else if allowpoint[l] != 2 {
                                        ok = false;
                                        if allowpoint[l] == 1 {
                                            impossible = false;
                                        }
                                    } else {
                                        let rp = RulePointIndex::from_usize(np_);
                                        if dist2(&lpoints[l], rule.point(rp)) * rule.point_dist_factor(rp)
                                            > f64::from(minerr)
                                        {
                                            ok = false;
                                            impossible = false;
                                        }
                                    }
                                }
                                if ok {
                                    pmap[np_] = locpi;
                                    pused[li(locpi)] += 1;
                                    npok += 1;
                                    incnpok = true;
                                } else {
                                    pmap[np_].invalidate();
                                    npok -= 1;
                                    incnpok = false;
                                }
                            }
                        } else {
                            // all points mapped
                            let mut ok = true;

                            // check map edges
                            for i in 1..=rule.ned() {
                                let e = rule.edge(i);
                                let a = pmap[(e[0] - 1) as usize].nr0();
                                let b = pmap[(e[1] - 1) as usize].nr0();
                                if !ledges.contains(&sorted(a, b)) {
                                    ok = false;
                                }
                            }

                            // check prism and pyramid edges
                            for i in 1..=rule.ne() {
                                let el = *rule.element(i);
                                let pm = |r: RulePointIndex| pmap[ri(r)].nr0();
                                if el.typ() == ElementType::Prism {
                                    for j in 1..=3 {
                                        if !connectedpairs.contains(&sorted(pm(el.pnum(j)), pm(el[j + 2]))) {
                                            ok = false;
                                        }
                                    }
                                }
                                if el.typ() == ElementType::Pyramid {
                                    for j in 1..=2 {
                                        let in2 = if j == 1 {
                                            sorted(pm(el[1]), pm(el[2]))
                                        } else {
                                            sorted(pm(el[0]), pm(el[3]))
                                        };
                                        if !connectedpairs.contains(&in2) {
                                            ok = false;
                                        }
                                    }
                                }
                            }

                            for i in noldf + 1..=rule.nf() {
                                fmapi[i - 1] = 0;
                            }
                            if ok {
                                self.foundmap[rim] += 1;
                            }

                            // deviation of existing points
                            let np = rule.np();
                            let mut oldu = vec![0.0; 3 * noldp];
                            let mut newu = vec![0.0; 3 * (np - noldp)];
                            let mut allp = vec![0.0; 3 * np];
                            for pi in 0..noldp {
                                let lp = lpoints[li(pmap[pi])];
                                let rp = *rule.point(RulePointIndex::from_usize(pi));
                                let i = pi + 1;
                                oldu[3 * i - 3] = lp[0] - rp[0];
                                oldu[3 * i - 2] = lp[1] - rp[1];
                                oldu[3 * i - 1] = lp[2] - rp[2];
                                allp[3 * i - 3] = lp[0];
                                allp[3 * i - 2] = lp[1];
                                allp[3 * i - 1] = lp[2];
                            }
                            if np > noldp {
                                newu = vec![0.0; rule.old_u_to_new_u().height()];
                                rule.old_u_to_new_u().mult(&oldu, &mut newu);
                            }
                            let idiff = 3 * noldp;
                            for pi in noldp..np {
                                let rp = *rule.point(RulePointIndex::from_usize(pi));
                                let i = pi + 1;
                                allp[3 * i - 3] = rp[0] + newu[3 * i - 3 - idiff];
                                allp[3 * i - 2] = rp[1] + newu[3 * i - 2 - idiff];
                                allp[3 * i - 1] = rp[2] + newu[3 * i - 1 - idiff];
                            }

                            rule.set_free_zone_transformation(&allp, tolerance + sloppy as i32);
                            if !rule.convex_free_zone() {
                                ok = false;
                            }

                            // check free zone: points
                            for (i, lp) in lpoints.iter().enumerate() {
                                if pused[i] == 0 && rule.fzbox.contains(lp) && rule.is_in_free_zone(lp) {
                                    ok = false;
                                    break;
                                }
                            }

                            // check free zone: faces
                            let mut i = 1;
                            while i <= lfaces.len() && ok {
                                if !fused[i - 1] {
                                    let lfacei = lfaces[i - 1];
                                    let triin = if !triboxes[i - 1].intersects(&rule.fzbox) {
                                        0
                                    } else {
                                        let mut lpi = [0i32; 4];
                                        for l in 0..lfacei.np() {
                                            let pi = lfacei[l];
                                            let mut lpii = 0;
                                            for pj in 0..noldp {
                                                if pmap[pj] == pi {
                                                    lpii = pj as i32 + 1;
                                                }
                                            }
                                            lpi[l] = lpii;
                                        }
                                        let lp = |k: usize| &lpoints[li(lfacei[k])];
                                        if lfacei.np() == 3 {
                                            rule.is_triangle_in_free_zone(
                                                lp(0),
                                                lp(1),
                                                lp(2),
                                                &[lpi[0], lpi[1], lpi[2]],
                                                true,
                                            )
                                        } else {
                                            rule.is_quad_in_free_zone(lp(0), lp(1), lp(2), lp(3), &lpi, true)
                                        }
                                    };
                                    if triin == -1 {
                                        ok = false;
                                    }
                                    if triin == 1 {
                                        // a new face of the rule may coincide with this one
                                        let mut hc = false;
                                        for k in noldf + 1..=rule.nf() {
                                            let (a, b, c) =
                                                (rule.point_nr(k, 1), rule.point_nr(k, 2), rule.point_nr(k, 3));
                                            let lim = noldp as i32;
                                            if a.nr0() < lim && b.nr0() < lim && c.nr0() < lim {
                                                for j in 1..=3 {
                                                    if lfacei.pnum_mod(j) == pmap[ri(a)]
                                                        && lfacei.pnum_mod(j + 1) == pmap[ri(c)]
                                                        && lfacei.pnum_mod(j + 2) == pmap[ri(b)]
                                                    {
                                                        fmapi[k - 1] = i as i32;
                                                        hc = true;
                                                    }
                                                }
                                            }
                                        }
                                        if !hc {
                                            ok = false;
                                        }
                                    }
                                }
                                i += 1;
                            }

                            if ok {
                                let mut err: f32 = 0.0;
                                for pi in 0..noldp {
                                    let hf = f64::from(
                                        rule.calc_point_dist(RulePointIndex::from_usize(pi), &lpoints[li(pmap[pi])]),
                                    );
                                    if hf > f64::from(err) {
                                        err = hf as f32;
                                    }
                                }
                                let _ = err;

                                // set new points
                                let noldlp = lpoints.len();
                                let noldlf = lfaces.len();
                                for pi in noldp..np {
                                    let mut npt = *rule.point(RulePointIndex::from_usize(pi));
                                    let i = pi + 1;
                                    npt[0] += newu[3 * (i - noldp) - 3];
                                    npt[1] += newu[3 * (i - noldp) - 2];
                                    npt[2] += newu[3 * (i - noldp) - 1];
                                    lpoints.push(npt);
                                    pmap[pi] = LocalPointIndex::from_usize(lpoints.len() - 1);
                                }

                                // set new faces
                                for i in noldf + 1..=rule.nf() {
                                    if fmapi[i - 1] == 0 {
                                        let mut nface = LocalFace::new(rule.np_of(i));
                                        for j in 1..=nface.np() {
                                            nface[j - 1] = pmap[ri(rule.point_nr(i, j))];
                                        }
                                        lfaces.push(nface);
                                    }
                                }

                                // delete old faces
                                for i in 1..=rule.ndelf() {
                                    delfaces.push(fmapi[(rule.del_face(i) - 1) as usize]);
                                }
                                for i in noldf + 1..=rule.nf() {
                                    if fmapi[i - 1] != 0 {
                                        delfaces.push(fmapi[i - 1]);
                                        fmapi[i - 1] = 0;
                                    }
                                }

                                // check orientation
                                let mut i = 1;
                                while i <= rule.no() && ok {
                                    let fouri = rule.orientation(i);
                                    let q = |k: usize| lpoints[li(pmap[ri(fouri[k])])];
                                    let v1: Vec3 = q(1) - q(0);
                                    let v2: Vec3 = q(2) - q(0);
                                    let v3: Vec3 = q(3) - q(0);
                                    let n = v1.cross(&v2);
                                    if n * v3 >= -1e-9 {
                                        ok = false;
                                    }
                                    i += 1;
                                }

                                // new points in free zone?
                                for pi in noldp..np {
                                    if ok && !rule.is_in_free_zone(&lpoints[li(pmap[pi])]) {
                                        ok = false;
                                    }
                                }

                                // insert new elements
                                for i in 1..=rule.ne() {
                                    let rel = *rule.element(i);
                                    let mut el = LocalElement::default();
                                    el.set_typ(rel.typ());
                                    for j in 0..rel.np() {
                                        el[j] = pmap[ri(rel[j])];
                                    }
                                    elements.push(el);
                                }

                                // element badness
                                let mut teterr: f32 = 0.0;
                                for el in elements.iter() {
                                    let hf = calc_element_badness(lpoints, el);
                                    if hf > f64::from(teterr) {
                                        teterr = hf as f32;
                                    }
                                }

                                // compare edge lengths
                                if rule.test_flag(b'l') {
                                    let mut oldlen = 0.0;
                                    let mut newlen = 0.0;
                                    for i in 1..=rule.ndelf() {
                                        let face = *rule.face(rule.del_face(i) as usize);
                                        for j in 1..=3 {
                                            oldlen += dist(
                                                &lpoints[li(pmap[ri(face.pnum_mod(j))])],
                                                &lpoints[li(pmap[ri(face.pnum_mod(j + 1))])],
                                            );
                                        }
                                    }
                                    for i in noldf + 1..=rule.nf() {
                                        let face = *rule.face(i);
                                        for j in 1..=3 {
                                            newlen += dist(
                                                &lpoints[li(pmap[ri(face.pnum_mod(j))])],
                                                &lpoints[li(pmap[ri(face.pnum_mod(j + 1))])],
                                            );
                                        }
                                    }
                                    if oldlen < newlen {
                                        ok = false;
                                    }
                                }

                                if ok && teterr < tolerance as f32 {
                                    self.canuse[rim] += 1;
                                }

                                if teterr > minteterr {
                                    impossible = false;
                                }

                                if ok && teterr < minteterr {
                                    found = rim as i32 + 1;
                                    minteterr = teterr;
                                    tempnewpoints.clear();
                                    tempnewpoints.extend_from_slice(&lpoints[noldlp..]);
                                    tempnewfaces.clear();
                                    tempnewfaces.extend_from_slice(&lfaces[noldlf..]);
                                    tempdelfaces.clear();
                                    tempdelfaces.extend_from_slice(delfaces);
                                    tempelements.clear();
                                    tempelements.extend_from_slice(elements);
                                }

                                lpoints.truncate(noldlp);
                                lfaces.truncate(noldlf);
                                delfaces.clear();
                                elements.clear();
                            }

                            npok = noldp as i32 - 1;
                            incnpok = false;
                        }
                    }

                    nfok = noldf;
                    for j in 1..=rule.np_of(nfok) {
                        let refpi = rule.point_nr(nfok, j);
                        let lp = li(pmap[ri(refpi)]);
                        pused[lp] -= 1;
                        if pused[lp] == 0 {
                            pmap[ri(refpi)].invalidate();
                        }
                    }
                }
            }
        }

        if found != 0 {
            lpoints.extend_from_slice(&tempnewpoints);
            for f in &tempnewfaces {
                if f[0].is_valid() {
                    lfaces.push(*f);
                }
            }
            delfaces.extend_from_slice(&tempdelfaces);
            elements.extend_from_slice(&tempelements);
        }

        *retminerr = minerr;
        if impossible && found == 0 {
            return -1;
        }
        found
    }
}
