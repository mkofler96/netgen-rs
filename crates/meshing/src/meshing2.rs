//! Surface mesh generation by advancing front (`Meshing2` in
//! `meshing2.hpp` / `meshing2.cpp`, `ApplyRules` of `ruler2.cpp`).
//!
//! Each step takes the front line with the smallest class, maps its local
//! environment into the plane tangent to the surface, finds the best
//! fitting rule and maps the new points back onto the surface.
//!
//! The port is upstream's base class: the chart is the whole face and the
//! local plane comes from the geometry's normals; derived classes' charts
//! plug in through [`Meshing2Chart`]. With `mp.quad` it meshes with the
//! quad rules, rating the candidates by their Jacobian badness. Not ported
//! yet: the other virtual functions of derived classes
//! (`BelongsToActiveChart`, `GetChartBoundary`, ...).

use netgen_gprim::geomtest3d::local_coordinates;
use netgen_gprim::point::center2;
use netgen_gprim::point::cw;
use netgen_gprim::{dist, dist2, max2, Box3d, BoxTree, Point2, Point3, Vec2, Vec3};
use netgen_mesh::{
    Element2d, ElementType, FaceRegionIndex, Mesh, PointGeomInfo, PointIndex, PointType, SurfaceElementIndex,
};

use crate::adfront2::{AdFront2, Locals, MultiPointGeomInfo};
use crate::geometry::SurfaceGeometry;
use crate::index::{Front2PointIndex, LocalPointIndex, RulePointIndex};
use crate::mini::MiniElement2d;
use crate::params::MeshingParameters;
use crate::rule2::{builtin, load_rules2, NetRule};

/// Result of [`Meshing2::generate_mesh`] (`MESHING2_RESULT`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Meshing2Result {
    /// The front is closed (`MESHING2_OK`).
    Ok,
    /// Gave up with an open front (`MESHING2_GIVEUP`).
    GiveUp,
}

type LocalElement = MiniElement2d<LocalPointIndex>;

#[inline]
fn lpi(i: LocalPointIndex) -> usize {
    i.idx().expect("invalid local point")
}

#[inline]
fn rp(i: RulePointIndex) -> usize {
    i.idx().expect("invalid rule point")
}

/// Shape and size badness of a triangle in the plane (`CalcElementBadness`).
fn calc_element_badness(points: &[Point2], elem: &LocalElement) -> f64 {
    let c = 3.0_f64.sqrt() / 36.0;
    let v12: Vec2 = points[lpi(elem[1])] - points[lpi(elem[0])];
    let v13: Vec2 = points[lpi(elem[2])] - points[lpi(elem[0])];
    let v23: Vec2 = points[lpi(elem[2])] - points[lpi(elem[1])];
    let l12 = v12.length();
    let l13 = v13.length();
    let l23 = v23.length();
    let cir = l12 + l13 + l23;
    let area = 0.5 * (v12[0] * v13[1] - v12[1] * v13[0]);
    if area < 1e-6 {
        return 1e8;
    }
    10.0 * (c * cir * cir / area - 1.0) + 1.0 / l12 + l12 + 1.0 / l13 + l13 + 1.0 / l23 + l23 - 6.0
}

/// The Jacobian badness of a local triangle or quad (`CalcJacobianBadness`
/// of `ruler2.cpp`, through `Element2d::CalcJacobianBadness`).
fn calc_jacobian_badness(elem: &LocalElement, points: &[Point2]) -> f64 {
    let pts: Vec<[f64; 2]> = (0..elem.np())
        .map(|j| {
            let p = points[lpi(elem[j])];
            [p[0], p[1]]
        })
        .collect();
    netgen_mesh::jacobian_badness_2d(&pts)
}

/// The chart failed for the current base line: upstream's
/// `SingularMatrixException` / `UVBoundsException`, which end the meshing of
/// the face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChartError;

/// The local 2D chart of surface meshing: the virtual transformation
/// functions of `Meshing2` that derived classes override.
pub trait Meshing2Chart {
    /// Sets up the chart for the base line `p1 p2` (`DefineTransformation`).
    fn define_transformation(
        &mut self,
        p1: Point3,
        p2: Point3,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> Result<(), ChartError>;
    /// Chart coordinates in units of `h`, and the zone (-1: the surface
    /// faces away) (`TransformToPlain`).
    fn transform_to_plain(&self, locpoint: &Point3, geominfo: &MultiPointGeomInfo, h: f64) -> (Point2, i32);
    /// The surface point of chart point `plainpoint`, updating `gi`
    /// (`TransformFromPlain`).
    fn transform_from_plain(&self, plainpoint: &Point2, gi: &mut PointGeomInfo, h: f64) -> Point3;

    /// [`transform_from_plain`](Self::transform_from_plain) with upstream's
    /// error flag: `true` if the point could not be mapped back.
    fn try_transform_from_plain(&self, plainpoint: &Point2, gi: &mut PointGeomInfo, h: f64) -> (Point3, bool) {
        (self.transform_from_plain(plainpoint, gi, h), false)
    }

    /// The mesh size at `p` given the size `gh` of the mesh size tree
    /// (`CalcLocalH`).
    fn calc_local_h(&self, _p: &Point3, gh: f64) -> f64 {
        gh
    }

    /// Whether the inner end `endpoint` (1 or 2) of a line leaving the chart
    /// lies on it (`IsLineVertexOnChart`).
    fn is_line_vertex_on_chart(&self, _p1: &Point3, _p2: &Point3, _endpoint: usize, _gi: &PointGeomInfo) -> bool {
        true
    }

    /// The boundary of the current chart in chart coordinates, its 3D
    /// points, and lines between them (1-based) (`GetChartBoundary`).
    fn chart_boundary(&self, _h: f64) -> (Vec<Point2>, Vec<Point3>, Vec<[usize; 2]>) {
        (Vec::new(), Vec::new(), Vec::new())
    }

    /// Picks the geometry information valid in the current chart; `true`
    /// if there is none (`ChooseChartPointGeomInfo`).
    fn choose_chart_point_geom_info(&self, mpgi: &MultiPointGeomInfo, pgi: &mut PointGeomInfo) -> bool {
        *pgi = mpgi.0.first().copied().unwrap_or_default();
        false
    }

    /// Computes the geometry information of `p`; `true` on failure
    /// (`ComputePointGeomInfo`).
    fn compute_point_geom_info(&self, _p: &Point3, gi: &mut PointGeomInfo) -> bool {
        gi.trignum = 1;
        false
    }

    /// Whether a mesh point belongs to the current chart
    /// (`BelongsToActiveChart`).
    fn belongs_to_active_chart(&self, _p: &Point3, _gi: &PointGeomInfo) -> bool {
        true
    }
}

/// Upstream's base class chart: the plane tangent to the surface at the
/// base line, with normals and projection from the geometry.
pub struct TangentPlaneChart<'g> {
    geo: &'g dyn SurfaceGeometry,
    ex: Vec3,
    ey: Vec3,
    ez: Vec3,
    p1: Point3,
}

impl<'g> TangentPlaneChart<'g> {
    /// The chart for `geo`.
    pub fn new(geo: &'g dyn SurfaceGeometry) -> Self {
        Self { geo, ex: Vec3::splat(0.0), ey: Vec3::splat(0.0), ez: Vec3::splat(0.0), p1: Point3::default() }
    }
}

impl Meshing2Chart for TangentPlaneChart<'_> {
    fn define_transformation(
        &mut self,
        p1: Point3,
        p2: Point3,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> Result<(), ChartError> {
        self.p1 = p1;
        let n1 = self.geo.normal(gi1.trignum, &p1, Some(gi1));
        let n2 = self.geo.normal(gi2.trignum, &p2, Some(gi2));
        self.ez = 0.5 * (n1 + n2);
        self.ez.normalize();
        self.ex = (p2 - p1).normalized();
        self.ez -= (self.ez * self.ex) * self.ex;
        self.ez.normalize();
        self.ey = self.ez.cross(&self.ex);
        Ok(())
    }

    fn transform_to_plain(&self, locpoint: &Point3, geominfo: &MultiPointGeomInfo, h: f64) -> (Point2, i32) {
        let gi = geominfo.0.first().copied().unwrap_or_default();
        let n = self.geo.normal(gi.trignum, locpoint, Some(&gi));
        let p1p: Vec3 = *locpoint - self.p1;
        let pp = Point2::new((p1p * self.ex) / h, (p1p * self.ey) / h);
        (pp, if n * self.ez < 0.0 { -1 } else { 0 })
    }

    fn transform_from_plain(&self, plainpoint: &Point2, gi: &mut PointGeomInfo, h: f64) -> Point3 {
        let mut locpoint = self.p1 + (h * plainpoint[0]) * self.ex + (h * plainpoint[1]) * self.ey;
        if !self.geo.project_point_gi(gi.trignum, &mut locpoint, gi) {
            *gi = self.geo.project_point(gi.trignum, &mut locpoint);
        }
        locpoint
    }
}

/// The surface mesher (`Meshing2`).
pub struct Meshing2<'g> {
    pub(crate) adfront: AdFront2,
    glob2front: Vec<Front2PointIndex>,
    rules: Vec<NetRule>,
    ruleused: Vec<i32>,
    canuse: Vec<i32>,
    foundmap: Vec<i32>,
    boundingbox: Box3d,
    maxarea: f64,
    /// Give up once the front has grown this much beyond its start
    /// (a front that cannot close keeps growing without covering area).
    limit_front_growth: bool,
    chart: Box<dyn Meshing2Chart + 'g>,
}

impl<'g> Meshing2<'g> {
    /// A mesher for points in `bbox` with the built-in triangle rules, or
    /// the quad rules for `mp.quad` (`Meshing2(geo, mp, boundingbox)`).
    pub fn new(geo: &'g dyn SurfaceGeometry, mp: &MeshingParameters, bbox: &Box3d) -> Self {
        Self::with_chart(Box::new(TangentPlaneChart::new(geo)), mp, bbox)
    }

    /// A mesher with its own chart (a derived class upstream).
    pub fn with_chart(chart: Box<dyn Meshing2Chart + 'g>, mp: &MeshingParameters, bbox: &Box3d) -> Self {
        let rules = if mp.quad {
            load_rules2(builtin::QUADRULES).expect("built-in quad rules")
        } else {
            load_rules2(builtin::TRIARULES).expect("built-in triangle rules")
        };
        Self {
            adfront: AdFront2::new(bbox),
            glob2front: Vec::new(),
            rules,
            ruleused: Vec::new(),
            canuse: Vec::new(),
            foundmap: Vec::new(),
            boundingbox: *bbox,
            maxarea: -1.0,
            limit_front_growth: false,
            chart,
        }
    }

    /// Gives up once the new elements cover more than `amaxarea`
    /// (`SetMaxArea`); off for values <= 0.
    pub fn set_max_area(&mut self, amaxarea: f64) {
        self.maxarea = amaxarea;
    }

    /// Gives up once the front holds more than ten times its starting
    /// lines plus 1000: a front that cannot close (a bad chart) otherwise
    /// grows for hours. Not upstream; off by default.
    pub fn limit_front_growth(&mut self, on: bool) {
        self.limit_front_growth = on;
    }

    /// The front.
    pub fn front(&self) -> &AdFront2 {
        &self.adfront
    }

    /// Adds a front point for mesh point `globind` (`AddPoint`).
    pub fn add_point(
        &mut self,
        p: Point3,
        globind: PointIndex,
        mgi: Option<&MultiPointGeomInfo>,
        pointonsurface: bool,
    ) -> Front2PointIndex {
        let fpi = self.adfront.add_point(p, globind, mgi, pointonsurface);
        let g = globind.idx().expect("invalid mesh point");
        if g >= self.glob2front.len() {
            self.glob2front.resize(g + 1, Front2PointIndex::INVALID);
        }
        self.glob2front[g] = fpi;
        fpi
    }

    /// The mesh point of front point `pi` (`GetGlobalIndex`).
    pub fn global_index(&self, pi: Front2PointIndex) -> PointIndex {
        self.adfront.global_index(pi)
    }

    /// Adds a boundary segment between mesh points (`AddBoundaryElement`).
    pub fn add_boundary_element(&mut self, pi1: PointIndex, pi2: PointIndex, gi1: &PointGeomInfo, gi2: &PointGeomInfo) {
        let g = |p: PointIndex| self.glob2front[p.idx().expect("invalid mesh point")];
        let (f1, f2) = (g(pi1), g(pi2));
        self.adfront.add_line(f1, f2, gi1, gi2);
    }

    /// Adds a boundary segment between front points (`AddBoundaryElement`
    /// with front indices).
    pub fn add_boundary_element_front(
        &mut self,
        f1: Front2PointIndex,
        f2: Front2PointIndex,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) {
        self.adfront.add_line(f1, f2, gi1, gi2);
    }

    /// How often each rule was used in the last run.
    pub fn rule_usage(&self) -> &[i32] {
        &self.ruleused
    }

    /// Finds the best rule for the local environment (`ApplyRules`):
    /// returns its number (1-based, 0 if none fits) and appends its new
    /// points, lines, deleted lines (1-based local line numbers) and
    /// elements.
    #[allow(clippy::too_many_arguments)]
    fn apply_rules(
        &mut self,
        lpoints: &mut Vec<Point2>,
        legalpoints: &[i32],
        maxlegalpoint: usize,
        llines1: &mut Vec<[LocalPointIndex; 2]>,
        maxlegalline: usize,
        elements: &mut Vec<LocalElement>,
        dellines: &mut Vec<i32>,
        tolerance: i32,
        mp: &MeshingParameters,
    ) -> usize {
        let maxerr = 0.5 + 0.3 * f64::from(tolerance);
        let mut minelerr = 2.0 + 0.5 * f64::from(tolerance) * f64::from(tolerance);
        let noldlp = lpoints.len();
        let noldll = llines1.len();
        let mut pused = vec![0i32; maxlegalpoint];
        let mut lused = vec![0i32; maxlegalline];
        let mut pnearness = vec![1000i32; noldlp];
        let mut lnearness = vec![0i32; llines1.len()];
        let mut tempnewpoints: Vec<Point2> = Vec::new();
        let mut tempnewlines: Vec<[LocalPointIndex; 2]> = Vec::new();
        let mut tempdellines: Vec<i32> = Vec::new();
        let mut tempelements: Vec<LocalElement> = Vec::new();

        elements.clear();
        dellines.clear();

        let mut found = 0;
        for j in 0..2 {
            pnearness[lpi(llines1[0][j])] = 0;
        }
        const MAX_NEARNESS: usize = 3;
        for _ in 0..MAX_NEARNESS {
            let mut ok = true;
            for i in 0..maxlegalline {
                let hline = llines1[i];
                let minn = pnearness[lpi(hline[0])].min(pnearness[lpi(hline[1])]);
                for j in 0..2 {
                    if pnearness[lpi(hline[j])] > minn + 1 {
                        ok = false;
                        pnearness[lpi(hline[j])] = minn + 1;
                    }
                }
            }
            if !ok {
                break;
            }
        }
        for i in 0..maxlegalline {
            lnearness[i] = pnearness[lpi(llines1[i][0])] + pnearness[lpi(llines1[i][1])];
        }

        // sort the lines by nearness (counting sort, stable)
        let mut llines = vec![[LocalPointIndex::INVALID; 2]; llines1.len()];
        let mut sortlines = vec![0i32; llines1.len()];
        let mut lnearness_class = [0usize; MAX_NEARNESS];
        for i in 0..maxlegalline {
            if (lnearness[i] as usize) < MAX_NEARNESS {
                lnearness_class[lnearness[i] as usize] += 1;
            }
        }
        let mut cumm = 0;
        for c in &mut lnearness_class {
            let hcnt = *c;
            *c = cumm;
            cumm += hcnt;
        }
        for i in 0..maxlegalline {
            if (lnearness[i] as usize) < MAX_NEARNESS {
                let k = &mut lnearness_class[lnearness[i] as usize];
                llines[*k] = llines1[i];
                sortlines[*k] = i as i32 + 1;
                *k += 1;
            } else {
                llines[cumm] = llines1[i];
                sortlines[cumm] = i as i32 + 1;
                cumm += 1;
            }
        }
        for i in maxlegalline..llines1.len() {
            llines[cumm] = llines1[i];
            sortlines[cumm] = i as i32 + 1;
            cumm += 1;
        }
        for i in 0..maxlegalline {
            lnearness[i] = pnearness[lpi(llines[i][0])] + pnearness[lpi(llines[i][1])];
        }

        for ri in 1..=self.rules.len() {
            if self.rules[ri - 1].quality() > tolerance {
                continue;
            }
            let (np, nl, noldl, noldp) = {
                let r = &self.rules[ri - 1];
                (r.np(), r.nl(), r.noldl(), r.noldp())
            };
            let mut pmap = vec![LocalPointIndex::INVALID; np];
            let mut lmap = vec![0usize; nl];

            lused[0] = 1;
            lmap[0] = 1;
            for j in 0..2 {
                pmap[rp(self.rules[ri - 1].line(1)[j])] = llines[0][j];
                pused[lpi(llines[0][j])] += 1;
            }

            let mut nlok = 2;
            let mut ok = false;
            while nlok >= 2 {
                if nlok <= noldl {
                    let rule = &self.rules[ri - 1];
                    ok = false;
                    let ln = rule.lnearness(nlok);
                    let maxline =
                        if (ln as usize) < MAX_NEARNESS { lnearness_class[ln as usize] } else { maxlegalline };
                    while !ok && lmap[nlok - 1] < maxline {
                        lmap[nlok - 1] += 1;
                        let locli = lmap[nlok - 1];
                        if lnearness[locli - 1] > ln {
                            continue;
                        }
                        if lused[locli - 1] != 0 {
                            continue;
                        }
                        ok = true;
                        let loclin = llines[locli - 1];
                        let linevec: Vec2 = lpoints[lpi(loclin[1])] - lpoints[lpi(loclin[0])];
                        if f64::from(rule.calc_line_error(nlok, &linevec)) > maxerr {
                            ok = false;
                            continue;
                        }
                        for j in 0..2 {
                            let refpi = rule.line(nlok)[j];
                            if pmap[rp(refpi)].is_valid() {
                                if pmap[rp(refpi)] != loclin[j] {
                                    ok = false;
                                    break;
                                }
                            } else if rule.calc_point_dist(refpi, &lpoints[lpi(loclin[j])]) > maxerr
                                || legalpoints[lpi(loclin[j])] == 0
                                || pused[lpi(loclin[j])] != 0
                            {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if ok {
                        let locli = lmap[nlok - 1];
                        let loclin = llines[locli - 1];
                        lused[locli - 1] = 1;
                        for j in 0..2 {
                            pmap[rp(rule.line(nlok)[j])] = loclin[j];
                            pused[lpi(loclin[j])] += 1;
                        }
                        nlok += 1;
                    } else {
                        lmap[nlok - 1] = 0;
                        nlok -= 1;
                        lused[lmap[nlok - 1] - 1] = 0;
                        for j in 0..2 {
                            let lp = lpi(llines[lmap[nlok - 1] - 1][j]);
                            pused[lp] -= 1;
                            if pused[lp] == 0 {
                                pmap[rp(rule.line(nlok)[j])] = LocalPointIndex::INVALID;
                            }
                        }
                    }
                } else {
                    // all lines mapped: map the remaining old points
                    let mut npok: i32 = 0;
                    let mut incnpok = true;
                    let pfixed: Vec<bool> = pmap.iter().map(|p| p.is_valid()).collect();
                    while npok >= 0 {
                        if (npok as usize) < noldp {
                            let k = npok as usize;
                            if pfixed[k] {
                                if incnpok {
                                    npok += 1;
                                } else {
                                    npok -= 1;
                                }
                            } else {
                                let rule = &self.rules[ri - 1];
                                ok = false;
                                if pmap[k].is_valid() {
                                    pused[lpi(pmap[k])] -= 1;
                                }
                                while !ok && pmap[k].nr0() < maxlegalpoint as i32 - 1 {
                                    ok = true;
                                    pmap[k] = LocalPointIndex::from_nr0(pmap[k].nr0() + 1);
                                    let q = lpi(pmap[k]);
                                    if pused[q] != 0
                                        || rule.calc_point_dist(RulePointIndex::from_usize(k), &lpoints[q]) > maxerr
                                        || legalpoints[q] == 0
                                    {
                                        ok = false;
                                    }
                                }
                                if ok {
                                    pused[lpi(pmap[k])] += 1;
                                    npok += 1;
                                    incnpok = true;
                                } else {
                                    pmap[k] = LocalPointIndex::INVALID;
                                    npok -= 1;
                                    incnpok = false;
                                }
                            }
                        } else {
                            npok = noldp as i32 - 1;
                            incnpok = false;
                            if ok {
                                self.foundmap[ri - 1] += 1;
                            }
                            if let Some(f) = self.try_mapped_rule(
                                ri,
                                &pmap,
                                &pused,
                                &lused,
                                &lmap,
                                &sortlines,
                                lpoints,
                                &mut llines,
                                maxlegalpoint,
                                maxlegalline,
                                elements,
                                dellines,
                                tolerance,
                                mp,
                            ) {
                                if f < 0.99 * minelerr {
                                    minelerr = f;
                                    found = ri;
                                    tempnewpoints = lpoints[noldlp..].to_vec();
                                    tempnewlines = llines[noldll..].to_vec();
                                    tempdellines = dellines.clone();
                                    tempelements = elements.clone();
                                }
                            }
                            lpoints.truncate(noldlp);
                            llines.truncate(noldll);
                            dellines.clear();
                            elements.clear();
                            ok = false;
                        }
                    }
                    let rule = &self.rules[ri - 1];
                    nlok = noldl;
                    lused[lmap[nlok - 1] - 1] = 0;
                    for j in 1..=2 {
                        let refpi = rule.point_nr(nlok, j);
                        if !pmap[rp(refpi)].is_valid() {
                            continue;
                        }
                        let lp = lpi(pmap[rp(refpi)]);
                        pused[lp] -= 1;
                        if pused[lp] == 0 {
                            pmap[rp(refpi)] = LocalPointIndex::INVALID;
                        }
                    }
                }
            }
        }

        if found != 0 {
            lpoints.extend_from_slice(&tempnewpoints);
            llines1.extend_from_slice(&tempnewlines);
            dellines.extend_from_slice(&tempdellines);
            elements.extend_from_slice(&tempelements);
        }
        found
    }

    /// The checks and the construction for a rule whose lines and points
    /// are mapped: orientation, free zone, then the new points, lines and
    /// elements (left in the arrays). Returns the worst element badness, or
    /// `None` if the rule does not apply here.
    #[allow(clippy::too_many_arguments)]
    fn try_mapped_rule(
        &mut self,
        ri: usize,
        pmap: &[LocalPointIndex],
        pused: &[i32],
        lused: &[i32],
        lmap: &[usize],
        sortlines: &[i32],
        lpoints: &mut Vec<Point2>,
        llines: &mut Vec<[LocalPointIndex; 2]>,
        maxlegalpoint: usize,
        maxlegalline: usize,
        elements: &mut Vec<LocalElement>,
        dellines: &mut Vec<i32>,
        tolerance: i32,
        mp: &MeshingParameters,
    ) -> Option<f64> {
        let rule = &mut self.rules[ri - 1];
        let lp = |i: RulePointIndex| lpoints[lpi(pmap[rp(i)])];
        for i in 1..=rule.norientations() {
            let o = rule.orientation(i);
            if cw(&lp(o[0]), &lp(o[1]), &lp(o[2])) {
                return None;
            }
        }

        let noldp = rule.noldp();
        let mut oldu = vec![0.0; 2 * noldp];
        for k in 0..noldp {
            let pi = RulePointIndex::from_usize(k);
            let ui: Vec2 = lp(pi) - *rule.point(pi);
            oldu[2 * k] = ui[0];
            oldu[2 * k + 1] = ui[1];
        }
        rule.set_free_zone_transformation(&oldu, tolerance);
        if !rule.convex_free_zone() {
            return None;
        }
        for i in 0..maxlegalpoint {
            if pused[i] == 0 && rule.is_in_free_zone(&lpoints[i]) {
                return None;
            }
        }
        for p in &lpoints[maxlegalpoint..] {
            if rule.is_in_free_zone(p) {
                return None;
            }
        }
        for i in 1..=maxlegalline {
            if lused[i - 1] == 0
                && rule.is_line_in_free_zone(&lpoints[lpi(llines[i - 1][0])], &lpoints[lpi(llines[i - 1][1])])
            {
                return None;
            }
        }
        for i in maxlegalline + 1..=llines.len() {
            if rule.is_line_in_free_zone(&lpoints[lpi(llines[i - 1][0])], &lpoints[lpi(llines[i - 1][1])]) {
                return None;
            }
        }

        let mut pmap = pmap.to_vec();
        if noldp < rule.np() {
            let m = rule.old_u_to_new_u();
            let mut newu = vec![0.0; m.height()];
            m.mult(&oldu, &mut newu);
            for k in noldp..rule.np() {
                let i = k + 1;
                let mut np = *rule.point(RulePointIndex::from_usize(k));
                np[0] += newu[2 * (i - noldp) - 2];
                np[1] += newu[2 * (i - noldp) - 1];
                lpoints.push(np);
                pmap[k] = LocalPointIndex::from_usize(lpoints.len() - 1);
            }
        }
        for i in rule.noldl() + 1..=rule.nl() {
            let l = rule.line(i);
            llines.push([pmap[rp(l[0])], pmap[rp(l[1])]]);
        }
        for i in 1..=rule.ndell() {
            dellines.push(sortlines[lmap[rule.del_line(i) as usize - 1] - 1]);
        }
        for i in 1..=rule.ne() {
            let rel = rule.element(i);
            let mut el = LocalElement::new(rel.np());
            for j in 0..rel.np() {
                el[j] = pmap[rp(rel[j])];
            }
            elements.push(el);
        }
        let mut elerr = 0.0;
        for el in elements.iter() {
            let hf = if mp.quad { calc_jacobian_badness(el, lpoints) * 5.0 } else { calc_element_badness(lpoints, el) };
            if hf > elerr {
                elerr = hf;
            }
        }
        self.canuse[ri - 1] += 1;
        Some(elerr)
    }

    /// Meshes face `facenr` (1-based) from the front with size at most `gh`
    /// (`GenerateMesh`); new points go into `layer`.
    pub fn generate_mesh(
        &mut self,
        mesh: &mut Mesh,
        mp: &MeshingParameters,
        gh: f64,
        facenr: i32,
        layer: usize,
    ) -> Meshing2Result {
        let bb = self.boundingbox;
        let mut surfeltree: BoxTree<3, SurfaceElementIndex> = BoxTree::new(&bb.pmin(), &bb.pmax());

        // StartMesh
        let nr = self.rules.len();
        self.foundmap = vec![0; nr];
        self.canuse = vec![0; nr];
        self.ruleused = vec![0; nr];

        let mut trigsonnode = vec![0i32; mesh.points().len()];
        let mut illegalpoint = vec![0i32; mesh.points().len()];

        for sei in mesh.surface_elements_of_face(FaceRegionIndex::from_nr1(facenr)) {
            let sel = mesh.surface_element(sei).unwrap_or_else(|| unreachable!());
            if sel.is_deleted() {
                continue;
            }
            let pt = |i: usize| *mesh.points()[sel[i].idx().expect("invalid point")].point();
            let mut b = Box3d::from_point(&pt(0));
            b.add_point(&pt(1));
            b.add_point(&pt(2));
            surfeltree.insert(&b.pmin(), &b.pmax(), sei);
        }

        self.adfront.set_start_front();

        let mut plainpoints: Vec<Point2> = Vec::new();
        let mut plainzones: Vec<i32> = Vec::new();
        let mut legalpoints: Vec<i32> = Vec::new();
        let mut locelements: Vec<LocalElement> = Vec::new();
        let mut dellines: Vec<i32> = Vec::new();
        let mut upgeominfo: Vec<PointGeomInfo> = Vec::new();
        let mut loc = Locals::default();
        // the area meshed in this run (upstream starts from the mesh's
        // surface area and compares the difference)
        let mut meshedarea = 0.0;

        let max_front_lines = 10 * self.adfront.nfl().max(0) as usize + 1000;
        let debug_progress = std::env::var_os("NG_DEBUG_MESHING2").is_some();
        let mut debug_iter = 0u64;
        while !self.adfront.is_empty() {
            debug_iter += 1;
            if debug_progress && debug_iter % 20000 == 0 {
                eprintln!(
                    "meshing2 face {facenr}: iteration {debug_iter}, {} front lines, {} points, area {meshedarea:e} of max {:e}",
                    self.adfront.nfl(),
                    mesh.points().len(),
                    self.maxarea
                );
            }
            if self.limit_front_growth && self.adfront.nfl().max(0) as usize > max_front_lines {
                if debug_progress {
                    eprintln!("meshing2 face {facenr}: front grew to {} lines, giving up", self.adfront.nfl());
                }
                return Meshing2Result::GiveUp;
            }
            loc.clear();
            dellines.clear();
            locelements.clear();
            upgeominfo.clear();

            let (baselineindex, qualclass) = self.adfront.select_base_line();
            let bl = *self.adfront.line(baselineindex);
            let p1 = *self.adfront.point(bl.l()[0]).p();
            let p2 = *self.adfront.point(bl.l()[1]).p();
            let blgeominfo1 = *bl.geom_info(1);
            let blgeominfo2 = *bl.geom_info(2);

            let mut found = true;
            let his = dist(&p1, &p2);
            let pmid = center2(&p1, &p2);
            let mut hshould = self.chart.calc_local_h(&pmid, mesh.get_h(pmid, layer));
            if gh < hshould {
                hshould = gh;
            }
            mesh.restrict_local_h(pmid, hshould, layer);
            let h = hshould;
            let hinner = f64::from(3 + qualclass) * max2(his, hshould);

            self.adfront.get_locals(baselineindex, 2.0 * hinner, &mut loc);

            if qualclass > mp.giveuptol2d {
                if debug_progress {
                    eprintln!("meshing2 face {facenr}: giving up after {debug_iter} iterations, base line {p1:?} {blgeominfo1:?} - {p2:?} {blgeominfo2:?}, {} front lines", self.adfront.nfl());
                }
                break;
            }

            let gpi1 = self.adfront.global_index(loc.pindex[lpi(loc.lines[0][0])]);
            let gpi2 = self.adfront.global_index(loc.pindex[lpi(loc.lines[0][1])]);
            let (g1, g2) = (gpi1.idx().unwrap_or(usize::MAX), gpi2.idx().unwrap_or(usize::MAX));
            if g1 < illegalpoint.len() && g2 < illegalpoint.len() && (illegalpoint[g1] != 0 || illegalpoint[g2] != 0) {
                found = false;
            }

            let mut oldnp = 0;
            let mut oldnl = 0;
            let mut maxlegalpoint = 0;
            let mut maxlegalline = 0;
            if found {
                oldnp = loc.points.len();
                if self.chart.define_transformation(p1, p2, &blgeominfo1, &blgeominfo2).is_err() {
                    if debug_progress {
                        eprintln!("meshing2 face {facenr}: no chart for base line {p1:?} {blgeominfo1:?} - {p2:?} {blgeominfo2:?}");
                    }
                    // upstream's exception leaves GenerateMesh here
                    return Meshing2Result::GiveUp;
                }
                plainpoints.clear();
                plainzones.clear();
                for i in 0..loc.points.len() {
                    let (pp, zone) = self.chart.transform_to_plain(&loc.points[i], &loc.geominfo[i], h);
                    plainpoints.push(pp);
                    plainzones.push(zone);
                }

                // lines leaving the chart (never for the base class' charts)
                let mut i = 2;
                while i <= loc.lines.len() {
                    let z1 = plainzones[lpi(loc.lines[i - 1][0])];
                    let z2 = plainzones[lpi(loc.lines[i - 1][1])];
                    let innerp = if z1 >= 0 { 1 } else { 2 };
                    let on_chart = (z1 >= 0) != (z2 >= 0) && {
                        let l = loc.lines[i - 1];
                        let gi = *self.adfront.line_geom_info(loc.lindex[i - 1], innerp);
                        self.chart.is_line_vertex_on_chart(&loc.points[lpi(l[0])], &loc.points[lpi(l[1])], innerp, &gi)
                    };
                    if (z1 >= 0) != (z2 >= 0) && !on_chart {
                        // remove the line (DeleteElement swaps in the last one)
                        loc.lines.swap_remove(i - 1);
                        loc.lindex.swap_remove(i - 1);
                        i -= 1;
                    } else if (z1 >= 0) != (z2 >= 0) {
                        // morerisc is always false
                        let pouti = loc.lines[i - 1][3 - innerp - 1];
                        let newpout = plainpoints[lpi(pouti)];
                        plainpoints.push(newpout);
                        let pout3d = loc.points[lpi(pouti)];
                        loc.points.push(pout3d);
                        loc.geominfo.push(MultiPointGeomInfo::default());
                        plainzones.push(0);
                        loc.pindex.push(Front2PointIndex::INVALID);
                        oldnp += 1;
                        loc.lines[i - 1][3 - innerp - 1] = LocalPointIndex::from_nr1(oldnp as i32);
                    } else if (z1 > 0 && z2 > 0 && z1 != z2) || (z1 < 0 && z2 < 0) {
                        loc.lines.swap_remove(i - 1);
                        loc.lindex.swap_remove(i - 1);
                        i -= 1;
                    }
                    i += 1;
                }

                legalpoints = vec![1; plainpoints.len()];
                let mut avy = 0.0;
                for p in &plainpoints {
                    avy += p[1];
                }
                avy *= 1.0 / plainpoints.len() as f64;
                for i in 0..plainpoints.len() {
                    if plainzones[i] < 0 {
                        plainpoints[i] = Point2::new(1e4, 1e4);
                        legalpoints[i] = 0;
                    }
                    if !loc.pindex[i].is_valid() {
                        legalpoints[i] = 0;
                    }
                    if plainpoints[i][1] < -1e-10 * avy {
                        legalpoints[i] = 0;
                    }
                }

                let (cbpoints, cbpoints3d, cblines) = self.chart.chart_boundary(h);
                let np0 = plainpoints.len();
                maxlegalpoint = loc.points.len();
                maxlegalline = loc.lines.len();
                if mp.checkchartboundary {
                    for k in 0..cbpoints.len() {
                        loc.pindex.push(Front2PointIndex::INVALID);
                        plainpoints.push(cbpoints[k]);
                        loc.points.push(cbpoints3d[k]);
                        loc.geominfo.push(MultiPointGeomInfo::default());
                        legalpoints.push(0);
                    }
                    for l in &cblines {
                        loc.lines.push([
                            LocalPointIndex::from_usize(l[0] + np0 - 1),
                            LocalPointIndex::from_usize(l[1] + np0 - 1),
                        ]);
                    }
                }
                oldnl = loc.lines.len();
                oldnp = plainpoints.len();
            }

            let mut rulenr = 0;
            if found {
                rulenr = self.apply_rules(
                    &mut plainpoints,
                    &legalpoints,
                    maxlegalpoint,
                    &mut loc.lines,
                    maxlegalline,
                    &mut locelements,
                    &mut dellines,
                    qualclass,
                    mp,
                );
                if rulenr == 0 {
                    found = false;
                }
            }

            if found {
                'check: for el in &locelements {
                    for j in 1..=el.np() {
                        let k = lpi(el.pnum(j));
                        if k < oldnp && !loc.pindex[k].is_valid() {
                            found = false;
                            break 'check;
                        }
                    }
                }
            }

            if found {
                loc.points.resize(plainpoints.len(), Point3::default());
                upgeominfo = vec![PointGeomInfo::default(); loc.points.len()];
                for i in oldnp..plainpoints.len() {
                    upgeominfo[i] = blgeominfo1;
                    let mut gi = upgeominfo[i];
                    let (p, err) = self.chart.try_transform_from_plain(&plainpoints[i], &mut gi, h);
                    loc.points[i] = p;
                    upgeominfo[i] = gi;
                    if err {
                        found = false;
                        break;
                    }
                }
            }

            if found {
                let violateminh = 3.0 + 0.1 * f64::from(qualclass * qualclass);
                let mut minh = 1e8;
                let mut newedgemaxh = 0.0;
                for i in oldnl + 1..=loc.lines.len() {
                    let l = loc.lines[i - 1];
                    let eh = dist(&loc.points[lpi(l[0])], &loc.points[lpi(l[1])]);
                    if eh > newedgemaxh {
                        newedgemaxh = eh;
                    }
                }
                for el in &locelements {
                    let mut pmin = loc.points[lpi(el[0])];
                    let mut pmax = pmin;
                    for j in 2..=el.np() {
                        let hp = loc.points[lpi(el.pnum(j))];
                        pmin.set_to_min(&hp);
                        pmax.set_to_max(&hp);
                    }
                    let eh = mesh.get_min_h(pmin, pmax, 1);
                    if eh < minh {
                        minh = eh;
                    }
                }
                for el in &locelements {
                    for j in 1..=el.np() {
                        if dist2(&loc.points[lpi(el.pnum(j))], &pmid) > hinner * hinner {
                            found = false;
                        }
                    }
                }
                if newedgemaxh > violateminh * minh {
                    found = false;
                }
            }

            if found {
                for el in &locelements {
                    for j in 0..el.np() {
                        let pi = lpi(el[j]);
                        if pi < oldnp {
                            let mut gi = upgeominfo[pi];
                            if self.chart.choose_chart_point_geom_info(&loc.geominfo[pi], &mut gi) {
                                // cannot select, compute a new one
                                if self.chart.compute_point_geom_info(&loc.points[pi], &mut gi) {
                                    found = false;
                                }
                            }
                            upgeominfo[pi] = gi;
                        }
                    }
                }
            }

            if found && mp.checkoverlap {
                let mut hullmin = Point3::new(1e10, 1e10, 1e10);
                let mut hullmax = Point3::new(-1e10, -1e10, -1e10);
                for el in &locelements {
                    for j in 0..el.np() {
                        let p = loc.points[lpi(el[j])];
                        hullmin.set_to_min(&p);
                        hullmax.set_to_max(&p);
                    }
                }
                hullmin += Vec3::new(-his, -his, -his);
                hullmax += Vec3::new(his, his, his);
                let intersecttrias = surfeltree.get_intersecting(&hullmin, &hullmax);

                let mut critpoints: Vec<Point3> = loc.points[oldnp..].to_vec();
                for tri in &locelements {
                    if tri.np() == 3 {
                        let tp1 = loc.points[lpi(tri[0])];
                        let tp2 = loc.points[lpi(tri[1])];
                        let tp3 = loc.points[lpi(tri[2])];
                        let tv1: Vec3 = tp2 - tp1;
                        let tv2: Vec3 = tp3 - tp1;
                        let mut lam1 = 0.2;
                        while lam1 <= 0.8 {
                            let mut lam2 = 0.2;
                            while lam2 + lam1 <= 0.8 {
                                critpoints.push(tp1 + lam1 * tv1 + lam2 * tv2);
                                lam2 += 0.2;
                            }
                            lam1 += 0.2;
                        }
                    } else if tri.np() == 4 {
                        let tp = [0, 1, 2, 3].map(|k| loc.points[lpi(tri[k])]);
                        let mut l1 = 0.1;
                        while l1 <= 0.9 {
                            let mut l2 = 0.1;
                            while l2 <= 0.9 {
                                let c = |d: usize| {
                                    (1.0 - l1) * (1.0 - l2) * tp[0][d]
                                        + l1 * (1.0 - l2) * tp[1][d]
                                        + l1 * l2 * tp[2][d]
                                        + (1.0 - l1) * l2 * tp[3][d]
                                };
                                critpoints.push(Point3::new(c(0), c(1), c(2)));
                                l2 += 0.1;
                            }
                            l1 += 0.1;
                        }
                    }
                }

                for p in &critpoints {
                    for &j in &intersecttrias {
                        let el = mesh.surface_element(j).unwrap_or_else(|| unreachable!());
                        let ntrig = if el.np() == 3 { 1 } else { 2 };
                        let mp_ = |i: usize| *mesh.points()[el[i].idx().expect("invalid point")].point();
                        for jl in 1..=ntrig {
                            let (tp1, tp2, tp3) =
                                if jl == 1 { (mp_(0), mp_(1), mp_(2)) } else { (mp_(0), mp_(2), mp_(3)) };
                            let onchart =
                                (0..el.np()).any(|k| self.chart.belongs_to_active_chart(&mp_(k), &el.geominfo()[k]));
                            if !onchart {
                                continue;
                            }
                            let e1: Vec3 = tp2 - tp1;
                            let e2: Vec3 = tp3 - tp1;
                            let mut n = e1.cross(&e2);
                            n /= n.length();
                            let lam3 = n * (*p - tp1);
                            let (lam1, lam2) = local_coordinates(&e1, &e2, &(*p - tp1));
                            if lam3.abs() < 0.1 * hshould && lam1 > 0.0 && lam2 > 0.0 && (lam1 + lam2) < 1.0 {
                                for _ in 1..=5 {
                                    self.adfront.increment_class(loc.lindex[0]);
                                }
                                found = false;
                            }
                        }
                    }
                }
            }

            // ExistsLine: upstream never records the lines, so never true

            if found {
                self.ruleused[rulenr - 1] += 1;
                loc.pindex.resize(loc.points.len(), Front2PointIndex::INVALID);
                for i in oldnp..loc.points.len() {
                    let globind = mesh.add_point_with(loc.points[i], layer as i32, PointType::Inner);
                    loc.pindex[i] = self.adfront.add_point(loc.points[i], globind, None, true);
                }
                for i in oldnl + 1..=loc.lines.len() {
                    let l = loc.lines[i - 1];
                    let (a, b) = (lpi(l[0]), lpi(l[1]));
                    self.adfront.add_line(loc.pindex[a], loc.pindex[b], &upgeominfo[a], &upgeominfo[b]);
                }
                for locel in &locelements {
                    let typ = if locel.np() == 4 { ElementType::Quad } else { ElementType::Trig };
                    let mut mtri = Element2d::new(typ).unwrap_or_else(|_| unreachable!());
                    mtri.set_index(FaceRegionIndex::from_nr1(facenr));
                    for j in 1..=locel.np() {
                        mtri.geominfo_mut()[j - 1] = upgeominfo[lpi(locel.pnum(j))];
                    }
                    for j in 1..=locel.np() {
                        mtri[j - 1] = self.adfront.global_index(loc.pindex[lpi(locel.pnum(j))]);
                    }
                    let sei = mesh.add_surface_element(mtri);
                    let pt = |i: usize| *mesh.points()[mtri[i].idx().expect("invalid point")].point();
                    let mut b = Box3d::from_point(&pt(0));
                    b.add_point(&pt(1));
                    b.add_point(&pt(2));
                    surfeltree.insert(&b.pmin(), &b.pmax(), sei);

                    let mut trigarea = (pt(1) - pt(0)).cross(&(pt(2) - pt(0))).length() / 2.0;
                    if mtri.np() == 4 {
                        trigarea += (pt(2) - pt(0)).cross(&(pt(3) - pt(0))).length() / 2.0;
                    }
                    meshedarea += trigarea;
                    if self.maxarea > 0.0 && meshedarea > self.maxarea {
                        return Meshing2Result::GiveUp;
                    }

                    for &gpi in mtri.pnums() {
                        let g = gpi.idx().expect("invalid point");
                        if g >= trigsonnode.len() {
                            trigsonnode.resize(g + 1, 0);
                            illegalpoint.resize(g + 1, 0);
                        }
                        trigsonnode[g] += 1;
                        if trigsonnode[g] > 20 {
                            illegalpoint[g] = 1;
                        }
                    }
                }
                for &dl in &dellines {
                    self.adfront.delete_line(loc.lindex[dl as usize - 1]);
                }
            } else {
                self.adfront.increment_class(loc.lindex[0]);
            }
        }

        if self.adfront.is_empty() {
            Meshing2Result::Ok
        } else {
            Meshing2Result::GiveUp
        }
    }
}
