//! Parameters, small geometric helpers, charts and chart boundaries
//! (`stltool.hpp` / `stltool.cpp`).

use std::collections::HashMap;

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::geom3d::QuadraticFunction3d;
use netgen_gprim::{dist, max2, BBox, Point2, Point3, Vec3};

use crate::geom::StlGeometry;
use crate::topology::StlTriangle;

/// The STL doctor's point identification tolerance, relative to the
/// bounding box diagonal (`stldoctor.geom_tol_fact`).
pub(crate) const STLDOCTOR_GEOM_TOL_FACT: f64 = 1e-6;
/// The STL doctor's cone check (`stldoctor.conecheck`).
pub(crate) const STLDOCTOR_CONECHECK: bool = true;
/// The STL doctor's spiral check (`stldoctor.spiralcheck`).
pub(crate) const STLDOCTOR_SPIRALCHECK: bool = true;

/// `max3`
pub(crate) fn max3(a: f64, b: f64, c: f64) -> f64 {
    max2(a, max2(b, c))
}

/// Parameters of the STL analysis and meshing (`STLParameters`).
#[derive(Clone, Debug, PartialEq)]
pub struct StlParameters {
    /// Edges where neighbouring normals differ by more (degrees) (`yangle`).
    pub yangle: f64,
    /// Edges continued with this angle (`contyangle`).
    pub contyangle: f64,
    /// Corners of lines where the edges bend more (`edgecornerangle`).
    pub edgecornerangle: f64,
    /// Maximal normal deviation within a chart (`chartangle`).
    pub chartangle: f64,
    /// Maximal normal deviation within an outer chart (`outerchartangle`).
    pub outerchartangle: f64,
    /// Use search trees for chart triangles (`usesearchtree`).
    pub usesearchtree: i32,
    /// Safety factor of the atlas curvature restriction (`resthatlasfac`).
    pub resthatlasfac: f64,
    /// Restrict by atlas curvature (`resthatlasenable`).
    pub resthatlasenable: bool,
    /// Minimal size of the atlas curvature restriction (`atlasminh`).
    pub atlasminh: f64,
    /// Safety factor of the surface curvature restriction
    /// (`resthsurfcurvfac`).
    pub resthsurfcurvfac: f64,
    /// Restrict by surface curvature (`resthsurfcurvenable`).
    pub resthsurfcurvenable: bool,
    /// Safety factor of the chart distance restriction
    /// (`resthchartdistfac`).
    pub resthchartdistfac: f64,
    /// Restrict by chart distance (`resthchartdistenable`).
    pub resthchartdistenable: bool,
    /// Safety factor of the edge angle restriction (`resthedgeanglefac`).
    pub resthedgeanglefac: f64,
    /// Restrict by edge angle (`resthedgeangleenable`).
    pub resthedgeangleenable: bool,
    /// Safety factor of the surface mesh curvature restriction
    /// (`resthsurfmeshcurvfac`).
    pub resthsurfmeshcurvfac: f64,
    /// Restrict by surface mesh curvature (`resthsurfmeshcurvenable`).
    pub resthsurfmeshcurvenable: bool,
    /// Safety factor of the line length restriction (`resthlinelengthfac`).
    pub resthlinelengthfac: f64,
    /// Restrict by line length (`resthlinelengthenable`).
    pub resthlinelengthenable: bool,
    /// Recompute the mesh size before optimization (`recalc_h_opt`).
    pub recalc_h_opt: bool,
}

impl Default for StlParameters {
    /// The values of upstream's constructor.
    fn default() -> Self {
        Self {
            yangle: 30.,
            contyangle: 20.,
            edgecornerangle: 60.,
            chartangle: 15.,
            outerchartangle: 70.,
            usesearchtree: 0,
            resthatlasfac: 2.,
            resthatlasenable: true,
            atlasminh: 1e-4,
            resthsurfcurvfac: 2.,
            resthsurfcurvenable: false,
            resthchartdistfac: 1.2,
            resthchartdistenable: true,
            resthedgeanglefac: 1.,
            resthedgeangleenable: false,
            resthsurfmeshcurvfac: 1.,
            resthsurfmeshcurvenable: false,
            resthlinelengthfac: 0.5,
            resthlinelengthenable: true,
            recalc_h_opt: true,
        }
    }
}

/// The index of `p` in `ap` within `eps`, appended if absent (1-based)
/// (`AddPointIfNotExists`).
pub(crate) fn add_point_if_not_exists(ap: &mut Vec<Point3>, p: Point3, eps: f64) -> i32 {
    let eps2 = eps * eps;
    for (i, q) in ap.iter().enumerate() {
        if netgen_gprim::dist2(q, &p) <= eps2 {
            return i as i32 + 1;
        }
    }
    ap.push(p);
    ap.len() as i32
}

/// Moves `p` to the nearest point of the segment and returns the distance
/// (`GetDistFromLine`).
pub(crate) fn get_dist_from_line(lp1: &Point3, lp2: &Point3, p: &mut Point3) -> f64 {
    let mut vn = *lp2 - *lp1;
    let v1 = *p - *lp1;
    let v2 = *lp2 - *p;
    let pold = *p;
    if v2 * vn <= 0.0 {
        *p = *lp2;
        return (pold - *p).length();
    }
    if v1 * vn <= 0.0 {
        *p = *lp1;
        return (pold - *p).length();
    }
    let vnl = vn.length();
    if vnl == 0.0 {
        return dist(lp1, p);
    }
    vn /= vnl;
    *p = *lp1 + (v1 * vn) * vn;
    (pold - *p).length()
}

/// Barycentric intersection of the lines `l1` and `l2`; `None` if they are
/// parallel within `eps` (`CrossPointBarycentric`).
pub(crate) fn cross_point_barycentric(l1: [Point2; 2], l2: [Point2; 2], eps: f64) -> Option<(f64, f64)> {
    let a11 = l1[1][0] - l1[0][0];
    let a21 = l1[1][1] - l1[0][1];
    let a12 = -(l2[1][0] - l2[0][0]);
    let a22 = -(l2[1][1] - l2[0][1]);
    let b1 = l2[0][0] - l1[0][0];
    let b2 = l2[0][1] - l1[0][1];
    let det = a11 * a22 - a12 * a21;
    if det.abs() < eps * ((a11 * a22).abs() + (a12 * a21).abs()) {
        return None;
    }
    Some(((a22 * b1 - a12 * b2) / det, (a11 * b2 - a21 * b1) / det))
}

/// A chart: triangles meshed in one plane, plus the outer triangles
/// around them (`STLChart`).
#[derive(Debug)]
pub struct StlChart {
    pub(crate) charttrigs: Vec<i32>,
    pub(crate) outertrigs: Vec<i32>,
    pub(crate) olimit: Vec<[i32; 2]>,
    pub(crate) ilimit: Vec<[i32; 2]>,
    pub(crate) normal: Vec3,
    pub(crate) pref: Point3,
    pub(crate) t1: Vec3,
    pub(crate) t2: Vec3,
    pub(crate) inner_searchtree: Option<BoxTree<2, i32>>,
}

impl StlChart {
    pub(crate) fn new() -> Self {
        Self {
            charttrigs: Vec::new(),
            outertrigs: Vec::new(),
            olimit: Vec::new(),
            ilimit: Vec::new(),
            normal: Vec3::default(),
            pref: Point3::default(),
            t1: Vec3::default(),
            t2: Vec3::default(),
            inner_searchtree: None,
        }
    }

    /// Number of chart triangles (`GetNChartT`).
    pub fn n_chart_t(&self) -> i32 {
        self.charttrigs.len() as i32
    }
    /// Number of outer triangles (`GetNOuterT`).
    pub fn n_outer_t(&self) -> i32 {
        self.outertrigs.len() as i32
    }
    /// Number of all triangles (`GetNT`).
    pub fn nt(&self) -> i32 {
        (self.charttrigs.len() + self.outertrigs.len()) as i32
    }
    /// Chart triangle `i` (1-based) (`GetChartTrig1`).
    pub fn chart_trig(&self, i: i32) -> i32 {
        self.charttrigs[i as usize - 1]
    }
    /// Outer triangle `i` (1-based) (`GetOuterTrig1`).
    pub fn outer_trig(&self, i: i32) -> i32 {
        self.outertrigs[i as usize - 1]
    }
    /// Triangle `i` (1-based): chart triangles first (`GetTrig1`).
    pub fn trig(&self, i: i32) -> i32 {
        if i as usize <= self.charttrigs.len() {
            self.charttrigs[i as usize - 1]
        } else {
            self.outertrigs[i as usize - self.charttrigs.len() - 1]
        }
    }
    /// The chart normal (`GetNormal`).
    pub fn normal(&self) -> Vec3 {
        self.normal
    }
    /// The outer limit segments (`GetOLimit`).
    pub fn olimit(&self) -> &[[i32; 2]] {
        &self.olimit
    }

    /// `SetNormal`: the plane through `apref` with normal `anormal`.
    pub(crate) fn set_normal(&mut self, apref: Point3, anormal: Vec3) {
        self.pref = apref;
        self.normal = anormal;
        let len = self.normal.length();
        if len != 0.0 {
            self.normal /= len;
        } else {
            self.normal = Vec3::new(1.0, 0.0, 0.0);
        }
        self.t1 = self.normal.normal();
        self.t2 = self.normal.cross(&self.t1);
    }

    /// Chart coordinates of `p3d` (`Project2d`).
    pub fn project_2d(&self, p3d: &Point3) -> Point2 {
        let v = *p3d - self.pref;
        Point2::new(self.t1 * v, self.t2 * v)
    }

    /// `MoveToOuterChart`: the chart triangles at local positions `trigs`
    /// become outer triangles.
    pub(crate) fn move_to_outer_chart(&mut self, trigs: &[i32]) {
        if trigs.is_empty() {
            return;
        }
        for &t in trigs {
            let ct = self.charttrigs[t as usize - 1];
            if ct != -1 {
                self.outertrigs.push(ct);
            }
            self.charttrigs[t as usize - 1] = -1;
        }
        self.del_chart_trigs(trigs);
    }

    /// `DelChartTrigs`: removes the chart triangles at local positions
    /// `trigs`, keeping the order of the others.
    pub(crate) fn del_chart_trigs(&mut self, trigs: &[i32]) {
        if trigs.is_empty() {
            return;
        }
        for &t in trigs {
            self.charttrigs[t as usize - 1] = -1;
        }
        let mut cnt = 0;
        let n = self.charttrigs.len();
        for i in 1..=n {
            if self.charttrigs[i - 1] == -1 {
                cnt += 1;
            }
            if cnt != 0 && i < n {
                self.charttrigs[i - cnt] = self.charttrigs[i];
            }
        }
        self.charttrigs.truncate(n - trigs.len());
    }

    /// The search tree of the chart triangles in chart coordinates
    /// (`BuildInnerSearchTree`).
    pub(crate) fn build_inner_search_tree(&mut self, geo: &StlGeometry) {
        let mut chart_bbox: BBox<2> = BBox::empty();
        for &t in &self.charttrigs {
            for &pi in &geo.triangle(t).pts {
                chart_bbox.add(&self.project_2d(&geo.point(pi)));
            }
        }
        chart_bbox.increase(1e-2 * chart_bbox.diam());
        let mut tree = BoxTree::from_bbox(&chart_bbox);
        for &t in &self.charttrigs {
            let mut b: BBox<2> = BBox::empty();
            for &pi in &geo.triangle(t).pts {
                b.add(&self.project_2d(&geo.point(pi)));
            }
            tree.insert_bbox(&b, t);
        }
        self.inner_searchtree = Some(tree);
    }

    /// Projects `p3d` along the chart normal onto a triangle of the chart
    /// (inner ones first by the search tree), returning the triangle or 0
    /// (`ProjectNormal`).
    pub fn project_normal(&self, geo: &StlGeometry, p3d: &mut Point3) -> i32 {
        let nt = self.nt();
        let lamtol = 1e-6;
        let quadfun = QuadraticFunction3d::new(p3d, &self.normal);
        let mut starttrig = 1;
        let try_trig = |i: i32, p3d: &mut Point3| -> bool {
            let trig = geo.triangle(i);
            let c = trig.center;
            if quadfun.eval(&c) > trig.rad * trig.rad {
                return false;
            }
            let mut p = *p3d;
            let lam = trig.project_in_plain_lam(geo.points(), &self.normal, &mut p);
            let inside = lam[0] > -lamtol && lam[1] > -lamtol && (1. - lam[0] - lam[1]) > -lamtol;
            if inside {
                *p3d = p;
            }
            inside
        };
        if let Some(tree) = &self.inner_searchtree {
            starttrig = self.n_chart_t() + 1;
            let p2d = self.project_2d(p3d);
            let mut found = 0;
            tree.get_first_intersecting(&p2d, &p2d, |i| {
                if try_trig(i, p3d) {
                    found = i;
                    return true;
                }
                false
            });
            if found != 0 {
                return found;
            }
        }
        for j in starttrig..=nt {
            let i = self.trig(j);
            if try_trig(i, p3d) {
                return i;
            }
        }
        0
    }
}

/// A segment of a chart boundary (`STLBoundarySeg`).
#[derive(Clone, Copy, Debug)]
struct BoundarySeg {
    p2d1: Point2,
    p2d2: Point2,
    bbox: BBox<2>,
    smoothedge: bool,
}

/// The boundary of the chart being grown (`STLBoundary`): segments of the
/// triangles added, inner ones cancelling.
pub(crate) struct StlBoundary {
    boundary_ht: HashMap<(i32, i32), BoundarySeg>,
    searchtree: Option<BoxTree<2, (i32, i32)>>,
}

impl StlBoundary {
    pub(crate) fn new() -> Self {
        Self { boundary_ht: HashMap::new(), searchtree: None }
    }

    /// `Clear`
    pub(crate) fn clear(&mut self) {
        self.boundary_ht.clear();
    }

    /// `DeleteSearchTree`
    pub(crate) fn delete_search_tree(&mut self) {
        self.searchtree = None;
    }

    /// The search tree over the geometry's bounding box in chart
    /// coordinates (`BuildSearchTree`).
    fn build_search_tree(&mut self, geo: &StlGeometry, chart: &StlChart) {
        let mut box2d: BBox<2> = BBox::empty();
        let box3d = geo.bounding_box();
        for i in 0..8 {
            box2d.add(&chart.project_2d(&box3d.corner(i)));
        }
        self.searchtree = Some(BoxTree::from_bbox(&box2d));
    }

    /// Adds the edges of `t`, removing those already there reversed
    /// (`AddTriangle`).
    pub(crate) fn add_triangle(&mut self, geo: &StlGeometry, chart: &StlChart, t: &StlTriangle) {
        let segs = [(t.p(0), t.p(1)), (t.p(1), t.p(2)), (t.p(2), t.p(0))];
        if self.searchtree.is_none() {
            self.build_search_tree(geo, chart);
        }
        for seg in segs {
            let p2d1 = chart.project_2d(&geo.point(seg.0));
            let p2d2 = chart.project_2d(&geo.point(seg.1));
            let mut bbox = BBox::from_point(p2d1);
            bbox.add(&p2d2);
            let bseg = BoundarySeg { p2d1, p2d2, bbox, smoothedge: geo.is_smooth_edge(seg.0, seg.1) };
            let op = (seg.1, seg.0);
            if self.boundary_ht.remove(&op).is_some() {
                if let Some(tree) = &mut self.searchtree {
                    tree.delete_element(op);
                }
            } else {
                self.boundary_ht.insert(seg, bseg);
                if let Some(tree) = &mut self.searchtree {
                    tree.insert_bbox(&bbox, seg);
                }
            }
        }
    }

    /// Does the segment `p1 p2` stay clear of the boundary in chart
    /// coordinates? (`TestSeg` with `usechartnormal`, i.e.
    /// `TestSegChartNV`)
    pub(crate) fn test_seg(&self, chart: &StlChart, p1: &Point3, p2: &Point3) -> bool {
        let p2d1 = chart.project_2d(p1);
        let p2d2 = chart.project_2d(p2);
        let mut box2d = BBox::from_point(p2d1);
        box2d.add(&p2d2);
        let eps = 1e-6;
        let has_intersection = |i2: (i32, i32)| -> bool {
            let seg = &self.boundary_ht[&i2];
            if seg.smoothedge || !box2d.intersects(&seg.bbox) {
                return false;
            }
            match cross_point_barycentric([p2d1, p2d2], [seg.p2d1, seg.p2d2], eps) {
                None => false,
                Some((lam1, lam2)) => {
                    let in1 = lam1 > eps && lam1 < 1. - eps;
                    let on1 = lam1 > -eps && lam1 < 1. + eps;
                    let in2 = lam2 > eps && lam2 < 1. - eps;
                    let on2 = lam2 > -eps && lam2 < 1. + eps;
                    (on1 && in2) || (on2 && in1)
                }
            }
        };
        match &self.searchtree {
            Some(tree) => {
                let mut hit = false;
                tree.get_first_intersecting(box2d.pmin(), box2d.pmax(), |i2| {
                    hit = has_intersection(i2);
                    hit
                });
                !hit
            }
            None => !self.boundary_ht.keys().any(|&k| has_intersection(k)),
        }
    }
}
