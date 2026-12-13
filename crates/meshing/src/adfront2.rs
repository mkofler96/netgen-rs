//! The advancing front of surface meshing (`AdFront2` in `adfront2.hpp` /
//! `adfront2.cpp`): front points and lines, with search trees for the local
//! environment of a base line.
//!
//! Upstream also keeps a search tree of all surface points that is never
//! queried, and a table of all lines ever created that is never enabled;
//! both are left out.

use netgen_gprim::adtree::{BoxTree, PointTree3};
use netgen_gprim::{Box3d, Point3, Vec3};
use netgen_mesh::{PointGeomInfo, PointIndex};

use crate::index::{Front2PointIndex, LocalPointIndex};

/// Geometry information of a point on several surface patches
/// (`MultiPointGeomInfo`): one entry per patch (`trignum`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MultiPointGeomInfo(pub Vec<PointGeomInfo>);

impl MultiPointGeomInfo {
    /// Adds `gi` unless an entry of the same patch exists
    /// (`AddPointGeomInfo`).
    pub fn add(&mut self, gi: &PointGeomInfo) {
        if self.0.iter().all(|p| p.trignum != gi.trignum) {
            self.0.push(*gi);
        }
    }
}

/// A front point (`FrontPoint2`).
#[derive(Clone, Debug)]
pub struct FrontPoint2 {
    p: Point3,
    globalindex: PointIndex,
    nlinetopoint: i32,
    frontnr: i32,
    onsurface: bool,
    /// Geometry information of points created with it.
    pub mgi: Option<MultiPointGeomInfo>,
}

impl FrontPoint2 {
    fn new(p: Point3, globalindex: PointIndex, mgi: Option<&MultiPointGeomInfo>, onsurface: bool) -> Self {
        Self { p, globalindex, nlinetopoint: 0, frontnr: i32::MAX - 10, onsurface, mgi: mgi.cloned() }
    }

    /// The position (`P`).
    pub fn p(&self) -> &Point3 {
        &self.p
    }
    /// The mesh point (`GlobalIndex`).
    pub fn global_index(&self) -> PointIndex {
        self.globalindex
    }
    fn remove_line(&mut self) {
        self.nlinetopoint -= 1;
        if self.nlinetopoint == 0 {
            self.nlinetopoint = -1;
        }
    }
    /// Is the point still on the front? (`Valid`)
    pub fn valid(&self) -> bool {
        self.nlinetopoint >= 0
    }
    /// Is the point on the surface? (`OnSurface`)
    pub fn on_surface(&self) -> bool {
        self.onsurface
    }
    fn dec_front_nr(&mut self, afrontnr: i32) {
        if self.frontnr > afrontnr {
            self.frontnr = afrontnr;
        }
    }
    /// Distance in front generations from the start front (`FrontNr`).
    pub fn front_nr(&self) -> i32 {
        self.frontnr
    }
}

/// A front line (`FrontLine`).
#[derive(Clone, Copy, Debug)]
pub struct FrontLine {
    l: [Front2PointIndex; 2],
    lineclass: i32,
    geominfo: [PointGeomInfo; 2],
}

impl FrontLine {
    /// The end points (`L`).
    pub fn l(&self) -> [Front2PointIndex; 2] {
        self.l
    }
    /// The line class: 1, raised with every failed attempt (`LineClass`).
    pub fn line_class(&self) -> i32 {
        self.lineclass
    }
    /// Is the line on the front? (`Valid`)
    pub fn valid(&self) -> bool {
        self.l[0].is_valid()
    }
    /// Geometry information of end point `endp` (1-based).
    pub fn geom_info(&self, endp: usize) -> &PointGeomInfo {
        &self.geominfo[endp - 1]
    }
}

/// What [`AdFront2::get_locals`] collects around a base line.
#[derive(Debug, Default)]
pub struct Locals {
    /// The local points.
    pub points: Vec<Point3>,
    /// Their geometry information.
    pub geominfo: Vec<MultiPointGeomInfo>,
    /// The local lines, the base line first.
    pub lines: Vec<[LocalPointIndex; 2]>,
    /// Front point of each local point.
    pub pindex: Vec<Front2PointIndex>,
    /// Front line of each local line.
    pub lindex: Vec<usize>,
}

impl Locals {
    /// Empties all lists (keeping their storage), as `Locals::default()`.
    pub fn clear(&mut self) {
        self.points.clear();
        self.lines.clear();
        self.pindex.clear();
        self.lindex.clear();
        for g in &mut self.geominfo {
            g.0.clear();
        }
    }
}

/// The 2D advancing front (`AdFront2`).
#[derive(Debug)]
pub struct AdFront2 {
    points: Vec<FrontPoint2>,
    lines: Vec<FrontLine>,
    linesearchtree: BoxTree<3, usize>,
    cpointsearchtree: PointTree3<Front2PointIndex>,
    delpointl: Vec<Front2PointIndex>,
    dellinel: Vec<usize>,
    nfl: i32,
    invpindex: Vec<i32>,
    /// reused by [`AdFront2::get_locals`]
    near_scratch: (Vec<usize>, Vec<Front2PointIndex>, Vec<[Front2PointIndex; 2]>),
    minval: i32,
    starti: usize,
}

#[inline]
fn fpi(pi: Front2PointIndex) -> usize {
    pi.idx().expect("invalid front point")
}

impl AdFront2 {
    /// An empty front for points inside `bbox` (`AdFront2(boundingbox)`).
    pub fn new(bbox: &Box3d) -> Self {
        Self {
            points: Vec::new(),
            lines: Vec::new(),
            linesearchtree: BoxTree::new(&bbox.pmin(), &bbox.pmax()),
            cpointsearchtree: PointTree3::new(&bbox.pmin(), &bbox.pmax()),
            delpointl: Vec::new(),
            dellinel: Vec::new(),
            nfl: 0,
            invpindex: Vec::new(),
            near_scratch: (Vec::new(), Vec::new(), Vec::new()),
            minval: 0,
            starti: 0,
        }
    }

    /// Is the front closed? (`Empty`)
    pub fn is_empty(&self) -> bool {
        self.nfl == 0
    }
    /// Number of front lines (`GetNFL`).
    pub fn nfl(&self) -> i32 {
        self.nfl
    }
    /// Line `nr` (`GetLine`).
    pub fn line(&self, nr: usize) -> &FrontLine {
        &self.lines[nr]
    }
    /// All line slots (`GetLines`).
    pub fn lines(&self) -> &[FrontLine] {
        &self.lines
    }
    /// Point `nr` (`GetPoint`).
    pub fn point(&self, nr: Front2PointIndex) -> &FrontPoint2 {
        &self.points[fpi(nr)]
    }
    /// The mesh point of front point `pi` (`GetGlobalIndex`).
    pub fn global_index(&self, pi: Front2PointIndex) -> PointIndex {
        self.points[fpi(pi)].globalindex
    }
    /// Geometry information of end point `lend` (1-based) of line `li`
    /// (`GetLineGeomInfo`).
    pub fn line_geom_info(&self, li: usize, lend: usize) -> &PointGeomInfo {
        self.lines[li].geom_info(lend)
    }
    /// Raises the class of line `li` (`IncrementClass`).
    pub fn increment_class(&mut self, li: usize) {
        self.lines[li].lineclass += 1;
    }
    /// Resets the class of line `li` (`ResetClass`).
    pub fn reset_class(&mut self, li: usize) {
        self.lines[li].lineclass = 1;
    }

    /// Adds a point, reusing a deleted slot (`AddPoint`). Points with
    /// geometry information can be found by [`get_locals`](Self::get_locals).
    pub fn add_point(
        &mut self,
        p: Point3,
        globind: PointIndex,
        mgi: Option<&MultiPointGeomInfo>,
        pointonsurface: bool,
    ) -> Front2PointIndex {
        let point = FrontPoint2::new(p, globind, mgi, pointonsurface);
        let pi = if let Some(pi) = self.delpointl.pop() {
            self.points[fpi(pi)] = point;
            pi
        } else {
            self.points.push(point);
            Front2PointIndex::from_usize(self.points.len() - 1)
        };
        if mgi.is_some() {
            self.cpointsearchtree.insert(&p, pi);
        }
        pi
    }

    /// Adds a line, reusing a deleted slot (`AddLine`).
    pub fn add_line(
        &mut self,
        pi1: Front2PointIndex,
        pi2: Front2PointIndex,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> usize {
        self.nfl += 1;
        self.points[fpi(pi1)].nlinetopoint += 1;
        self.points[fpi(pi2)].nlinetopoint += 1;
        let minfn = self.points[fpi(pi1)].frontnr.min(self.points[fpi(pi2)].frontnr);
        self.points[fpi(pi1)].dec_front_nr(minfn + 1);
        self.points[fpi(pi2)].dec_front_nr(minfn + 1);

        let line = FrontLine { l: [pi1, pi2], lineclass: 1, geominfo: [*gi1, *gi2] };
        let li = if let Some(li) = self.dellinel.pop() {
            self.lines[li] = line;
            li
        } else {
            self.lines.push(line);
            self.lines.len() - 1
        };
        let mut lbox = Box3d::from_point(&self.points[fpi(pi1)].p);
        lbox.add_point(&self.points[fpi(pi2)].p);
        self.linesearchtree.insert(&lbox.pmin(), &lbox.pmax(), li);
        li
    }

    /// Removes line `li`; end points without lines leave the front
    /// (`DeleteLine`).
    pub fn delete_line(&mut self, li: usize) {
        self.nfl -= 1;
        for i in 0..2 {
            let pi = self.lines[li].l[i];
            let p = &mut self.points[fpi(pi)];
            p.remove_line();
            if !p.valid() {
                self.delpointl.push(pi);
                if p.mgi.take().is_some() {
                    self.cpointsearchtree.delete_element(pi);
                }
            }
        }
        let l = &mut self.lines[li];
        l.l = [Front2PointIndex::INVALID; 2];
        l.lineclass = 1000;
        self.linesearchtree.delete_element(li);
        self.dellinel.push(li);
    }

    /// Picks the next line to advance from: the first line from the last
    /// position on whose class plus front numbers is at most the last
    /// minimum, else the overall minimum (`SelectBaseLine`). Returns the
    /// line and its class.
    pub fn select_base_line(&mut self) -> (usize, i32) {
        let key = |s: &Self, i: usize| {
            let l = &s.lines[i];
            l.lineclass + s.points[fpi(l.l[0])].frontnr + s.points[fpi(l.l[1])].frontnr
        };
        let mut baselineindex: Option<usize> = None;
        for i in self.starti..self.lines.len() {
            if self.lines[i].valid() {
                let hi = key(self, i);
                if hi <= self.minval {
                    self.minval = hi;
                    baselineindex = Some(i);
                    break;
                }
            }
        }
        if baselineindex.is_none() {
            self.minval = i32::MAX;
            for i in 0..self.lines.len() {
                if self.lines[i].valid() {
                    let hi = key(self, i);
                    if hi < self.minval {
                        self.minval = hi;
                        baselineindex = Some(i);
                    }
                }
            }
        }
        let b = baselineindex.expect("select_base_line on an empty front");
        self.starti = b + 1;
        (b, self.lines[b].lineclass)
    }

    /// The front lines within `xh` (box) of the base line's first point and
    /// the front points with geometry information there (`GetLocals`).
    /// Returns the base line's class.
    pub fn get_locals(&mut self, baselineindex: usize, xh: f64, loc: &mut Locals) -> i32 {
        let pstind = self.lines[baselineindex].l[0];
        let p0 = self.points[fpi(pstind)].p;
        let (mut nearlines, mut nearpoints, mut frontlines) = std::mem::take(&mut self.near_scratch);
        frontlines.clear();
        frontlines.push(self.lines[baselineindex].l);
        loc.lindex.push(baselineindex);

        let d = Vec3::new(xh, xh, xh);
        self.linesearchtree.get_intersecting_into(&(p0 - d), &(p0 + d), &mut nearlines);
        self.cpointsearchtree.get_intersecting_into(&(p0 - d), &(p0 + d), &mut nearpoints);
        for &i in &nearlines {
            if self.lines[i].valid() && i != baselineindex {
                frontlines.push(self.lines[i].l);
                loc.lindex.push(i);
            }
        }

        // keeps stale values of earlier calls, like upstream
        self.invpindex.resize(self.points.len(), 0);
        for &n in &nearpoints {
            self.invpindex[fpi(n)] = -1;
        }
        for li in &frontlines {
            self.invpindex[fpi(li[0])] = 0;
            self.invpindex[fpi(li[1])] = 0;
        }
        for fline in &frontlines {
            let mut line = [LocalPointIndex::INVALID; 2];
            for i in 0..2 {
                let pi = fline[i];
                if self.invpindex[fpi(pi)] == 0 {
                    loc.pindex.push(pi);
                    self.invpindex[fpi(pi)] = loc.pindex.len() as i32;
                    loc.points.push(self.points[fpi(pi)].p);
                    line[i] = LocalPointIndex::from_usize(loc.points.len() - 1);
                } else {
                    line[i] = LocalPointIndex::from_nr1(self.invpindex[fpi(pi)]);
                }
            }
            loc.lines.push(line);
        }
        for &i in &nearpoints {
            let p = &self.points[fpi(i)];
            if p.valid() && p.on_surface() && self.invpindex[fpi(i)] <= 0 {
                loc.points.push(p.p);
                self.invpindex[fpi(i)] = loc.points.len() as i32;
                loc.pindex.push(i);
            }
        }

        // all empty, reusing the entries' storage
        for g in &mut loc.geominfo {
            g.0.clear();
        }
        loc.geominfo.resize(loc.points.len(), MultiPointGeomInfo::default());
        for i in 0..loc.lines.len() {
            for j in 0..2 {
                let lpi = loc.lines[i][j].idx().unwrap_or_else(|| unreachable!());
                let gi = *self.lines[loc.lindex[i]].geom_info(j + 1);
                loc.geominfo[lpi].add(&gi);
            }
        }
        for i in 0..loc.points.len() {
            if let Some(mgi) = &self.points[fpi(loc.pindex[i])].mgi {
                for gi in &mgi.0 {
                    loc.geominfo[i].add(gi);
                }
            }
        }
        self.near_scratch = (nearlines, nearpoints, frontlines);
        self.lines[baselineindex].lineclass
    }

    /// Sets the front numbers of the points on the front to 0
    /// (`SetStartFront`).
    pub fn set_start_front(&mut self) {
        for i in 0..self.lines.len() {
            if self.lines[i].valid() {
                for j in 0..2 {
                    let pi = self.lines[i].l[j];
                    self.points[fpi(pi)].dec_front_nr(0);
                }
            }
        }
    }
}
