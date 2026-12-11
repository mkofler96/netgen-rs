//! Edge analysis of `stlgeom.cpp`: edges from the angles between
//! neighbouring triangles, faces bounded by them, lines chaining them, and
//! the edges added at spiral and cone structures of the atlas.

use std::collections::{HashMap, HashSet};

use netgen_gprim::{dist, math};

use crate::geom::StlGeometry;
use crate::line::{StlEdge, StlLine, ED_CANDIDATE, ED_CONFIRMED, ED_UNDEFINED};
use crate::tool::{StlParameters, STLDOCTOR_CONECHECK};

impl StlGeometry {
    /// `Clear`: forgets the analysis.
    pub(crate) fn clear(&mut self) {
        self.surfacemeshed = false;
        self.surfaceoptimized = false;
        self.volumemeshed = false;
        self.selectedmultiedge.clear();
        self.outerchartspertrig.clear();
        self.atlas.clear();
        self.markedsegs.clear();
        self.clear_spiral_points();
        self.clear_line_end_points();
        self.selecttrig = 0;
        self.nodeofseltrig = 1;
        self.facecnt = 0;
        self.clear_edges();
    }

    /// `ClearEdges`: forgets the mesh edges (not the topology edges'
    /// statuses nor the external edges) and the external edge undo.
    pub(crate) fn clear_edges(&mut self) {
        self.edgesfound = false;
        self.edges.clear();
        self.edgesperpoint.clear();
        self.undoexternaledges = false;
    }

    /// `CalcEdgeData`: resets the status of the first topology edges.
    pub(crate) fn calc_edge_data(&mut self) {
        let mut ecnt = 0;
        for i in 1..=self.nt() {
            for j in 1..=self.n_neighbour_trigs(i) {
                let nbti = self.neighbour_trig(i, j);
                if nbti > i && self.triangle(i).is_neighbour_from(self.triangle(nbti)) {
                    ecnt += 1;
                    if ecnt <= self.nte() {
                        self.top_edge_mut(ecnt).status = ED_UNDEFINED;
                    }
                }
            }
        }
    }

    /// `CalcEdgeDataAngles`: the cosine of the angle at each topology edge.
    pub(crate) fn calc_edge_data_angles(&mut self) {
        for i in 1..=self.nte() {
            let edge = *self.top_edge(i);
            let cosang = if edge.trigs[1] == 0 {
                1.
            } else {
                self.triangle(edge.trigs[0]).normal() * self.triangle(edge.trigs[1]).normal()
            };
            self.top_edge_mut(i).cosangle = cosang;
        }
    }

    /// Number of confirmed or candidate topology edges at point `p`
    /// (`STLEdgeDataList::GetNConfCandEPP`).
    pub fn n_conf_cand_epp(&self, p: i32) -> i32 {
        let mut cnt = 0;
        for i in 1..=self.n_top_edges_per_point(p) {
            let s = self.top_edge(self.top_edge_per_point(p, i)).status;
            if s == ED_CANDIDATE || s == ED_CONFIRMED {
                cnt += 1;
            }
        }
        cnt
    }

    /// `AddEdge (p1, p2)`: with the triangles left and right of it.
    pub(crate) fn add_edge_points(&mut self, ap1: i32, ap2: i32) -> i32 {
        let mut e = StlEdge::new(ap1, ap2);
        e.trigs = [self.left_trig(ap1, ap2), self.right_trig(ap1, ap2)];
        self.edges.push(e);
        self.edges.len() as i32
    }

    /// `BuildEdges`: the edges from the angles.
    pub fn build_edges(&mut self, stlparam: &StlParameters) {
        self.edges.clear();
        self.find_edges_from_angles(stlparam);
    }

    /// Marks topology edges as candidates where the normals differ more
    /// than the yellow angle (continued with the smaller angle), and makes
    /// confirmed (or, if there are none, candidate) edges mesh edges
    /// (`FindEdgesFromAngles`).
    pub(crate) fn find_edges_from_angles(&mut self, stlparam: &StlParameters) {
        let min_edge_angle = stlparam.yangle / 180. * std::f64::consts::PI;
        let cont_min_edge_angle = stlparam.contyangle / 180. * std::f64::consts::PI;
        let cos_min_edge_angle = math::cos(min_edge_angle);
        let cos_cont_min_edge_angle = math::cos(cont_min_edge_angle);
        if self.calcedgedataanglesnew {
            self.calc_edge_data_angles();
            self.calcedgedataanglesnew = false;
        }
        for i in 1..=self.nte() {
            let sed = self.top_edge_mut(i);
            if sed.trigs[1] == 0 {
                sed.status = ED_CONFIRMED;
            }
            if sed.status == ED_CANDIDATE || sed.status == ED_UNDEFINED {
                sed.status = if sed.cosangle <= cos_min_edge_angle { ED_CANDIDATE } else { ED_UNDEFINED };
            }
        }
        if stlparam.contyangle < stlparam.yangle {
            let mut changed = true;
            while changed {
                changed = false;
                for i in 1..=self.nte() {
                    let sed = *self.top_edge(i);
                    if sed.cosangle <= cos_cont_min_edge_angle
                        && sed.status == ED_UNDEFINED
                        && (self.n_conf_cand_epp(sed.pts[0]) == 1 || self.n_conf_cand_epp(sed.pts[1]) == 1)
                    {
                        changed = true;
                        self.top_edge_mut(i).status = ED_CANDIDATE;
                    }
                }
            }
        }
        let confcand = !self.topedges.iter().any(|e| e.status == ED_CONFIRMED);
        for i in 1..=self.nte() {
            let sed = *self.top_edge(i);
            if sed.status == ED_CONFIRMED || (sed.status == ED_CANDIDATE && confcand) {
                self.edges.push(StlEdge { pts: sed.pts, trigs: sed.trigs });
            }
        }
        self.build_edges_per_point();
    }

    /// `BuildEdgesPerPoint`
    pub(crate) fn build_edges_per_point(&mut self) {
        self.edgesperpoint = vec![Vec::new(); self.points.len()];
        for i in 1..=self.ne() {
            for j in 0..2 {
                let p = self.edge(i).pts[j];
                self.add_edge_pp(p, i);
            }
        }
    }

    /// Numbers the faces: triangles connected without crossing an edge
    /// (`CalcFaceNums`).
    pub(crate) fn calc_face_nums(&mut self) {
        let nt = self.nt();
        let mut markedtrigs1 = 0;
        let mut starttrig = 0;
        let mut laststarttrig = 1;
        self.facecnt = 0;
        for t in &mut self.trias {
            t.facenum = 0;
        }
        while markedtrigs1 < nt {
            for i in laststarttrig..=nt {
                if self.triangle(i).facenum == 0 {
                    starttrig = i;
                    laststarttrig = i;
                    break;
                }
            }
            self.facecnt += 1;
            markedtrigs1 += 1;
            let fc = self.facecnt;
            self.triangle_mut(starttrig).facenum = fc;
            let mut todolist = vec![starttrig];
            let mut nextlist = Vec::new();
            while !todolist.is_empty() {
                for &tl in &todolist {
                    for k in 1..=self.n_neighbour_trigs(tl) {
                        let nnt = self.neighbour_trig(tl, k);
                        if self.triangle(nnt).facenum == 0 {
                            let (ap1, ap2) = self.triangle(tl).neighbour_points(self.triangle(nnt));
                            if !self.is_edge(ap1, ap2) {
                                nextlist.push(nnt);
                                self.triangle_mut(nnt).facenum = fc;
                                markedtrigs1 += 1;
                            }
                        }
                    }
                }
                todolist = std::mem::take(&mut nextlist);
            }
        }
    }

    /// Gives faces without edges a starting edge: the longest edge of
    /// their chart's boundary (`AddFaceEdges`).
    pub(crate) fn add_face_edges(&mut self) {
        let nf = self.facecnt as usize;
        let mut edgecnt = vec![0; nf];
        let mut chartindex = vec![0; nf];
        for i in 1..=self.nt() {
            let fn_ = self.triangle(i).facenum as usize;
            if chartindex[fn_ - 1] == 0 {
                chartindex[fn_ - 1] = self.chart_nr(i);
            }
            for j in 0..3 {
                edgecnt[fn_ - 1] += self.n_edges_per_point(self.triangle(i).p(j));
            }
        }
        let mut changed = false;
        for i in 0..nf {
            if edgecnt[i] != 0 {
                continue;
            }
            let c = self.chart(chartindex[i]);
            let mut longest = (-1, -1);
            let mut maxlen = -1.0;
            for j in 1..=c.n_chart_t() {
                let ct = c.chart_trig(j);
                let t1 = self.triangle(ct);
                for k in 1..=3 {
                    let nt = self.neighbour_trig(ct, k);
                    if self.chart_nr(nt) != chartindex[i] {
                        let (ap1, ap2) = t1.neighbour_points(self.triangle(nt));
                        let len = dist(&self.point(ap1), &self.point(ap2));
                        if len > maxlen {
                            maxlen = len;
                            longest = (ap1, ap2);
                        }
                        changed = true;
                    }
                }
            }
            if maxlen > 0.0 {
                self.add_edge_points(longest.0, longest.1);
            }
        }
        if changed {
            self.build_edges_per_point();
        }
    }

    /// Chains the edges into lines between points with other than two
    /// edges and corner points, then marks lines to be split: closed ones
    /// and those with equal end points (`LinkEdges`).
    pub fn link_edges(&mut self, stlparam: &StlParameters) {
        self.lines.clear();
        let ne = self.ne();
        let mut we = vec![false; ne as usize];
        let cos_eca = math::cos(stlparam.edgecornerangle / 180. * std::f64::consts::PI);
        if stlparam.edgecornerangle < 180. {
            for i in 1..=self.np() {
                if self.n_edges_per_point(i) == 2 {
                    let e1 = self.edge(self.edge_per_point(i, 1));
                    let e2 = self.edge(self.edge_per_point(i, 2));
                    let (lp1, lp2) = if e1.pts[1] == e2.pts[0] || e1.pts[0] == e2.pts[1] { (1, 2) } else { (2, 1) };
                    let v1 = self.point(e1.pts[1]) - self.point(e1.pts[0]);
                    let v2 = self.point(e2.pnum(lp2)) - self.point(e2.pnum(lp1));
                    if (v1 * v2) / (v1.length2() * v2.length2()).sqrt() < cos_eca {
                        self.set_line_end_point(i);
                    }
                }
            }
        }

        let mut edgecnt = 0;
        while edgecnt < ne {
            let mut line = StlLine::default();
            let mut j = 1;
            let mut found = false;
            let mut second = false;
            let mut starte = 0;
            let mut rev = 0;
            while !found && j <= ne {
                if !we[j as usize - 1] {
                    let e = self.edge(j);
                    if self.n_edges_per_point(e.pts[0]) != 2 || self.is_line_end_point(e.pts[0]) {
                        starte = j;
                        found = true;
                        rev = 0;
                    } else if self.n_edges_per_point(e.pts[1]) != 2 || self.is_line_end_point(e.pts[1]) {
                        starte = j;
                        found = true;
                        rev = 1;
                    } else if second {
                        starte = j;
                        found = true;
                        rev = 0;
                    }
                }
                j += 1;
                if !second && j == ne {
                    second = true;
                    j = 1;
                }
            }
            if !found {
                // upstream reports "No starting edge found" and goes on
                // with edge 0, which does not exist
                panic!("LinkEdges: no starting edge found");
            }
            let e = self.edge(starte);
            line.pts.push(e.pnum(1 + rev));
            line.pts.push(e.pnum(2 - rev));
            if rev == 0 {
                line.lefttrigs.push(e.left_trig());
                line.righttrigs.push(e.right_trig());
            } else {
                line.lefttrigs.push(e.right_trig());
                line.righttrigs.push(e.left_trig());
            }
            edgecnt += 1;
            we[starte as usize - 1] = true;
            let mut found = true;
            while found {
                found = false;
                let fp = self.edge(starte).pnum(2 - rev);
                if self.n_edges_per_point(fp) == 2 && !self.is_line_end_point(fp) {
                    let other = if self.edge_per_point(fp, 1) == starte { 1 } else { 0 };
                    starte = self.edge_per_point(fp, 1 + other);
                    if !we[starte as usize - 1] {
                        found = true;
                        let e = self.edge(starte);
                        rev = if e.pts[1] == fp { 1 } else { 0 };
                        line.pts.push(e.pnum(2 - rev));
                        if rev == 0 {
                            line.lefttrigs.push(e.left_trig());
                            line.righttrigs.push(e.right_trig());
                        } else {
                            line.lefttrigs.push(e.right_trig());
                            line.righttrigs.push(e.left_trig());
                        }
                        edgecnt += 1;
                        we[starte as usize - 1] = true;
                    }
                }
            }
            self.lines.push(line);
        }

        for l in &mut self.lines {
            if l.start_p() == l.end_p() {
                l.split = true;
            }
        }
        let mut lineht: HashMap<(i32, i32), usize> = HashMap::new();
        for i in 0..self.lines.len() {
            let (a, b) = (self.lines[i].start_p(), self.lines[i].end_p());
            let lineep = if a < b { (a, b) } else { (b, a) };
            if let Some(&other) = lineht.get(&lineep) {
                self.lines[i].split = true;
                self.lines[other].split = true;
            } else {
                lineht.insert(lineep, i);
            }
        }
    }

    /// Edges where neighbouring triangle normals point in opposite
    /// directions without a mesh edge (`BuildSmoothEdges`).
    pub(crate) fn build_smooth_edges(&mut self) {
        let mut smoothedges = HashSet::new();
        for i in 1..=self.nt() {
            let trig = self.triangle(i);
            let mut ng1 = trig.geom_normal(&self.points);
            ng1 /= ng1.length() + 1e-24;
            for j in 1..=self.n_neighbour_trigs(i) {
                let nbt = self.neighbour_trig(i, j);
                let mut ng2 = self.triangle(nbt).geom_normal(&self.points);
                ng2 /= ng2.length() + 1e-24;
                let (pi1, pi2) = trig.neighbour_points(self.triangle(nbt));
                if !self.is_edge(pi1, pi2) && ng1 * ng2 < 0.0 {
                    smoothedges.insert(if pi1 < pi2 { (pi1, pi2) } else { (pi2, pi1) });
                }
            }
        }
        self.smoothedges = Some(smoothedges);
    }

    /// `IsSmoothEdge`
    pub(crate) fn is_smooth_edge(&self, pi1: i32, pi2: i32) -> bool {
        match &self.smoothedges {
            Some(s) => s.contains(&if pi1 < pi2 { (pi1, pi2) } else { (pi2, pi1) }),
            None => false,
        }
    }

    /// The triangles around point `p`, in order starting at `starttrig`
    /// (`GetSortedTrianglesAroundPoint`).
    pub(crate) fn sorted_triangles_around_point(&self, p: i32, starttrig: i32) -> Vec<i32> {
        let mut acttrig = starttrig;
        let mut trigs = vec![acttrig];
        let (mut locindex1, mut locindex2) = (0, 0);
        loop {
            let at = self.triangle(acttrig);
            let mut moved = false;
            let mut end = false;
            for &t in &self.trigsperpoint[p as usize - 1] {
                let nt = self.triangle(t);
                if at.is_neighbour_from(nt) {
                    let (mut ap1, mut ap2) = at.neighbour_points(nt);
                    if ap2 == p {
                        std::mem::swap(&mut ap1, &mut ap2);
                    }
                    for j in 1..=3 {
                        if at.pnum(j) == ap1 {
                            locindex1 = j;
                        }
                        if at.pnum(j) == ap2 {
                            locindex2 = j;
                        }
                    }
                    if (locindex2 + 1) % 3 + 1 == locindex1 {
                        if t != starttrig {
                            trigs.push(t);
                            acttrig = t;
                            moved = true;
                        } else {
                            end = true;
                        }
                        break;
                    }
                }
            }
            if end {
                break;
            }
            if !moved {
                // upstream loops forever around open boundaries
                panic!("GetSortedTrianglesAroundPoint: no next triangle");
            }
        }
        trigs
    }

    /// Is chart `ocn` among the outer charts of triangle `tn`? Binary
    /// search like upstream (`TrigIsInOC`).
    pub(crate) fn trig_is_in_oc(&self, tn: i32, ocn: i32) -> bool {
        let oc = &self.outerchartspertrig[tn as usize - 1];
        let n = oc.len() as i32;
        let get = |i: i32| oc[i as usize - 1];
        let mut found = false;
        let mut inc = 1;
        while inc <= n {
            inc *= 2;
        }
        inc /= 2;
        let mut start = inc;
        while !found && inc > 0 {
            if get(start) > ocn {
                inc /= 2;
                start -= inc;
            } else if get(start) < ocn {
                inc /= 2;
                if start + inc <= n {
                    start += inc;
                }
            } else {
                found = true;
            }
        }
        get(start) == ocn
    }

    fn add_edge_both(&mut self, ap1: i32, ap2: i32, lt: i32, rt: i32) {
        self.edges.push(StlEdge { pts: [ap1, ap2], trigs: [lt, rt] });
        let edgenum = self.edges.len() as i32;
        self.add_edge_pp(ap1, edgenum);
        self.add_edge_pp(ap2, edgenum);
    }

    /// Adds edges at spiral-like charts (neighbours in no chart of the
    /// triangle) and at critical points where charts wrap around a point,
    /// and marks special chart points as line end points
    /// (`AddConeAndSpiralEdges`).
    pub(crate) fn add_cone_and_spiral_edges(&mut self) {
        for i in 1..=self.n_charts() {
            for j in 1..=self.chart(i).n_chart_t() {
                let t = self.chart(i).chart_trig(j);
                for k in 1..=self.n_neighbour_trigs(t) {
                    let nt = self.neighbour_trig(t, k);
                    if self.chart_nr(nt) != i && !self.trig_is_in_oc(nt, i) {
                        let (np1, np2) = self.triangle(t).neighbour_points(self.triangle(nt));
                        if !self.is_edge(np1, np2) {
                            self.add_edge_both(np1, np2, t, nt);
                        }
                    }
                }
            }
        }

        let mut chartpointchecked = vec![0; self.points.len()];
        if !STLDOCTOR_CONECHECK {
            return;
        }
        let addedges = false;
        for i in 1..=self.n_charts() {
            for j in 1..=self.chart(i).n_chart_t() {
                let t = self.chart(i).chart_trig(j);
                for k in 0..3 {
                    let pn = self.triangle(t).p(k);
                    if chartpointchecked[pn as usize - 1] == i {
                        continue;
                    }
                    let mut checkpoint = false;
                    for &tp in &self.trigsperpoint[pn as usize - 1] {
                        if tp != t && self.chart_nr(tp) != i && !self.trig_is_in_oc(tp, i) {
                            checkpoint = true;
                        }
                    }
                    if !checkpoint {
                        continue;
                    }
                    chartpointchecked[pn as usize - 1] = i;
                    let mut worked = false;
                    let mut trigsaroundp = self.sorted_triangles_around_point(pn, t);
                    trigsaroundp.push(t);
                    let sz = trigsaroundp.len();
                    for dir in 0..2 {
                        // forward: pairs (l-2, l-1) for l = 2..sz-1;
                        // backward: (l, l-1) for l = sz-1..2
                        let pairs: Vec<(i32, i32)> = if dir == 0 {
                            (2..sz).map(|l| (trigsaroundp[l - 2], trigsaroundp[l - 1])).collect()
                        } else {
                            (2..sz).rev().map(|l| (trigsaroundp[l], trigsaroundp[l - 1])).collect()
                        };
                        let mut problem = false;
                        for &(tn1, tn2) in &pairs {
                            let (ap1, ap2) = self.triangle(tn1).neighbour_points(self.triangle(tn2));
                            if self.is_edge(ap1, ap2) {
                                break;
                            }
                            if self.chart_nr(tn2) != i && !self.trig_is_in_oc(tn2, i) {
                                problem = true;
                            }
                        }
                        if problem {
                            for &(tn1, tn2) in &pairs {
                                let (ap1, ap2) = self.triangle(tn1).neighbour_points(self.triangle(tn2));
                                if self.is_edge(ap1, ap2) {
                                    break;
                                }
                                let (c1, c2) = (self.chart_nr(tn1), self.chart_nr(tn2));
                                if (c1 == i && c2 != i && self.trig_is_in_oc(tn2, i))
                                    || (c2 == i && c1 != i && self.trig_is_in_oc(tn1, i))
                                {
                                    if addedges || self.n_edges_per_point(pn) == 0 {
                                        self.add_edge_both(ap1, ap2, tn1, tn2);
                                    }
                                    if !addedges && !self.spiral_point(pn) {
                                        self.spiralpoints[pn as usize - 1] = 1;
                                    }
                                    worked = true;
                                }
                            }
                        }
                    }
                    if worked {
                        self.set_line_end_point(pn);
                    }
                }
            }
        }

        // special chart points
        for i in 1..=self.n_charts() {
            for j in 1..=self.chart(i).n_chart_t() {
                let t = self.chart(i).chart_trig(j);
                for k in 0..3 {
                    let pn = self.triangle(t).p(k);
                    if self.n_edges_per_point(pn) != 2 {
                        continue;
                    }
                    let (mut onoc, mut notonoc) = (false, false);
                    for &tpp in &self.trigsperpoint[pn as usize - 1] {
                        if tpp != t && self.chart_nr(tpp) != i {
                            if self.trig_is_in_oc(tpp, i) {
                                onoc = true;
                            } else {
                                notonoc = true;
                            }
                        }
                    }
                    if onoc && notonoc && !self.is_line_end_point(pn) {
                        let trigsaroundp = self.sorted_triangles_around_point(pn, t);
                        let mut here = 1;
                        let (mut there_oc, mut there_not_oc) = (false, false);
                        for l in 2..=trigsaroundp.len() {
                            let (a, b) = (trigsaroundp[l - 2], trigsaroundp[l - 1]);
                            let (ap1, ap2) = self.triangle(a).neighbour_points(self.triangle(b));
                            if self.is_edge(ap1, ap2) {
                                here = (here + 1) % 2;
                            }
                            if here == 0 && self.trig_is_in_oc(b, i) {
                                there_oc = true;
                            }
                            if here == 0 && !self.trig_is_in_oc(b, i) {
                                there_not_oc = true;
                            }
                        }
                        if there_oc && there_not_oc {
                            self.set_line_end_point(pn);
                        }
                    }
                }
            }
        }
    }
}
