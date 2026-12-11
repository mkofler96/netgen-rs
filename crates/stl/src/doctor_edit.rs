//! The interactive edge editing of the STL doctor (`stlgeom.cpp`, the
//! `STLEdgeDataList` of `stlline.cpp`): a selected triangle and one of its
//! corners pick a topology edge (or a line or cluster of edges with equal
//! status) whose status is set to confirmed, candidate, excluded or
//! undefined, with one step of undo; external edges (a separate list of
//! point pairs) are added and deleted by selection, by lines and from the
//! edges; the vicinity of the selected triangle; moving the selected point;
//! and the files upstream reads and writes: edges, edge data, marked
//! triangles and AVL edge files.
//!
//! Upstream keeps the selection in the global `stldoctor` parameters; here
//! the selected triangle and node live on the geometry (`Clear` resets
//! them, as upstream resets the globals), and the other settings come in
//! [`StlDoctorParameters`]. The file functions take or return the file
//! contents instead of using fixed names in the working directory
//! (`edges.ng`, `markedtrigs.ng`).
//!
//! The external edges do not affect the edge analysis: upstream's calls of
//! `UseExternalEdges` in `SmoothNormals` and `BuildSmoothEdges` are
//! commented out, and only the visualization reads `useexternaledges`.
//!
//! Not ported: the functions that only print (`PrintSelectInfo`,
//! `ShowSelectedTrigChartnum`, `ShowSelectedTrigCoords`); the old
//! `STLEdgeDataList` functions `ResetCandidates` and `ConfirmCandidates`,
//! which upstream has commented out.
//!
//! Upstream reads its files with `>>` on an `ifstream`: after a failed read
//! the value is 0 and later reads leave their variables unchanged. That is
//! reproduced, except that variables upstream leaves uninitialized start at
//! 0 here.

use netgen_gprim::point::center2;
use netgen_gprim::{Point3, PointTree3, Vec3};
use netgen_mesh::cpp_io::{format_general, Istream};

use crate::doctor::StlDoctorParameters;
use crate::geom::StlGeometry;
use crate::line::{ED_CANDIDATE, ED_CONFIRMED, ED_EXCLUDED, ED_UNDEFINED};
use crate::tool::{get_dist_from_line, StlParameters};

/// `ifstream >>` with sticky failure: a failed read stores 0, later reads
/// change nothing.
struct CppIn<'a> {
    is: Istream<'a>,
    fail: bool,
}

impl<'a> CppIn<'a> {
    fn new(text: &'a str) -> Self {
        Self { is: Istream::new(text), fail: false }
    }

    fn int(&mut self, v: &mut i32) {
        if self.fail {
            return;
        }
        match self.is.try_int() {
            Some(x) => *v = x,
            None => {
                *v = 0;
                self.fail = true;
            }
        }
    }

    fn double(&mut self, v: &mut f64) {
        if self.fail {
            return;
        }
        match self.is.double() {
            Ok(x) => *v = x,
            Err(_) => {
                *v = 0.0;
                self.fail = true;
            }
        }
    }

    fn point(&mut self, p: &mut Point3) {
        for c in 0..3 {
            self.double(&mut p[c]);
        }
    }
}

/// `isspace` in the C locale.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

/// `atof`: the longest decimal number at the start (after white space), 0
/// if there is none. Upstream's `strtod` also reads `inf`, `nan` and
/// hexadecimal numbers, which are taken as no number here.
fn atof(buf: &[u8]) -> f64 {
    let n = buf.iter().position(|&c| c == 0).unwrap_or(buf.len());
    let s = &buf[..n];
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let start = i;
    if i < s.len() && matches!(s[i], b'+' | b'-') {
        i += 1;
    }
    let mut ndigits = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
        ndigits += 1;
    }
    if i < s.len() && s[i] == b'.' {
        i += 1;
        while i < s.len() && s[i].is_ascii_digit() {
            i += 1;
            ndigits += 1;
        }
    }
    if ndigits == 0 {
        return 0.0;
    }
    let mut end = i;
    if i < s.len() && matches!(s[i], b'e' | b'E') {
        let mut j = i + 1;
        if j < s.len() && matches!(s[j], b'+' | b'-') {
            j += 1;
        }
        if j < s.len() && s[j].is_ascii_digit() {
            while j < s.len() && s[j].is_ascii_digit() {
                j += 1;
            }
            end = j;
        }
    }
    std::str::from_utf8(&s[start..end]).ok().and_then(|t| t.parse().ok()).unwrap_or(0.0)
}

/// A character `istream` for the AVL edge files: `get`, `>> int`, `>> ch`
/// and `putback`, with C++'s `eofbit` and `failbit`.
struct CharIn<'a> {
    s: &'a [u8],
    pos: usize,
    eof: bool,
    fail: bool,
}

impl CharIn<'_> {
    fn good(&self) -> bool {
        !self.eof && !self.fail
    }

    /// `get(ch)`: `None` (and `ch` unchanged upstream) on failure.
    fn get(&mut self) -> Option<u8> {
        if !self.good() {
            self.fail = true;
            return None;
        }
        if self.pos >= self.s.len() {
            self.eof = true;
            self.fail = true;
            return None;
        }
        self.pos += 1;
        Some(self.s[self.pos - 1])
    }

    /// The `sentry` of a formatted read: skips white space.
    fn sentry(&mut self) -> bool {
        if !self.good() {
            self.fail = true;
            return false;
        }
        while self.pos < self.s.len() && is_space(self.s[self.pos]) {
            self.pos += 1;
        }
        if self.pos >= self.s.len() {
            self.eof = true;
            self.fail = true;
            return false;
        }
        true
    }

    /// `>> int`: `v` unchanged if the stream already failed, 0 on a
    /// malformed number.
    fn int(&mut self, v: &mut i32) {
        if !self.sentry() {
            return;
        }
        let start = self.pos;
        if matches!(self.s[self.pos], b'+' | b'-') {
            self.pos += 1;
        }
        let digits = self.pos;
        while self.pos < self.s.len() && self.s[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        if self.pos >= self.s.len() {
            self.eof = true;
        }
        let parsed = (self.pos > digits)
            .then(|| std::str::from_utf8(&self.s[start..self.pos]).ok().and_then(|t| t.parse().ok()))
            .flatten();
        match parsed {
            Some(x) => *v = x,
            None => {
                *v = 0;
                self.fail = true;
            }
        }
    }

    /// `>> ch` followed by `putback(ch)`: skips white space. `putback`
    /// clears `eofbit` first and fails on a failed stream.
    fn skip_ws(&mut self) {
        self.sentry();
        self.eof = false;
    }
}

/// Is the C string in `filter` from `start` equal to `pat`?
fn filter_is(filter: &[u8], start: usize, pat: &[u8]) -> bool {
    let tail = &filter[start..];
    let n = tail.iter().position(|&c| c == 0).unwrap_or(tail.len());
    &tail[..n] == pat
}

impl StlGeometry {
    // ---------------------------------------------------------------
    // selection
    // ---------------------------------------------------------------

    /// Selects triangle `trig` (`SetSelectTrig`).
    pub fn set_select_trig(&mut self, trig: i32) {
        self.selecttrig = trig;
    }

    /// The selected triangle, 0 if none (`GetSelectTrig`).
    pub fn select_trig(&self) -> i32 {
        self.selecttrig
    }

    /// Selects corner `n` (1 to 3) of the selected triangle
    /// (`SetNodeOfSelTrig`).
    pub fn set_node_of_sel_trig(&mut self, n: i32) {
        self.nodeofseltrig = n;
    }

    /// The selected corner of the selected triangle (`GetNodeOfSelTrig`).
    pub fn node_of_sel_trig(&self) -> i32 {
        self.nodeofseltrig
    }

    /// The side of the selected triangle starting at the selected corner.
    ///
    /// # Panics
    ///
    /// For a corner outside 1 to 3 (upstream reads past the triangle's
    /// points).
    fn selected_side(&self) -> (i32, i32) {
        let t = self.triangle(self.selecttrig);
        assert!((1..=3).contains(&self.nodeofseltrig), "node of the selected triangle out of range");
        (t.pnum(self.nodeofseltrig), t.pnum_mod(self.nodeofseltrig + 1))
    }

    fn selected_trig_valid(&self) -> bool {
        self.selecttrig >= 1 && self.selecttrig <= self.nt()
    }

    /// The edges selected by [`build_selected_edge`](Self::build_selected_edge)
    /// and its siblings (`SelectedMultiEdge`).
    pub fn selected_multi_edge(&self) -> &[[i32; 2]] {
        &self.selectedmultiedge
    }

    /// The edge branch of upstream's mouse selection
    /// (`VisualSceneSTLMeshing::MouseDblClick` for `selectmode` 1, 3 and
    /// 4): selects side `node` of triangle `trig`, builds the selected
    /// edge, line or cluster, and gives it the status `edgeselectmode`
    /// asks for. For another `selectmode` only the selection is set.
    pub fn select_edge(&mut self, trig: i32, node: i32, doctor: &StlDoctorParameters) {
        self.set_select_trig(trig);
        self.set_node_of_sel_trig(node);
        if !matches!(doctor.selectmode, 1 | 3 | 4) {
            return;
        }
        let t = self.triangle(trig);
        let ep = [t.pnum_mod(node), t.pnum_mod(node + 1)];
        match doctor.selectmode {
            1 => self.build_selected_edge(ep),
            3 => self.build_selected_multi_edge(ep),
            _ => self.build_selected_cluster(ep),
        }
        match doctor.edgeselectmode {
            1 => self.stl_doctor_undefined_edge(doctor),
            2 => self.stl_doctor_confirm_edge(doctor),
            3 => self.stl_doctor_candidate_edge(doctor),
            4 => self.stl_doctor_exclude_edge(doctor),
            _ => {}
        }
    }

    // ---------------------------------------------------------------
    // edge statuses (STLEdgeDataList)
    // ---------------------------------------------------------------

    /// The status of topology edge `en`.
    ///
    /// # Panics
    ///
    /// For edge 0, a point pair without topology edge (upstream reads
    /// before the edge array).
    fn edge_status(&self, en: i32) -> i32 {
        assert!(en >= 1, "no topology edge between the points");
        self.top_edge(en).status
    }

    /// Sets the status of the topology edge between the points. Upstream
    /// writes before the edge array for a pair without topology edge;
    /// that write is left out.
    fn set_edge_status_between(&mut self, ap1: i32, ap2: i32, status: i32) {
        let en = self.top_edge_num(ap1, ap2);
        if en >= 1 {
            self.top_edge_mut(en).status = status;
        }
    }

    /// Remembers the statuses for one undo step
    /// (`StoreEdgeData`, `STLEdgeDataList::Store`).
    pub fn store_edge_data(&mut self) {
        self.storedstatus = self.topedges.iter().map(|e| e.status).collect();
        self.edgedatastored = true;
    }

    /// Restores the remembered statuses if the number of edges is
    /// unchanged (`RestoreEdgeData`, `STLEdgeDataList::Restore`).
    pub fn restore_edge_data(&mut self) {
        if self.storedstatus.len() == self.topedges.len() {
            for (e, &s) in self.topedges.iter_mut().zip(&self.storedstatus) {
                e.status = s;
            }
        }
        self.edgedatastored = false;
    }

    /// Undoes the last change of statuses, once (`UndoEdgeChange`).
    pub fn undo_edge_change(&mut self) {
        if self.edgedatastored {
            self.restore_edge_data();
        }
    }

    /// Changes every status `status1` to `status2`
    /// (`STLEdgeDataList::ChangeStatus`).
    pub fn change_edge_status(&mut self, status1: i32, status2: i32) {
        for e in &mut self.topedges {
            if e.status == status1 {
                e.status = status2;
            }
        }
    }

    /// Number of confirmed topology edges (`GetNConfEdges`).
    pub fn n_conf_edges(&self) -> i32 {
        self.topedges.iter().filter(|e| e.status == ED_CONFIRMED).count() as i32
    }

    /// Number of topology edges with `status` at point `p`
    /// (`GetNEPPStat`).
    pub fn n_epp_stat(&self, p: i32, status: i32) -> i32 {
        (1..=self.n_top_edges_per_point(p))
            .filter(|&i| self.top_edge(self.top_edge_per_point(p, i)).status == status)
            .count() as i32
    }

    /// Appends to `line` the edges with the status of edge `ep1 ep2` that
    /// continue it through points with exactly two such edges, first from
    /// `ep1`, then from `ep2`, until the line closes
    /// (`STLEdgeDataList::BuildLineWithEdge`).
    pub fn build_line_with_edge(&self, ep1: i32, ep2: i32, line: &mut Vec<[i32; 2]>) {
        let status = self.edge_status(self.top_edge_num(ep1, ep2));
        let (mut pnew, mut ennew) = (0, 0);
        let mut closed = false;
        for j in 1..=2 {
            let mut p = if j == 1 { ep1 } else { ep2 };
            let pstart = p;
            let mut en = self.top_edge_num(ep1, ep2);
            let mut found = true;
            while found && !closed {
                found = false;
                if self.n_epp_stat(p, status) == 2 {
                    for i in 1..=self.n_top_edges_per_point(p) {
                        let epp = self.top_edge_per_point(p, i);
                        let e = self.top_edge(epp);
                        if epp != en && e.status == status {
                            pnew = if e.pts[0] == p { e.pts[1] } else { e.pts[0] };
                            ennew = epp;
                        }
                    }
                    if pnew == pstart {
                        closed = true;
                    } else {
                        line.push([p, pnew]);
                        p = pnew;
                        en = ennew;
                        found = true;
                    }
                }
            }
        }
    }

    /// Appends to `line` all edges with the status of edge `ep1 ep2`
    /// connected to the edges in `line`
    /// (`STLEdgeDataList::BuildClusterWithEdge`).
    ///
    /// As upstream, after appending an edge the search goes on from its
    /// far point with the remaining edge indices of that point.
    pub fn build_cluster_with_edge(&self, ep1: i32, ep2: i32, line: &mut Vec<[i32; 2]>) {
        let status = self.edge_status(self.top_edge_num(ep1, ep2));
        let exists = |p1: i32, p2: i32, line: &[[i32; 2]]| {
            line.iter().any(|e| (e[0] == p1 && e[1] == p2) || (e[0] == p2 && e[1] == p1))
        };
        let mut newend = 1;
        let mut ennew = 0;
        let mut changed = true;
        while changed {
            changed = false;
            for j in 1..=2 {
                let oldend = newend;
                newend = line.len();
                let mut k = oldend;
                while k <= line.len() {
                    let mut p = if j == 1 { line[k - 1][0] } else { line[k - 1][1] };
                    let mut en = self.top_edge_num(line[k - 1][0], line[k - 1][1]);
                    let mut i = 1;
                    while i <= self.n_top_edges_per_point(p) {
                        let mut pnew = 0;
                        let epp = self.top_edge_per_point(p, i);
                        let e = self.top_edge(epp);
                        if epp != en && e.status == status {
                            pnew = if e.pts[0] == p { e.pts[1] } else { e.pts[0] };
                            ennew = epp;
                        }
                        if pnew != 0 && !exists(p, pnew, line) {
                            changed = true;
                            line.push([p, pnew]);
                            p = pnew;
                            en = ennew;
                        }
                        i += 1;
                    }
                    k += 1;
                }
            }
        }
    }

    // ---------------------------------------------------------------
    // doctor edge commands
    // ---------------------------------------------------------------

    /// Stores the statuses, then gives the selected edge (`selectmode`
    /// 1) or the selected line or cluster (3, 4) `status`.
    fn set_selected_edges_status(&mut self, doctor: &StlDoctorParameters, status: i32) {
        self.store_edge_data();
        if self.selected_trig_valid() && self.nodeofseltrig != 0 {
            if doctor.selectmode == 1 {
                let (ap1, ap2) = self.selected_side();
                self.set_edge_status_between(ap1, ap2, status);
            } else if doctor.selectmode == 3 || doctor.selectmode == 4 {
                for i in 0..self.selectedmultiedge.len() {
                    let [ap1, ap2] = self.selectedmultiedge[i];
                    self.set_edge_status_between(ap1, ap2, status);
                }
            }
        }
    }

    /// Confirms the selected edge(s) (`STLDoctorConfirmEdge`).
    pub fn stl_doctor_confirm_edge(&mut self, doctor: &StlDoctorParameters) {
        self.set_selected_edges_status(doctor, ED_CONFIRMED);
    }

    /// Makes the selected edge(s) candidates (`STLDoctorCandidateEdge`).
    pub fn stl_doctor_candidate_edge(&mut self, doctor: &StlDoctorParameters) {
        self.set_selected_edges_status(doctor, ED_CANDIDATE);
    }

    /// Excludes the selected edge(s) (`STLDoctorExcludeEdge`).
    pub fn stl_doctor_exclude_edge(&mut self, doctor: &StlDoctorParameters) {
        self.set_selected_edges_status(doctor, ED_EXCLUDED);
    }

    /// Makes the selected edge(s) undefined (`STLDoctorUndefinedEdge`).
    pub fn stl_doctor_undefined_edge(&mut self, doctor: &StlDoctorParameters) {
        self.set_selected_edges_status(doctor, ED_UNDEFINED);
    }

    /// Makes all edges undefined, without storing them for undo
    /// (`STLDoctorSetAllUndefinedEdges`, `STLEdgeDataList::ResetAll`).
    pub fn stl_doctor_set_all_undefined_edges(&mut self) {
        for e in &mut self.topedges {
            e.status = ED_UNDEFINED;
        }
    }

    /// Candidates become undefined (`STLDoctorEraseCandidateEdges`).
    pub fn stl_doctor_erase_candidate_edges(&mut self) {
        self.store_edge_data();
        self.change_edge_status(ED_CANDIDATE, ED_UNDEFINED);
    }

    /// Candidates become confirmed (`STLDoctorConfirmCandidateEdges`).
    pub fn stl_doctor_confirm_candidate_edges(&mut self) {
        self.store_edge_data();
        self.change_edge_status(ED_CANDIDATE, ED_CONFIRMED);
    }

    /// Confirmed edges become candidates
    /// (`STLDoctorConfirmedToCandidateEdges`).
    pub fn stl_doctor_confirmed_to_candidate_edges(&mut self) {
        self.store_edge_data();
        self.change_edge_status(ED_CONFIRMED, ED_CANDIDATE);
    }

    /// Upstream only stores the statuses (`STLDoctorDirtyEdgesToCandidates`).
    pub fn stl_doctor_dirty_edges_to_candidates(&mut self) {
        self.store_edge_data();
    }

    /// Upstream only stores the statuses (`STLDoctorLongLinesToCandidates`).
    pub fn stl_doctor_long_lines_to_candidates(&mut self) {
        self.store_edge_data();
    }

    /// Rebuilds the mesh edges from the angles, forgetting the external
    /// edge undo (`STLDoctorBuildEdges`).
    pub fn stl_doctor_build_edges(&mut self, stlparam: &StlParameters) {
        self.clear_edges();
        self.find_edges_from_angles(stlparam);
    }

    /// Of the sides of the triangles within four neighbour steps of the
    /// selected triangle whose edge is not undefined, the nearest to the
    /// middle of the selected triangle's centre and selected corner;
    /// `[0, 0]` if there is none (`GetNearestSelectedDefinedEdge`).
    ///
    /// # Panics
    ///
    /// Without a valid selection (upstream reads an invalid triangle).
    pub fn nearest_selected_defined_edge(&self) -> [i32; 2] {
        let st = self.selecttrig;
        let t = self.triangle(st);
        assert!((1..=3).contains(&self.nodeofseltrig), "node of the selected triangle out of range");
        let pestimate = center2(&t.center, &self.point(t.pnum(self.nodeofseltrig)));
        let vic = self.get_vicinity(st, 4);
        let mut fedg = [0, 0];
        let mut mindist = 1e50;
        for &v in &vic {
            let t = self.triangle(v);
            for j in 1..=3 {
                let (a, b) = (t.pnum(j), t.pnum_mod(j + 1));
                let en = self.top_edge_num(a, b);
                if self.edge_status(en) != ED_UNDEFINED {
                    let mut p = pestimate;
                    let d = get_dist_from_line(&self.point(a), &self.point(b), &mut p);
                    if d < mindist {
                        mindist = d;
                        fedg = [a, b];
                    }
                }
            }
        }
        fedg
    }

    /// Selects the edge `ep`, or if it is undefined the nearest defined
    /// edge, and the line of edges with its status through it
    /// (`BuildSelectedMultiEdge`). Does nothing without topology edges or
    /// edges per point.
    pub fn build_selected_multi_edge(&mut self, ep: [i32; 2]) {
        self.build_selected(ep, false);
    }

    /// Selects the edge `ep` alone (`BuildSelectedEdge`). Does nothing
    /// without topology edges or edges per point.
    pub fn build_selected_edge(&mut self, ep: [i32; 2]) {
        if self.topedges.is_empty() || self.edgesperpoint.is_empty() {
            return;
        }
        self.selectedmultiedge.clear();
        self.selectedmultiedge.push(ep);
    }

    /// Selects the edge `ep`, or if it is undefined the nearest defined
    /// edge, and the cluster of edges with its status connected to it
    /// (`BuildSelectedCluster`). Does nothing without topology edges or
    /// edges per point.
    pub fn build_selected_cluster(&mut self, ep: [i32; 2]) {
        self.build_selected(ep, true);
    }

    fn build_selected(&mut self, mut ep: [i32; 2], cluster: bool) {
        if self.topedges.is_empty() || self.edgesperpoint.is_empty() {
            return;
        }
        self.selectedmultiedge.clear();
        let mut tenum = self.top_edge_num(ep[0], ep[1]);
        if self.edge_status(tenum) == ED_UNDEFINED {
            let epnew = self.nearest_selected_defined_edge();
            if epnew[0] != 0 {
                ep = epnew;
                tenum = self.top_edge_num(ep[0], ep[1]);
            }
        }
        self.selectedmultiedge.push(ep);
        if self.edge_status(tenum) == ED_UNDEFINED {
            return;
        }
        let mut line = std::mem::take(&mut self.selectedmultiedge);
        if cluster {
            self.build_cluster_with_edge(ep[0], ep[1], &mut line);
        } else {
            self.build_line_with_edge(ep[0], ep[1], &mut line);
        }
        self.selectedmultiedge = line;
    }

    // ---------------------------------------------------------------
    // edge files
    // ---------------------------------------------------------------

    /// Confirms the edges between the point pairs of an edges file
    /// (`ImportEdges`, which reads `edges.ng`): the number of edges, then
    /// two points per edge. Stores the statuses first.
    pub fn import_edges(&mut self, text: &str) {
        self.store_edge_data();
        let mut is = CppIn::new(text);
        let mut ne = 0;
        is.int(&mut ne);
        let mut eps = Vec::new();
        let mut p = Point3::default();
        for _ in 0..2 * ne.max(0) {
            is.point(&mut p);
            eps.push(p);
        }
        self.add_edges(&eps);
    }

    /// The confirmed edges as an edges file (`ExportEdges`, which writes
    /// `edges.ng`): their number, then their end points, 16 digits.
    pub fn export_edges(&self) -> String {
        let g = |v: f64| format_general(v, 16, false);
        let mut out = format!("{}\n", self.n_conf_edges());
        for e in self.topedges.iter().filter(|e| e.status == ED_CONFIRMED) {
            for j in 0..2 {
                let p = self.point(e.pts[j]);
                out += &format!("{} {} {}\n", g(p[0]), g(p[1]), g(p[2]));
            }
        }
        out
    }

    /// The statuses as an edge data file (`SaveEdgeData`,
    /// `STLEdgeDataList::Write`): the number of topology edges, then per
    /// edge its status and end points, 16 digits.
    pub fn save_edge_data(&self) -> String {
        let g = |v: f64| format_general(v, 16, false);
        let mut out = format!("{}\n", self.nte());
        for e in &self.topedges {
            let p1 = self.point(e.pts[0]);
            let p2 = self.point(e.pts[1]);
            out += &format!(
                "{} {} {} {} {} {} {}\n",
                e.status,
                g(p1[0]),
                g(p1[1]),
                g(p1[2]),
                g(p2[0]),
                g(p2[1]),
                g(p2[2])
            );
        }
        out
    }

    /// Sets the statuses from an edge data file, finding the edges by
    /// their end points (`LoadEdgeData`, `STLEdgeDataList::Read`). Stores
    /// the statuses first.
    pub fn load_edge_data(&mut self, text: &str) {
        self.store_edge_data();
        let mut is = CppIn::new(text);
        let mut nce = 0;
        is.int(&mut nce);
        let (mut p1, mut p2) = (Point3::default(), Point3::default());
        let mut status = 0;
        for _ in 0..nce.max(0) {
            is.int(&mut status);
            is.point(&mut p1);
            is.point(&mut p2);
            let pi1 = self.point_num(&p1);
            let pi2 = self.point_num(&p2);
            let ednum = self.top_edge_num(pi1, pi2);
            if ednum != 0 {
                self.top_edge_mut(ednum).status = status;
            }
        }
    }

    /// Confirms the edges of polylines in an AVL edge file
    /// (`ImportExternalEdges`, which despite its name sets statuses, not
    /// external edges). The file is scanned for `RECORDS=`, `UNITS=`
    /// (the count of what follows), `EDGE NODE NUMBERS` (point numbers,
    /// a negative one ending a polyline) and `EDGE POINT COORD IN DIR`
    /// with the direction and then 12 character fields in thousandths.
    /// Points not within 1e-6 of the bounding box diameter of exactly one
    /// geometry point are left out. Stores the statuses first.
    ///
    /// Upstream's 30 byte search window starts uninitialized, here zeroed
    /// (which matches nothing); `UNITS` and coordinates never read are 0
    /// here (uninitialized upstream). A node number of 0 or beyond the
    /// points makes upstream read out of bounds; here the node counts as
    /// not found. A pair without topology edge, where upstream writes
    /// before the edge array, is skipped.
    pub fn import_external_edges(&mut self, bytes: &[u8]) {
        const FLEN: usize = 30;
        let mut filter = [0u8; FLEN + 1];
        let mut buf = [0u8; 20];
        let mut inf = CharIn { s: bytes, pos: 0, eof: false, fail: false };
        let mut records = 0;
        let mut units = 0;
        let mut ch = 0u8;
        let mut importpoints: Vec<Point3> = Vec::new();
        let mut importlines: Vec<i32> = Vec::new();
        while inf.good() {
            if let Some(c) = inf.get() {
                ch = c;
            }
            filter.copy_within(1..FLEN, 0);
            filter[FLEN - 1] = ch;
            if filter_is(&filter, FLEN - 7, b"RECORDS") {
                if let Some(c) = inf.get() {
                    ch = c;
                }
                inf.int(&mut records);
            }
            if filter_is(&filter, FLEN - 5, b"UNITS") {
                if let Some(c) = inf.get() {
                    ch = c;
                }
                inf.int(&mut units);
            }
            if filter_is(&filter, FLEN - 17, b"EDGE NODE NUMBERS") {
                let mut nodenr = 0;
                importlines.resize(units.max(0) as usize, 0);
                for l in importlines.iter_mut() {
                    inf.int(&mut nodenr);
                    *l = nodenr;
                }
            }
            if filter_is(&filter, FLEN - 23, b"EDGE POINT COORD IN DIR") {
                let mut coord = 0;
                inf.int(&mut coord);
                importpoints.resize(units.max(0) as usize, Point3::default());
                inf.skip_ws();
                for i in 0..units.max(0) as usize {
                    for b in buf.iter_mut().take(12) {
                        if let Some(c) = inf.get() {
                            *b = c;
                        }
                    }
                    buf[12] = 0;
                    // upstream writes out of bounds for a direction outside 1..=3
                    if (1..=3).contains(&coord) {
                        importpoints[i][coord as usize - 1] = 1000. * atof(&buf);
                    }
                }
            }
        }
        let _ = records;

        let mut importpnums = vec![0; importpoints.len()];
        let mut bb = self.boundingbox;
        bb.increase(1.0);
        let mut ptree: PointTree3<i32> = PointTree3::new(bb.pmin(), bb.pmax());
        let gtol = self.boundingbox.diam() / 1e6;
        for i in 1..=self.np() {
            ptree.insert(&self.point(i), i);
        }
        let tol = Vec3::splat(gtol);
        for (i, p) in importpoints.iter().enumerate() {
            let pintersect = ptree.get_intersecting(&(*p - tol), &(*p + tol));
            importpnums[i] = if pintersect.len() == 1 { pintersect[0] } else { 0 };
        }

        self.store_edge_data();
        let mut oldp = 0;
        for &line in &importlines {
            let mut newp = line;
            let idx = newp.unsigned_abs() as usize;
            if idx == 0 || idx > importpnums.len() || importpnums[idx - 1] == 0 {
                newp = 0;
            }
            if oldp != 0 && newp != 0 {
                let a = importpnums[oldp as usize - 1];
                let b = importpnums[newp.unsigned_abs() as usize - 1];
                self.set_edge_status_between(a, b, ED_CONFIRMED);
            }
            oldp = if newp < 0 { 0 } else { newp };
        }
    }

    // ---------------------------------------------------------------
    // marked triangles
    // ---------------------------------------------------------------

    /// Adds a marked segment (`AddMarkedSeg`).
    pub fn add_marked_seg(&mut self, ap1: Point3, ap2: Point3) {
        self.markedsegs.push(ap1);
        self.markedsegs.push(ap2);
    }

    /// Number of marked segments (`GetNMarkedSegs`).
    pub fn n_marked_segs(&self) -> i32 {
        (self.markedsegs.len() / 2) as i32
    }

    /// Marked segment `i` (1-based) (`GetMarkedSeg`).
    pub fn marked_seg(&self, i: i32) -> (Point3, Point3) {
        let i = i as usize;
        (self.markedsegs[2 * i - 2], self.markedsegs[2 * i - 1])
    }

    /// Forgets the marked segments (`ClearMarkedSegs`).
    pub fn clear_marked_segs(&mut self) {
        self.markedsegs.clear();
    }

    /// The marks and marked segments as a marked triangles file
    /// (`SaveMarkedTrigs`, which writes `markedtrigs.ng`), six digits.
    pub fn save_marked_trigs(&self) -> String {
        let g = |v: f64| format_general(v, 6, false);
        let mut out = format!("{}\n", self.nt());
        for i in 1..=self.nt() {
            out += &format!("{}\n", self.marked_trig(i));
        }
        out += &format!("{}\n", self.n_marked_segs());
        for i in 1..=self.n_marked_segs() {
            let (a, b) = self.marked_seg(i);
            out += &format!("{} {} {}  {} {} {} \n", g(a[0]), g(a[1]), g(a[2]), g(b[0]), g(b[1]), g(b[2]));
        }
        out
    }

    /// Reads the marks from a marked triangles file and appends its marked
    /// segments (`LoadMarkedTrigs`, which reads `markedtrigs.ng`); does
    /// nothing if the triangle count is not the geometry's.
    ///
    /// As upstream, if the file ends among the marks, the segment count
    /// keeps the triangle count, and that many copies of the last point
    /// pair (zeros here, uninitialized upstream) are appended.
    pub fn load_marked_trigs(&mut self, text: &str) {
        let mut is = CppIn::new(text);
        let mut n = 0;
        is.int(&mut n);
        if n != self.nt() || n == 0 {
            return;
        }
        let mut m = 0;
        for i in 1..=n {
            is.int(&mut m);
            self.set_marked_trig(i, m);
        }
        is.int(&mut n);
        let (mut ap1, mut ap2) = (Point3::default(), Point3::default());
        for _ in 0..n.max(0) {
            is.point(&mut ap1);
            is.point(&mut ap2);
            self.add_marked_seg(ap1, ap2);
        }
    }

    /// The selected triangle's neighbours with the angles (in degrees)
    /// between the stored and between the geometric normals; upstream
    /// prints them (`NeighbourAnglesOfSelectedTrig`).
    pub fn neighbour_angles_of_selected_trig(&self) -> Vec<(i32, f64, f64)> {
        let st = self.selecttrig;
        if !self.selected_trig_valid() {
            return Vec::new();
        }
        let f = 180. / std::f64::consts::PI;
        (1..=self.n_neighbour_trigs(st))
            .map(|i| {
                let nb = self.neighbour_trig(st, i);
                (nb, f * self.trig_angle(st, nb), f * self.trig_geom_angle(st, nb))
            })
            .collect()
    }

    // ---------------------------------------------------------------
    // vicinity
    // ---------------------------------------------------------------

    /// One step of the neighbour search of `GetVicinity` and
    /// `CalcVicinity`. Upstream loops over as many neighbours as the
    /// triangle numbered like the position in the list has (a bug, which
    /// is reproduced); where that is more than the listed triangle has,
    /// upstream reads past its neighbours, and nothing is read here.
    fn vicinity_step(&self, list1: &[i32], marks: &mut [i32]) -> Vec<i32> {
        let mut list2 = Vec::new();
        for i in 1..=list1.len() {
            let row = &self.neighbourtrigs[list1[i - 1] as usize - 1];
            for k in 1..=self.n_neighbour_trigs(i as i32) {
                let nbtrig = row.get(k as usize - 1).copied().unwrap_or(0);
                if nbtrig != 0 && marks[nbtrig as usize - 1] == 0 {
                    list2.push(nbtrig);
                    marks[nbtrig as usize - 1] = 1;
                }
            }
        }
        list2
    }

    /// The triangles within `size` neighbour steps of `starttrig`,
    /// ascending (`GetVicinity`); empty for an invalid `starttrig`
    /// (upstream leaves the list unchanged, and reads out of bounds for a
    /// negative one).
    pub fn get_vicinity(&self, starttrig: i32, size: i32) -> Vec<i32> {
        if starttrig < 1 || starttrig > self.nt() {
            return Vec::new();
        }
        let mut vicarray = vec![0; self.nt() as usize];
        vicarray[starttrig as usize - 1] = 1;
        let mut list1 = vec![starttrig];
        let mut j = 0;
        while j < size {
            j += 1;
            list1 = self.vicinity_step(&list1, &mut vicarray);
        }
        (1..=self.nt()).filter(|&i| vicarray[i as usize - 1] != 0).collect()
    }

    /// Marks the triangles within `vicinity` neighbour steps of
    /// `starttrig` as the vicinity if `showvicinity` (`CalcVicinity`).
    ///
    /// The vicinity is resized to the triangles first even without
    /// `showvicinity`; new entries are 0 here (uninitialized upstream).
    /// Nothing happens for an invalid `starttrig` (upstream reads out of
    /// bounds for a negative one).
    pub fn calc_vicinity(&mut self, starttrig: i32, doctor: &StlDoctorParameters) {
        if starttrig < 1 || starttrig > self.nt() {
            return;
        }
        let nt = self.nt() as usize;
        self.vicinity.resize(nt, 0);
        if !doctor.showvicinity {
            return;
        }
        let mut marks = vec![0; nt];
        marks[starttrig as usize - 1] = 1;
        let mut list1 = vec![starttrig];
        let mut j = 0;
        while j < doctor.vicinity {
            j += 1;
            list1 = self.vicinity_step(&list1, &mut marks);
        }
        self.vicinity = marks;
    }

    /// Is triangle `trig` in the vicinity? 0 for an invalid number
    /// (`Vicinity`).
    pub fn vicinity(&self, trig: i32) -> i32 {
        if trig >= 1 && trig as usize <= self.vicinity.len() {
            self.vicinity[trig as usize - 1]
        } else {
            0
        }
    }

    // ---------------------------------------------------------------
    // points
    // ---------------------------------------------------------------

    /// Moves the selected corner of the selected triangle a fifth of the
    /// way to the mean of the other corners of its triangles
    /// (`MoveSelectedPointToMiddle`).
    pub fn move_selected_point_to_middle(&mut self) {
        if !self.selected_trig_valid() {
            return;
        }
        let (p, _) = self.selected_side();
        let mut pm = Point3::splat(0.0);
        let p0 = Point3::splat(0.0);
        let mut cnt = 0;
        for k in 1..=self.n_trigs_per_point(p) {
            let tr = self.triangle(self.trig_per_point(p, k));
            for j in 1..=3 {
                if tr.pnum(j) != p {
                    cnt += 1;
                    let q = self.point(tr.pnum(j));
                    for c in 0..3 {
                        pm[c] += q[c];
                    }
                }
            }
        }
        let origp = self.point(p);
        let fact = 0.2;
        self.points[p as usize - 1] = p0 + (fact * (1. / f64::from(cnt))) * (pm - p0) + (1. - fact) * (origp - p0);
    }

    // ---------------------------------------------------------------
    // external edges
    // ---------------------------------------------------------------

    /// Number of external edges (`NOExternalEdges`).
    pub fn n_external_edges(&self) -> i32 {
        self.externaledges.len() as i32
    }

    /// External edge `i` (1-based) (`GetExternalEdge`).
    pub fn external_edge(&self, i: i32) -> [i32; 2] {
        self.externaledges[i as usize - 1]
    }

    /// Appends the external edge `ap1 ap2`, even if it exists
    /// (`AddExternalEdge`).
    pub fn add_external_edge(&mut self, ap1: i32, ap2: i32) {
        self.externaledges.push([ap1, ap2]);
    }

    /// Removes the first external edge between the points, in either
    /// direction (`DeleteExternalEdge`).
    pub fn delete_external_edge(&mut self, ap1: i32, ap2: i32) {
        let n = self.externaledges.len();
        let mut found = false;
        for i in 1..=n {
            let e = self.externaledges[i - 1];
            if (e[0] == ap1 && e[1] == ap2) || (e[0] == ap2 && e[1] == ap1) {
                found = true;
            }
            if found && i < n {
                self.externaledges[i - 1] = self.externaledges[i];
            }
        }
        if found {
            self.externaledges.truncate(n - 1);
        }
    }

    /// Is there an external edge between the points? (`IsExternalEdge`)
    pub fn is_external_edge(&self, ap1: i32, ap2: i32) -> bool {
        self.externaledges.iter().any(|e| (e[0] == ap1 && e[1] == ap2) || (e[0] == ap2 && e[1] == ap1))
    }

    fn add_external_edge_if_new(&mut self, ap1: i32, ap2: i32) {
        if !self.is_external_edge(ap1, ap2) {
            self.add_external_edge(ap1, ap2);
        }
    }

    /// Remembers the external edges for one undo step
    /// (`StoreExternalEdges`).
    pub fn store_external_edges(&mut self) {
        self.storedexternaledges = self.externaledges.clone();
        self.undoexternaledges = true;
    }

    /// Restores the remembered external edges (`RestoreExternalEdges`).
    pub fn restore_external_edges(&mut self) {
        self.externaledges = self.storedexternaledges.clone();
    }

    /// Undoes the last change of external edges, once
    /// (`UndoExternalEdges`).
    pub fn undo_external_edges(&mut self) {
        if !self.undoexternaledges {
            return;
        }
        self.restore_external_edges();
        self.undoexternaledges = false;
    }

    /// Makes the selected side an external edge
    /// (`AddExternalEdgeAtSelected`).
    pub fn add_external_edge_at_selected(&mut self) {
        self.store_external_edges();
        if self.selected_trig_valid() {
            let (ap1, ap2) = self.selected_side();
            self.add_external_edge_if_new(ap1, ap2);
        }
    }

    /// Removes the external edge at the selected side
    /// (`DeleteExternalEdgeAtSelected`).
    pub fn delete_external_edge_at_selected(&mut self) {
        self.store_external_edges();
        if self.selected_trig_valid() {
            let (ap1, ap2) = self.selected_side();
            if self.is_external_edge(ap1, ap2) {
                self.delete_external_edge(ap1, ap2);
            }
        }
    }

    /// Removes the external edges at the sides of the triangles in the
    /// vicinity, if `showvicinity` and the vicinity fits the triangles
    /// (`DeleteExternalEdgeInVicinity`).
    pub fn delete_external_edge_in_vicinity(&mut self, doctor: &StlDoctorParameters) {
        self.store_external_edges();
        if !doctor.showvicinity || self.vicinity.len() != self.nt() as usize {
            return;
        }
        for i in 1..=self.nt() {
            if self.vicinity[i as usize - 1] != 0 {
                for j in 1..=3 {
                    let t = self.triangle(i);
                    let (ap1, ap2) = (t.pnum(j), t.pnum_mod(j + 1));
                    if self.is_external_edge(ap1, ap2) {
                        self.delete_external_edge(ap1, ap2);
                    }
                }
            }
        }
    }

    /// Replaces the external edges by the mesh edges
    /// (`BuildExternalEdgesFromEdges`).
    pub fn build_external_edges_from_edges(&mut self) {
        self.store_external_edges();
        self.externaledges = self.edges.iter().map(|e| e.pts).collect();
    }

    /// Adds the segments of the lines selected by `pred` as external
    /// edges, if new.
    fn add_lines_to_external_edges(&mut self, pred: impl Fn(&Self, usize) -> bool) {
        for i in 0..self.lines.len() {
            if pred(self, i) {
                for j in 1..self.lines[i].pts.len() {
                    let (ap1, ap2) = (self.lines[i].pts[j - 1], self.lines[i].pts[j]);
                    self.add_external_edge_if_new(ap1, ap2);
                }
            }
        }
    }

    /// Adds the segments of closed lines as external edges
    /// (`AddClosedLinesToExternalEdges`).
    pub fn add_closed_lines_to_external_edges(&mut self) {
        self.store_external_edges();
        self.add_lines_to_external_edges(|g, i| g.lines[i].start_p() == g.lines[i].end_p());
    }

    /// Adds the segments of lines at least `dirtytrigfact` times the
    /// bounding box diameter long as external edges
    /// (`AddLongLinesToExternalEdges`; upstream uses `dirtytrigfact`, not
    /// `longlinefact`).
    pub fn add_long_lines_to_external_edges(&mut self, doctor: &StlDoctorParameters) {
        self.store_external_edges();
        let diamfact = doctor.dirtytrigfact;
        let diam = self.boundingbox.diam();
        self.add_lines_to_external_edges(|g, i| g.lines[i].length(&g.points) >= diamfact * diam);
    }

    /// Adds the segments of lines with an end at more than one edge as
    /// external edges (`AddAllNotSingleLinesToExternalEdges`). Builds the
    /// edges per point if there are none.
    pub fn add_all_not_single_lines_to_external_edges(&mut self) {
        self.store_external_edges();
        self.ensure_edges_per_point();
        self.add_lines_to_external_edges(|g, i| {
            g.n_edges_per_point(g.lines[i].start_p()) > 1 || g.n_edges_per_point(g.lines[i].end_p()) > 1
        });
    }

    /// Removes the external edges of lines with at most two segments or
    /// closed with three (`DeleteDirtyExternalEdges`).
    pub fn delete_dirty_external_edges(&mut self) {
        self.store_external_edges();
        for i in 0..self.lines.len() {
            let l = &self.lines[i];
            if l.np() <= 3 || (l.start_p() == l.end_p() && l.np() == 4) {
                for j in 1..self.lines[i].pts.len() {
                    let (ap1, ap2) = (self.lines[i].pts[j - 1], self.lines[i].pts[j]);
                    if self.is_external_edge(ap1, ap2) {
                        self.delete_external_edge(ap1, ap2);
                    }
                }
            }
        }
    }

    /// If the selected side is a mesh edge, makes it and the mesh edges
    /// continuing it through points with two edges external edges, in
    /// both directions until an edge is already external
    /// (`AddExternalEdgesFromGeomLine`). Builds the edges per point if
    /// there are none.
    pub fn add_external_edges_from_geom_line(&mut self) {
        self.store_external_edges();
        if !self.selected_trig_valid() {
            return;
        }
        let (ap1, ap2) = self.selected_side();
        self.ensure_edges_per_point();
        if !self.is_edge(ap1, ap2) {
            return;
        }
        let edgenum = self.is_edge_num(ap1, ap2);
        self.add_external_edge_if_new(ap1, ap2);
        for start in [ap1, ap2] {
            let mut startp = start;
            let mut laste = edgenum;
            loop {
                if self.n_edges_per_point(startp) != 2 {
                    break;
                }
                laste = if self.edge_per_point(startp, 1) != laste {
                    self.edge_per_point(startp, 1)
                } else {
                    self.edge_per_point(startp, 2)
                };
                let [np1, np2] = self.edge(laste).pts;
                let noend = !self.is_external_edge(np1, np2);
                if noend {
                    self.add_external_edge(np1, np2);
                }
                startp = if np1 != startp { np1 } else { np2 };
                if !noend {
                    break;
                }
            }
        }
    }

    /// Appends the external edges to the mesh edges, without updating the
    /// edges per point (`UseExternalEdges`).
    pub fn use_external_edges(&mut self) {
        for i in 0..self.externaledges.len() {
            let [ap1, ap2] = self.externaledges[i];
            self.add_edge_points(ap1, ap2);
        }
    }

    /// Appends the mesh edge `ap1 ap2` with the triangles left and right
    /// of it, without updating the edges per point (`AddEdge`); returns
    /// its number.
    pub fn add_edge(&mut self, ap1: i32, ap2: i32) -> i32 {
        self.add_edge_points(ap1, ap2)
    }
}
