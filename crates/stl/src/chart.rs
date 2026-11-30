//! The atlas of charts (`stlgeomchart.cpp`): each chart grows from an
//! unmarked triangle over neighbours whose normals stay within the chart
//! angle and whose boundary does not fold over in the chart plane; outer
//! charts extend it with the outer angle.

use netgen_gprim::{dist2, math, min2};
use netgen_mesh::Mesh;
use netgen_meshing::params::MeshingParameters;

use crate::geom::StlGeometry;
use crate::tool::{StlBoundary, StlChart, StlParameters, STLDOCTOR_SPIRALCHECK};

impl StlGeometry {
    /// Builds the atlas and restricts the mesh size by the distance of the
    /// chart boundaries (`MakeAtlas`).
    pub(crate) fn make_atlas(&mut self, mesh: &mut Mesh, mparam: &MeshingParameters, stlparam: &StlParameters) {
        let h = mparam.maxh;
        let bb = self.boundingbox;
        let atlasminh = 5e-3 * netgen_gprim::dist(bb.pmin(), bb.pmax());
        if self.nt() > 50000 {
            mesh.set_global_h(min2(0.05 * netgen_gprim::dist(bb.pmin(), bb.pmax()), mparam.maxh));
        }
        self.atlas.clear();
        self.clear_spiral_points();
        self.build_smooth_edges();

        let chartangle = stlparam.chartangle / 180. * std::f64::consts::PI;
        let outerchartangle = stlparam.outerchartangle / 180. * std::f64::consts::PI;
        let coschartangle = math::cos(chartangle);
        let cosouterchartangle = math::cos(outerchartangle);
        let cosouterchartanglehalf = math::cos(0.5 * outerchartangle);

        let nt = self.nt();
        let np = self.np() as usize;
        let mut outermark = vec![0; nt as usize];
        let mut pointstochart = vec![0; np];
        let mut innerpointstochart = vec![0; np];
        let mut chartpointchecked = vec![0; np];
        let mut chartdistacttrigs = vec![0; nt as usize];
        let mut chartbound = StlBoundary::new();
        self.chartmark = vec![0; nt as usize];

        let mut lastunmarked = 1;
        let mut markedtrigcnt = 0;
        while markedtrigcnt < nt {
            self.atlas.push(StlChart::new());
            let chartnum = self.n_charts();
            let ci = chartnum as usize - 1;
            let prelastunmarked = lastunmarked;
            let mut found = false;
            for j in lastunmarked..=nt {
                if self.marker(j) == 0 {
                    found = true;
                    lastunmarked = j;
                    break;
                }
            }
            let mut innerchartpoints: Vec<i32> = Vec::new();
            chartbound.clear();
            assert!(found, "Make Atlas, no starttrig found");
            let starttrig = lastunmarked;
            let startp = self.point(self.triangle(starttrig).p(0));
            let sn = self.triangle(starttrig).normal();
            self.atlas[ci].set_normal(startp, sn);
            self.set_marker(starttrig, chartnum);
            markedtrigcnt += 1;
            self.atlas[ci].charttrigs.push(starttrig);
            chartbound.add_triangle(self, &self.atlas[ci], self.triangle(starttrig));
            for i in 0..3 {
                let pi = self.triangle(starttrig).p(i) as usize - 1;
                innerpointstochart[pi] = chartnum;
                pointstochart[pi] = chartnum;
                innerchartpoints.push(pi as i32 + 1);
            }

            // inner chart
            let mut changed = true;
            let mut oldstartic = 1;
            while changed {
                changed = false;
                let oldstartic2 = oldstartic;
                oldstartic = self.atlas[ci].nt();
                for ic in oldstartic2..=oldstartic {
                    let i = self.atlas[ci].trig(ic);
                    if self.marker(i) != chartnum {
                        continue;
                    }
                    for j in 1..=self.n_neighbour_trigs(i) {
                        let nt_ = self.neighbour_trig(i, j);
                        let (np1, np2) = self.triangle(i).neighbour_points(self.triangle(nt_));
                        if self.marker(nt_) != 0 || self.is_edge(np1, np2) {
                            continue;
                        }
                        let n2 = self.triangle(nt_).normal();
                        if n2 * sn < coschartangle {
                            continue;
                        }
                        let mut accepted = true;
                        for k in 1..=self.n_neighbour_trigs(nt_) {
                            let nnt = self.neighbour_trig(nt_, k);
                            if self.marker(nnt) != chartnum {
                                let (nnp1, nnp2) = self.triangle(nt_).neighbour_points(self.triangle(nnt));
                                accepted = chartbound.test_seg(&self.atlas[ci], &self.point(nnp1), &self.point(nnp2));
                                let n3 = self.triangle(nnt).normal();
                                if n3 * sn >= coschartangle && self.is_smooth_edge(nnp1, nnp2) {
                                    accepted = true;
                                }
                            }
                            if !accepted {
                                break;
                            }
                        }
                        if accepted {
                            self.set_marker(nt_, chartnum);
                            changed = true;
                            markedtrigcnt += 1;
                            self.atlas[ci].charttrigs.push(nt_);
                            chartbound.add_triangle(self, &self.atlas[ci], self.triangle(nt_));
                            for k in 0..3 {
                                let pi = self.triangle(nt_).p(k) as usize - 1;
                                if innerpointstochart[pi] != chartnum {
                                    innerpointstochart[pi] = chartnum;
                                    pointstochart[pi] = chartnum;
                                    innerchartpoints.push(pi as i32 + 1);
                                }
                            }
                        }
                    }
                }
            }
            let innerchartpts: Vec<_> = innerchartpoints.iter().map(|&p| self.point(p)).collect();

            // outer chart
            outermark[starttrig as usize - 1] = chartnum;
            changed = true;
            oldstartic = 1;
            while changed {
                changed = false;
                let oldstartic2 = oldstartic;
                oldstartic = self.atlas[ci].nt();
                for ic in oldstartic2..=oldstartic {
                    let i = self.atlas[ci].trig(ic);
                    if outermark[i as usize - 1] != chartnum {
                        continue;
                    }
                    for j in 1..=self.n_neighbour_trigs(i) {
                        let nt_ = self.neighbour_trig(i, j);
                        if outermark[nt_ as usize - 1] == chartnum {
                            continue;
                        }
                        let (np1, np2) = self.triangle(i).neighbour_points(self.triangle(nt_));
                        if self.is_edge(np1, np2) {
                            continue;
                        }
                        let n2 = self.triangle(nt_).normal();
                        if n2 * sn < cosouterchartangle {
                            continue;
                        }
                        let mut accepted = true;
                        let gn = self.triangle(nt_).geom_normal(&self.points);
                        let gnlen = gn.length();
                        let isdirtytrig = n2 * gn <= cosouterchartanglehalf * gnlen;
                        if STLDOCTOR_SPIRALCHECK && !isdirtytrig {
                            for k in 1..=self.n_neighbour_trigs(nt_) {
                                let nnt = self.neighbour_trig(nt_, k);
                                if outermark[nnt as usize - 1] != chartnum {
                                    let (nnp1, nnp2) = self.triangle(nt_).neighbour_points(self.triangle(nnt));
                                    accepted =
                                        chartbound.test_seg(&self.atlas[ci], &self.point(nnp1), &self.point(nnp2));
                                    let n3 = self.triangle(nnt).normal();
                                    if n3 * sn >= cosouterchartangle && self.is_smooth_edge(nnp1, nnp2) {
                                        accepted = true;
                                    }
                                }
                                if !accepted {
                                    break;
                                }
                            }
                        }
                        if accepted {
                            let ntrig = self.triangle(nt_);
                            accepted = (1..=3).any(|k| innerpointstochart[ntrig.pnum(k) as usize - 1] == chartnum);
                            if !accepted {
                                'pts: for k in 0..3 {
                                    let pt = self.point(ntrig.p(k));
                                    let hh = mesh.get_h(pt, 1);
                                    let h2 = hh * hh;
                                    for q in &innerchartpts {
                                        if dist2(&pt, q) < 4. * h2 {
                                            accepted = true;
                                            break 'pts;
                                        }
                                    }
                                }
                            }
                        }
                        if accepted {
                            changed = true;
                            outermark[nt_ as usize - 1] = chartnum;
                            if self.marker(nt_) != chartnum {
                                chartbound.add_triangle(self, &self.atlas[ci], self.triangle(nt_));
                                self.atlas[ci].outertrigs.push(nt_);
                                for k in 0..3 {
                                    let p = self.triangle(nt_).p(k) as usize - 1;
                                    if pointstochart[p] != chartnum {
                                        pointstochart[p] = chartnum;
                                    }
                                }
                            }
                        }
                    }
                }
            }

            let mut dirtycharttrigs = self.dirty_chart_trigs(chartnum, ci, &outermark, &mut chartpointchecked);
            let nct = self.atlas[ci].n_chart_t() as usize;
            if !dirtycharttrigs.is_empty() && (dirtycharttrigs.len() != nct || dirtycharttrigs.len() != 1) {
                if dirtycharttrigs.len() == nct && dirtycharttrigs.len() != 1 {
                    dirtycharttrigs.pop();
                }
                for &k in &dirtycharttrigs {
                    let tn = self.atlas[ci].chart_trig(k);
                    outermark[tn as usize - 1] = 0;
                    self.set_marker(tn, 0);
                    markedtrigcnt -= 1;
                }
                self.atlas[ci].move_to_outer_chart(&dirtycharttrigs);
                lastunmarked = prelastunmarked;
            }
            chartbound.delete_search_tree();
            self.restrict_h_chart_dist_one_chart(chartnum, &mut chartdistacttrigs, mesh, h, 0.5, atlasminh, stlparam);
        }

        self.outerchartspertrig = vec![Vec::new(); nt as usize];
        for i in 1..=self.n_charts() {
            for j in 1..=self.chart(i).nt() {
                let tn = self.chart(i).trig(j);
                self.outerchartspertrig[tn as usize - 1].push(i);
            }
        }
        // bubble sort, like upstream
        for oc in &mut self.outerchartspertrig {
            let n = oc.len();
            for _ in 1..n {
                for j in 1..n {
                    if oc[j] < oc[j - 1] {
                        oc.swap(j - 1, j);
                    }
                }
            }
        }
        mesh.set_global_h(mparam.maxh);
        mesh.set_minimal_h(mparam.minh);
        self.add_cone_and_spiral_edges();
        let mut atlas = std::mem::take(&mut self.atlas);
        for chart in &mut atlas {
            chart.build_inner_search_tree(self);
        }
        self.atlas = atlas;
    }

    /// The chart triangles (local positions) next to triangles in neither
    /// the chart nor its outer chart, or at points where the charts wrap
    /// around (`GetDirtyChartTrigs`).
    fn dirty_chart_trigs(
        &self,
        chartnum: i32,
        ci: usize,
        outermark: &[i32],
        chartpointchecked: &mut [i32],
    ) -> Vec<i32> {
        let chart = &self.atlas[ci];
        let mut dirtytrigs: Vec<i32> = Vec::new();
        let outside = |t: i32| self.chart_nr(t) != chartnum && outermark[t as usize - 1] != chartnum;
        for j in 1..=chart.n_chart_t() {
            let t = chart.chart_trig(j);
            for k in 1..=self.n_neighbour_trigs(t) {
                let nt = self.neighbour_trig(t, k);
                if outside(nt) {
                    let (np1, np2) = self.triangle(t).neighbour_points(self.triangle(nt));
                    if !self.is_edge(np1, np2) {
                        dirtytrigs.push(j);
                        break;
                    }
                }
            }
        }
        for j in (1..=chart.n_chart_t()).rev() {
            let t = chart.chart_trig(j);
            for k in 0..3 {
                let pn = self.triangle(t).p(k);
                let checkpoint = self.trigsperpoint[pn as usize - 1].iter().any(|&tp| tp != t && outside(tp));
                if !checkpoint {
                    continue;
                }
                chartpointchecked[pn as usize - 1] = chartnum;
                let mut trigsaroundp = self.sorted_triangles_around_point(pn, t);
                trigsaroundp.push(t);
                let sz = trigsaroundp.len();
                let mut problem = false;
                for l in 2..sz {
                    let (tn1, tn2) = (trigsaroundp[l - 2], trigsaroundp[l - 1]);
                    let (ap1, ap2) = self.triangle(tn1).neighbour_points(self.triangle(tn2));
                    if self.is_edge(ap1, ap2) {
                        break;
                    }
                    if outside(tn2) {
                        problem = true;
                    }
                }
                for l in (2..sz).rev() {
                    let (tn1, tn2) = (trigsaroundp[l], trigsaroundp[l - 1]);
                    let (ap1, ap2) = self.triangle(tn1).neighbour_points(self.triangle(tn2));
                    if self.is_edge(ap1, ap2) {
                        break;
                    }
                    if outside(tn2) {
                        problem = true;
                    }
                }
                if problem && !dirtytrigs.contains(&j) {
                    dirtytrigs.push(j);
                    break;
                }
            }
        }
        dirtytrigs
    }
}
