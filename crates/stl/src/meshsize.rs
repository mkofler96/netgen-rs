//! Mesh size restrictions and projections (`stlgeommesh.cpp`), and the
//! geometry interface the surface optimizers use (`STLGeometry`'s
//! `GetNormal`, `ProjectPointGI`, `PointBetween`, `PointBetweenEdge`).

use netgen_gprim::{dist2, Point3, PointTree3, Vec3};
use netgen_mesh::{EdgePointGeomInfo, Mesh, PointGeomInfo};
use netgen_meshing::geometry::{RefinementGeometry, SurfaceGeometry};
use netgen_meshing::params::MeshingParameters;

use crate::geom::StlGeometry;
use crate::tool::StlParameters;

impl StlGeometry {
    /// Restricts the mesh size by close edges, edge angles, chart
    /// distances and line lengths, as enabled (`RestrictLocalH`).
    pub(crate) fn restrict_local_h(
        &mut self,
        mesh: &mut Mesh,
        gh: f64,
        stlparam: &StlParameters,
        mparam: &MeshingParameters,
    ) {
        if stlparam.resthsurfcurvenable {
            self.restrict_h_surface_curvature(mesh, gh, stlparam.resthsurfcurvfac);
        }
        if let Some(closeedgefac) = mparam.closeedgefac {
            self.restrict_h_close_edges(mesh, closeedgefac);
        }
        if stlparam.resthedgeangleenable {
            self.restrict_h_edge_angle(mesh, stlparam.resthedgeanglefac);
        }
        if stlparam.resthchartdistenable {
            let mut acttrigs = vec![0; self.nt() as usize];
            for i in 1..=self.n_charts() {
                self.restrict_h_chart_dist_one_chart(i, &mut acttrigs, mesh, gh, 1., 0., stlparam);
            }
        }
        if stlparam.resthlinelengthenable {
            let linefact = 1. / stlparam.resthlinelengthfac;
            for i in 1..=self.n_lines() {
                let l = self.line(i).length(&self.points);
                let pp1 = self.point(self.line(i).start_p());
                let pp2 = self.point(self.line(i).end_p());
                if l != 0.0 {
                    mesh.restrict_local_h(pp1, l * linefact, 1);
                    mesh.restrict_local_h(pp2, l * linefact, 1);
                }
            }
        }
    }

    /// The surface curvature part of `RestrictLocalH`: along each edge
    /// between triangles that is not a mesh edge, the radius of the
    /// cylinder through both triangles over `resthsurfcurvfac`. Like
    /// upstream, both heights are those of the triangle itself (its
    /// "neighbour's opposite point" is its own).
    fn restrict_h_surface_curvature(&self, mesh: &mut Mesh, _gh: f64, fac: f64) {
        let bb = *self.bounding_box();
        let objectsize = bb.diam();
        let geometryignoreedgelength = objectsize * 1e-5;
        let dist_from_line = |lp1: Point3, lp2: Point3, p: Point3| {
            let vn = lp2 - lp1;
            let v1 = p - lp1;
            let vnl = vn.length();
            if vnl == 0.0 {
                netgen_gprim::dist(&lp1, &p)
            } else {
                vn.cross(&v1).length() / vnl
            }
        };
        for i in 1..=self.nt() {
            let trig = self.triangle(i).clone();
            let n = trig.normal();
            for j in 1..=3 {
                let nb = self.neighbour_trig(i, j);
                let nt = self.triangle(nb).clone();
                let Some((ap1, ap2, p3)) = trig.neighbour_points_and_opposite(&nt) else { continue };
                if self.is_edge(ap1, ap2) {
                    continue;
                }
                let p4 = trig.pnum(1) + trig.pnum(2) + trig.pnum(3) - ap1 - ap2;
                let (p1p, p2p, p3p, p4p) = (self.point(ap1), self.point(ap2), self.point(p3), self.point(p4));
                let h1 = dist_from_line(p1p, p2p, p4p);
                let h2 = dist_from_line(p1p, p2p, p3p);
                let diaglen = netgen_gprim::dist(&p1p, &p2p);
                if diaglen < geometryignoreedgelength {
                    continue;
                }
                let rzyl = netgen_gprim::geomtest3d::compute_cylinder_radius_normals(&n, &nt.normal(), h1, h2);
                if h1 < 1e-3 * diaglen && h2 < 1e-3 * diaglen {
                    continue;
                }
                if h1 < 1e-5 * objectsize && h2 < 1e-5 * objectsize {
                    continue;
                }
                let localh = rzyl / fac;
                if localh < objectsize {
                    mesh.restrict_local_h_line(p1p, p2p, localh, 1);
                }
            }
        }
    }

    /// The edge angle part of `RestrictLocalH`: at points inside lines,
    /// the radius of the circle through the two edges over
    /// `resthedgeanglefac`.
    fn restrict_h_edge_angle(&self, mesh: &mut Mesh, fac: f64) {
        for i in 1..=self.np() {
            if self.n_edges_per_point(i) != 2 || self.is_line_end_point(i) {
                continue;
            }
            let e1 = self.edge(self.edge_per_point(i, 1));
            let e2 = self.edge(self.edge_per_point(i, 2));
            let (lp1, lp2) = if e1.pts[1] == e2.pts[0] || e1.pts[0] == e2.pts[1] { (1, 2) } else { (2, 1) };
            let v1 = self.point(e1.pts[1]) - self.point(e1.pts[0]);
            let v2 = self.point(e2.pnum(lp2)) - self.point(e2.pnum(lp1));
            let rzyl = netgen_gprim::geomtest3d::compute_cylinder_radius_normals(&v1, &v2, v1.length(), v2.length());
            let localh = rzyl / fac;
            if localh != 0.0 {
                mesh.restrict_local_h(self.point(i), localh, 1);
            }
        }
    }

    /// The close edges part of `RestrictLocalH`.
    fn restrict_h_close_edges(&self, mesh: &mut Mesh, closeedgefac: f64) {
        let disttohfact = (10.0 / closeedgefac) * (10.0 / closeedgefac);
        let bb = self.boundingbox;
        let one = Vec3::splat(1.0);
        let mut lsearchtree: netgen_gprim::BoxTree<3, i32> =
            netgen_gprim::BoxTree::new(&(*bb.pmin() - one), &(*bb.pmax() + one));
        let nl = self.n_lines();
        let mut pmins = Vec::new();
        let mut pmaxs = Vec::new();
        for i in 1..=nl {
            let mut maxhline: f64 = 0.0;
            let l1 = self.line(i);
            let mut pmin = self.point(l1.start_p());
            let mut pmax = pmin;
            for j in 2..=l1.np() {
                let px = self.point(l1.pnum(j));
                maxhline = netgen_gprim::max2(maxhline, mesh.get_h(px, 1));
                pmin.set_to_min(&px);
                pmax.set_to_max(&px);
            }
            let mut b = netgen_gprim::Box3d::from_points(&pmin, &pmax);
            b.increase(maxhline);
            lsearchtree.insert(&b.pmin(), &b.pmax(), i);
            pmins.push(b.pmin());
            pmaxs.push(b.pmax());
        }
        for i in 1..=nl {
            let linenums = lsearchtree.get_intersecting(&pmins[i as usize - 1], &pmaxs[i as usize - 1]);
            let l1 = self.line(i);
            for j in 1..=l1.np() {
                let p3p1 = self.point(l1.pnum(j));
                let h1 = mesh.get_h(p3p1, 1);
                let h1 = h1 * h1;
                for &k in &linenums {
                    if k <= i {
                        continue;
                    }
                    let l2 = self.line(k);
                    for l in 1..=l2.np() {
                        let p3p2 = self.point(l2.pnum(l));
                        let h2 = mesh.get_h(p3p2, 1);
                        let h2 = h2 * h2;
                        let d = dist2(&p3p1, &p3p2) * disttohfact;
                        if d > 1e-12 {
                            if d < h1 {
                                mesh.restrict_local_h(p3p1, d.sqrt(), 1);
                            }
                            if d < h2 {
                                mesh.restrict_local_h(p3p2, d.sqrt(), 1);
                            }
                        }
                    }
                }
            }
        }
    }

    /// Restricts the size at the inner boundary of chart `chartnum` to the
    /// distance to its outer boundary, and records both boundaries
    /// (`RestrictHChartDistOneChart`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn restrict_h_chart_dist_one_chart(
        &mut self,
        chartnum: i32,
        acttrigs: &mut [i32],
        mesh: &mut Mesh,
        gh: f64,
        fact: f64,
        minh: f64,
        stlparam: &StlParameters,
    ) {
        let limessafety = stlparam.resthchartdistfac * fact;
        let divisions = 10;
        let mut limes1: Vec<i32> = Vec::new();
        let mut limes2: Vec<i32> = Vec::new();
        let mut plimes1: Vec<Point3> = Vec::new();
        let mut plimes2: Vec<Point3> = Vec::new();
        let ci = chartnum as usize - 1;
        self.atlas[ci].olimit.clear();
        self.atlas[ci].ilimit.clear();
        let interp = |p3p1: Point3, p3p2: Point3, di: i32| {
            let f1 = f64::from(di) / (f64::from(divisions) + 1.);
            let f2 = (f64::from(divisions) + 1. - f64::from(di)) / (f64::from(divisions) + 1.);
            Point3::new(p3p1[0] * f1 + p3p2[0] * f2, p3p1[1] * f1 + p3p2[1] * f2, p3p1[2] * f1 + p3p2[2] * f2)
        };
        for j in 1..=self.atlas[ci].n_chart_t() {
            let t = self.atlas[ci].chart_trig(j);
            let tt = self.triangle(t).clone();
            for k in 1..=self.n_neighbour_trigs(t) {
                let nt = self.neighbour_trig(t, k);
                if self.chart_nr(nt) == chartnum {
                    continue;
                }
                let (np1, np2) = tt.neighbour_points(self.triangle(nt));
                if self.is_edge(np1, np2) || self.spiral_point(np1) || self.spiral_point(np2) {
                    continue;
                }
                let p3p1 = self.point(np1);
                let p3p2 = self.point(np2);
                if !limes1.contains(&np1) {
                    limes1.push(np1);
                    plimes1.push(p3p1);
                }
                if !limes1.contains(&np2) {
                    limes1.push(np2);
                    plimes1.push(p3p2);
                }
                self.atlas[ci].ilimit.push([np1, np2]);
                for di in 1..=divisions {
                    plimes1.push(interp(p3p1, p3p2, di));
                }
            }
        }
        for j in 1..=self.atlas[ci].nt() {
            acttrigs[self.atlas[ci].trig(j) as usize - 1] = chartnum;
        }
        for j in 1..=self.atlas[ci].n_outer_t() {
            let t = self.atlas[ci].outer_trig(j);
            let tt = self.triangle(t).clone();
            for k in 1..=3 {
                let nt = self.neighbour_trig(t, k);
                if acttrigs[nt as usize - 1] == chartnum {
                    continue;
                }
                let (np1, np2) = tt.neighbour_points(self.triangle(nt));
                if self.is_edge(np1, np2) {
                    continue;
                }
                let p3p1 = self.point(np1);
                let p3p2 = self.point(np2);
                if !limes2.contains(&np1) {
                    limes2.push(np1);
                    plimes2.push(p3p1);
                }
                if !limes2.contains(&np2) {
                    limes2.push(np2);
                    plimes2.push(p3p2);
                }
                self.atlas[ci].olimit.push([np1, np2]);
                for di in 1..=divisions {
                    plimes2.push(interp(p3p1, p3p2, di));
                }
            }
        }
        if plimes2.is_empty() {
            return;
        }
        let mut bbox = netgen_gprim::Box3d::from_point(&plimes2[0]);
        for p in &plimes2[1..] {
            bbox.add_point(p);
        }
        let mut stree: PointTree3<usize> = PointTree3::new(&bbox.pmin(), &bbox.pmax());
        for (j, p) in plimes2.iter().enumerate() {
            stree.insert(p, j + 1);
        }
        for p1 in &plimes1 {
            let mut mindist = 1e50;
            let boxs = mesh.get_h(*p1, 1) * limessafety;
            let v = Vec3::splat(boxs);
            for k in stree.get_intersecting(&(*p1 - v), &(*p1 + v)) {
                let d = dist2(p1, &plimes2[k - 1]);
                if d < mindist {
                    mindist = d;
                }
            }
            mindist = mindist.sqrt();
            let mut localh = mindist / limessafety;
            if localh < minh && localh != 0.0 {
                localh = minh;
            }
            if localh < gh && localh > 0.0 {
                mesh.restrict_local_h(*p1, localh, 1);
            }
        }
    }

    /// Selects the chart of triangle `trignum` with its normal
    /// (`SelectChartOfTriangle`).
    pub(crate) fn select_chart_of_triangle(&self, trignum: i32) {
        self.meshchart.set(self.chart_nr(trignum));
        self.meshtrignv.set(self.triangle(trignum).normal());
    }

    /// Projects `p3d` onto the selected chart along its normal
    /// (`Project`).
    pub(crate) fn project(&self, p3d: &mut Point3) -> i32 {
        self.chart(self.meshchart.get()).project_normal(self, p3d)
    }

    /// Projects `p3d` along the selected normal onto any triangle, if the
    /// result is unique (`ProjectOnWholeSurface`).
    pub(crate) fn project_on_whole_surface(&self, p3d: &mut Point3) -> i32 {
        let lamtol = 1e-6;
        let nv = self.meshtrignv.get();
        let mut fi = 0;
        let mut cnt = 0;
        let mut different = false;
        let mut pf = Point3::default();
        for i in 1..=self.nt() {
            let mut p = *p3d;
            let lam = self.triangle(i).project_in_plain_lam(&self.points, &nv, &mut p);
            let inside = lam[0] > -lamtol && lam[1] > -lamtol && (1. - lam[0] - lam[1]) > -lamtol;
            if inside {
                if cnt != 0 && dist2(&p, &pf) >= 1e-16 {
                    different = true;
                }
                pf = p;
                fi = i;
                cnt += 1;
            }
        }
        if fi != 0 && !different {
            *p3d = pf;
            return fi;
        }
        0
    }
}

impl SurfaceGeometry for StlGeometry {
    /// The normal of the chart of `gi`'s triangle (`GetNormal`).
    ///
    /// # Panics
    ///
    /// Without geometry information, like upstream.
    fn normal(&self, _surfind: i32, _p: &Point3, gi: Option<&PointGeomInfo>) -> Vec3 {
        let gi = gi.expect("STLGeometry::GetNormal without PointGeomInfo called");
        self.chart(self.chart_nr(gi.trignum)).normal()
    }

    /// Projects onto the chart of `gi`'s triangle, else onto the whole
    /// surface (`ProjectPointGI`); the triangle found is not stored.
    fn project_point_gi(&self, _surfind: i32, p: &mut Point3, gi: &mut PointGeomInfo) -> bool {
        let chart = self.chart(self.chart_nr(gi.trignum));
        let trignum = chart.project_normal(self, p);
        if trignum == 0 {
            self.select_chart_of_triangle(gi.trignum);
            return self.project_on_whole_surface(p) != 0;
        }
        true
    }

    /// # Panics
    ///
    /// Always, like upstream ("ProjectPoint without PointGeomInfo not
    /// implemented").
    fn project_point(&self, _surfind: i32, _p: &mut Point3) -> PointGeomInfo {
        panic!("ProjectPoint without PointGeomInfo not implemented");
    }

    /// `PointBetween`: the interpolated point projected on the chart of the
    /// first, else the second point's triangle.
    fn point_between(
        &self,
        p1: &Point3,
        p2: &Point3,
        secpoint: f64,
        surfi: i32,
        gi1: &PointGeomInfo,
        gi2: &PointGeomInfo,
    ) -> (Point3, PointGeomInfo) {
        let mut newp = *p1 + secpoint * (*p2 - *p1);
        let mut newgi = PointGeomInfo::default();
        if gi1.trignum > 0 {
            let mut np1 = newp;
            let mut np2 = newp;
            let mut ngi1 = *gi1;
            let mut ngi2 = *gi2;
            let tn1 = i32::from(self.project_point_gi(surfi, &mut np1, &mut ngi1));
            let tn2 = i32::from(self.project_point_gi(surfi, &mut np2, &mut ngi2));
            newgi.trignum = tn1;
            newp = np1;
            if newgi.trignum == 0 {
                newgi.trignum = tn2;
                newp = np2;
            }
            if newgi.trignum == 0 {
                newgi.trignum = gi1.trignum;
            }
        } else {
            newgi.trignum = 0;
        }
        (newp, newgi)
    }
}

impl RefinementGeometry for StlGeometry {
    /// `PointBetweenEdge`: the point on line `edgenr` at the interpolated
    /// arc length.
    fn point_between_edge(
        &self,
        _p1: &Point3,
        _p2: &Point3,
        secpoint: f64,
        _surfi1: i32,
        _surfi2: i32,
        edgenr: i32,
        ap1: &EdgePointGeomInfo,
        ap2: &EdgePointGeomInfo,
    ) -> (Point3, EdgePointGeomInfo) {
        let d = (1.0 - secpoint) * ap1.dist + secpoint * ap2.dist;
        let (p, _) = self.line(edgenr).point_in_dist(&self.points, d);
        (p, EdgePointGeomInfo { dist: d, ..EdgePointGeomInfo::default() })
    }
}
