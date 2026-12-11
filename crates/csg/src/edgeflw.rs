//! Edges (`edgeflw.hpp` / `edgeflw.cpp`): edges are traced between the
//! special points by following the intersection curve of two surfaces,
//! analysed for the faces and domains they bound, and stored as segments.

use std::collections::{HashMap, HashSet};

use netgen_gprim::{dist, dist2, BBox, BoxSphere, Point3, PointTree3, Vec3};
use netgen_mesh::element::{PointType, Segment};
use netgen_mesh::index::{EdgeRegionIndex, FaceRegionIndex, PointIndex};
use netgen_mesh::region::EdgeRegion;
use netgen_mesh::Mesh;
use netgen_meshing::params::MeshingParameters;

use crate::csgeom::CsGeometry;
use crate::identify::SpecPointTables;
use crate::specpoin::SpecialPoint;
use crate::surface::{project_to_edge, InSolid};

/// An edge of a face (`RefEdge`).
#[derive(Clone, Copy, Debug)]
pub struct RefEdge {
    /// Surface class representant.
    pub si: i32,
    /// Original surface 1.
    pub surfnr1: i32,
    /// Original surface 2.
    pub surfnr2: i32,
    /// Inner domain, a top-level object or -1.
    pub domin: i32,
    /// Outer domain, a top-level object or -1.
    pub domout: i32,
    /// Top-level object surface or -1.
    pub tlosurf: i32,
    /// Edge number, 1-based.
    pub edgenr: i32,
    /// Edge descriptor, 1-based.
    pub index: i32,
}

impl Default for RefEdge {
    fn default() -> Self {
        Self { si: 0, surfnr1: -1, surfnr2: -1, domin: -1, domout: -1, tlosurf: -1, edgenr: 0, index: 0 }
    }
}

/// An error of the edge calculation.
#[derive(Debug, Clone)]
pub struct EdgeError(pub String);

impl std::fmt::Display for EdgeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for EdgeError {}

fn pt(mesh: &Mesh, pi: PointIndex) -> Point3 {
    *mesh.points()[pi.idx().expect("invalid point")].point()
}

fn layer_of(mesh: &Mesh, pi: PointIndex) -> i32 {
    mesh.points()[pi.idx().expect("invalid point")].layer()
}

/// `EdgeCalculation`
pub struct EdgeCalculation<'a> {
    geometry: &'a mut CsGeometry,
    specpoints: &'a mut Vec<SpecialPoint>,
    searchtree: PointTree3<i32>,
    meshpoint_tree: PointTree3<PointIndex>,
    cntedge: i32,
    /// Per segment: 0, or 1/2 for the first segment of an edge
    /// (not inverted / inverted) (`seg_seginfo`).
    pub seg_seginfo: Vec<i8>,
    ideps: f64,
    mparam: &'a MeshingParameters,
    /// Was a point found on a one-segment edge? (`point_on_edge_problem`)
    pub point_on_edge_problem: bool,
}

impl<'a> EdgeCalculation<'a> {
    /// `EdgeCalculation (geometry, specpoints, mparam)`
    pub fn new(
        geometry: &'a mut CsGeometry,
        specpoints: &'a mut Vec<SpecialPoint>,
        mparam: &'a MeshingParameters,
    ) -> Self {
        let bbox = *geometry.bounding_box();
        let mut searchtree = PointTree3::new(bbox.pmin(), bbox.pmax());
        let meshpoint_tree = PointTree3::new(bbox.pmin(), bbox.pmax());
        for (i, sp) in specpoints.iter().enumerate() {
            searchtree.insert(&sp.p, i as i32);
        }
        Self {
            geometry,
            specpoints,
            searchtree,
            meshpoint_tree,
            cntedge: 0,
            seg_seginfo: Vec::new(),
            ideps: 1e-9,
            mparam,
            point_on_edge_problem: false,
        }
    }

    /// `SetIdEps`
    pub fn set_id_eps(&mut self, eps: f64) {
        self.ideps = eps;
    }

    /// `Calc`
    pub fn calc(&mut self, h: f64, mesh: &mut Mesh) -> Result<(), EdgeError> {
        for (i, p) in mesh.points().iter().enumerate() {
            self.meshpoint_tree.insert(p.point(), PointIndex::from_usize(i));
        }
        let di = 1e-7 * self.geometry.max_size();
        let dv = Vec3::new(di, di, di);
        for i in 0..self.specpoints.len() {
            if self.specpoints[i].unconditional {
                let p = self.specpoints[i].p;
                let locsearch = self.meshpoint_tree.get_intersecting(&(p - dv), &(p + dv));
                if locsearch.is_empty() {
                    let pi = mesh.add_point_with(p, self.specpoints[i].layer, PointType::Fixed);
                    self.meshpoint_tree.insert(&p, pi);
                }
            }
        }
        self.calc_edges1(h, mesh)?;
        self.seg_seginfo = vec![0; mesh.segments().len()];
        self.split_equal_one_seg_edges(mesh);
        self.find_closed_surfaces(h, mesh);
        Ok(())
    }

    fn calc_edges1(&mut self, h: f64, mesh: &mut Mesh) -> Result<(), EdgeError> {
        let nsp = self.specpoints.len();
        let mut hsp: Vec<i32> = (0..nsp as i32).collect();
        let mut glob2hsp: Vec<i32> = (0..nsp as i32).collect();
        let mut startpoints: Vec<i32> = Vec::new();
        let mut endpoints: Vec<i32> = Vec::new();
        let mut edgepoints: Vec<Point3> = Vec::new();
        let mut curvelength: Vec<f64> = Vec::new();
        self.cntedge = 0;
        mesh.identifications_mut().delete();
        let mut specpoint2surface: Vec<Vec<usize>> = vec![Vec::new(); nsp];
        let mut specpoint2tlo: Vec<Vec<usize>> = vec![Vec::new(); nsp];
        if !self.geometry.identifications.is_empty() {
            let g = &*self.geometry;
            for (i, sp) in self.specpoints.iter().enumerate() {
                for j in 0..g.n_surf() {
                    if g.surface(j).point_on_surface(&sp.p, 1e-6) {
                        specpoint2surface[i].push(j);
                    }
                }
            }
            for (i, sp) in self.specpoints.iter().enumerate() {
                for (j, tlo) in g.toplevelobjects.iter().enumerate() {
                    if tlo.solid.vector_in(&g.prims, &sp.p, &sp.v, 1e-6) {
                        specpoint2tlo[i].push(j);
                    }
                }
            }
        }
        let tables = SpecPointTables { tlo: &specpoint2tlo, surface: &specpoint2surface };
        let mut identification_used: HashSet<(usize, i32)> = HashSet::new();
        let mut checkedcopy = 0usize;
        let mut copyfromedge = 0usize;
        let mut copyedgeidentification = 0usize;
        let maxsize = self.geometry.max_size();
        while !hsp.is_empty() {
            edgepoints.clear();
            curvelength.clear();
            let mut pi1 = 0usize;
            let mut copyedge = false;
            let nident = self.geometry.identifications.len();
            for i in 0..nident {
                if pi1 != 0 {
                    break;
                }
                for j in checkedcopy..startpoints.len() {
                    if pi1 != 0 {
                        break;
                    }
                    let g = &*self.geometry;
                    let ident = &g.identifications[i];
                    let spj = &self.specpoints[startpoints[j] as usize];
                    if ident.identifiable_candidate(g, spj)
                        && ident.identifiable_candidate(g, &self.specpoints[endpoints[j] as usize])
                    {
                        let mut pi1cand = 0;
                        let mut mindist = 1e10;
                        for (k, &hk) in hsp.iter().enumerate() {
                            if identification_used.contains(&(i, startpoints[j]))
                                || identification_used.contains(&(i, hk))
                            {
                                continue;
                            }
                            let spk = &self.specpoints[hk as usize];
                            let (sj, sk) = (startpoints[j] as usize, hk as usize);
                            if (ident.identifiable_sp(g, spj, spk, sj, sk, &tables)
                                || ident.identifiable_sp(g, spk, spj, sk, sj, &tables))
                                && dist(&spj.p, &spk.p) < mindist
                            {
                                mindist = dist(&spj.p, &spk.p);
                                pi1cand = k + 1;
                            }
                        }
                        if pi1cand != 0 {
                            pi1 = pi1cand;
                            copyedge = true;
                            copyfromedge = j + 1;
                            copyedgeidentification = i + 1;
                            identification_used.insert((i, startpoints[j]));
                            identification_used.insert((i, hsp[pi1 - 1]));
                        }
                    }
                }
            }
            if pi1 == 0 {
                checkedcopy = startpoints.len();
            }
            for i in 1..=hsp.len() {
                if pi1 != 0 {
                    break;
                }
                if self.specpoints[hsp[i - 1] as usize].unconditional {
                    pi1 = i;
                    break;
                }
            }
            if pi1 == 0 {
                pi1 = 1;
            }
            let sp1 = hsp[pi1 - 1] as usize;
            let layer = self.specpoints[sp1].layer;
            if !self.specpoints[sp1].unconditional {
                self.specpoints[sp1].unconditional = true;
                for i in 1..=hsp.len() {
                    let spi = hsp[i - 1] as usize;
                    if i != pi1
                        && dist(&self.specpoints[sp1].p, &self.specpoints[spi].p) < 1e-8 * maxsize
                        && (self.specpoints[sp1].v + self.specpoints[spi].v).length() < 1e-4
                    {
                        self.specpoints[spi].unconditional = true;
                    }
                }
            }
            self.cntedge += 1;
            startpoints.push(hsp[pi1 - 1]);
            let (ep, pos) = self.follow_edge(pi1, &hsp, h, mesh, &mut edgepoints, &mut curvelength);
            if ep == 0 {
                hsp.swap_remove(pi1 - 1);
                continue;
            }
            endpoints.push(hsp[ep - 1]);
            let mut elen = 0.0;
            for i in 1..edgepoints.len() {
                elen += dist(&edgepoints[i - 1], &edgepoints[i]);
            }
            let spe = hsp[ep - 1] as usize;
            let shortedge = self
                .geometry
                .identifications
                .iter()
                .any(|id| id.short_edge(self.geometry, &self.specpoints[sp1], &self.specpoints[spe]));
            if !shortedge {
                mesh.restrict_local_h_line(
                    self.specpoints[sp1].p,
                    self.specpoints[spe].p,
                    elen / self.mparam.segmentsperedge,
                    1,
                );
            }
            let s1 = self.specpoints[sp1].s1;
            let s2 = self.specpoints[sp1].s2;
            let s1_orig = self.specpoints[sp1].s1_orig;
            let s2_orig = self.specpoints[sp1].s2_orig;
            self.searchtree.delete_element(hsp[ep - 1]);
            self.searchtree.delete_element(hsp[pi1 - 1]);
            let del = |hsp: &mut Vec<i32>, glob2hsp: &mut Vec<i32>, k: usize| {
                glob2hsp[hsp[k] as usize] = -1;
                let last = *hsp.last().expect("hsp");
                glob2hsp[last as usize] = k as i32;
                hsp.swap_remove(k);
            };
            if ep > pi1 {
                del(&mut hsp, &mut glob2hsp, ep - 1);
                del(&mut hsp, &mut glob2hsp, pi1 - 1);
            } else {
                del(&mut hsp, &mut glob2hsp, pi1 - 1);
                del(&mut hsp, &mut glob2hsp, ep - 1);
            }
            for j in 1..edgepoints.len() {
                let p = edgepoints[j - 1];
                let np = netgen_gprim::point::center2(&p, &edgepoints[j]);
                let hd = dist(&p, &np);
                let d = (1.2 * hd) * Vec3::new(1., 1., 1.);
                let locind = self.searchtree.get_intersecting(&(np - d), &(np + d));
                for li in locind {
                    let sp = &self.specpoints[li as usize];
                    if sp.has_surfaces(s1, s2) && !sp.unconditional {
                        self.searchtree.delete_element(li);
                        let k = glob2hsp[li as usize];
                        glob2hsp[li as usize] = -1;
                        let last = *hsp.last().expect("hsp");
                        glob2hsp[last as usize] = k;
                        hsp.swap_remove(k as usize);
                    }
                }
            }
            let (mut refedges, refedgesinv) = self.analyze_edge(s1_orig, s2_orig, pos, layer, &edgepoints)?;
            for re in &mut refedges {
                re.edgenr = self.cntedge;
                re.index = self.cntedge;
            }
            for re in &mut refedges {
                let mut ed = EdgeRegion::default();
                ed.set_edgenr(self.cntedge);
                ed.set_surfnr(0, re.surfnr1);
                ed.set_surfnr(1, re.surfnr2);
                ed.set_tlosurface(re.tlosurf);
                ed.set_domain_in(re.domin);
                ed.set_domain_out(re.domout);
                ed.set_index(FaceRegionIndex::from_nr1(re.si));
                let edsi = mesh.add_edge_descriptor(ed);
                re.index = edsi.nr1();
            }
            if refedges.is_empty() {
                return Err(EdgeError("Problem in edge detection".into()));
            }
            if !copyedge {
                if !shortedge {
                    self.store_edge(&refedges, &refedgesinv, &edgepoints, &curvelength, layer, mesh);
                } else {
                    self.store_short_edge(&refedges, &refedgesinv, &edgepoints, layer, mesh);
                }
                for re in &mut refedges {
                    re.surfnr1 = self.geometry.surface_class_representant(re.surfnr1);
                    re.surfnr2 = self.geometry.surface_class_representant(re.surfnr2);
                }
            } else {
                let fromstart = self.specpoints[startpoints[copyfromedge - 1] as usize].p;
                let fromend = self.specpoints[endpoints[copyfromedge - 1] as usize].p;
                let tostart = edgepoints[0];
                let toend = *edgepoints.last().expect("edgepoints");
                self.copy_edge(
                    &refedges,
                    &refedgesinv,
                    copyfromedge as i32,
                    [fromstart, fromend],
                    [tostart, toend],
                    copyedgeidentification,
                    layer,
                    mesh,
                )?;
            }
            // edges on spline surfaces get the names of their curves
            for re in &refedges {
                let ss = |si: i32| {
                    if si < 0 {
                        return None;
                    }
                    self.geometry.surface(si as usize).as_any().downcast_ref::<crate::splinesurface::SplineSurface>()
                };
                let Some(spl) = ss(re.surfnr1).or_else(|| ss(re.surfnr2)) else { continue };
                let e = (re.edgenr - 1) as usize;
                let name = spl
                    .bcname_of(&self.specpoints[startpoints[e] as usize].p, &self.specpoints[endpoints[e] as usize].p);
                while (mesh.edge_descriptors().len() as i32) < re.edgenr {
                    mesh.edge_descriptors_mut().push(Default::default());
                }
                let ed = &mut mesh.edge_descriptors_mut()[e];
                ed.name.set(Some(if name.is_empty() { "default".into() } else { name }));
            }
            if refedges[0].index >= 0 {
                let ednr = refedges[0].edgenr;
                let name = if ednr > 0 && ednr as usize <= mesh.edge_descriptors().len() {
                    Some(mesh.edge_descriptors()[(ednr - 1) as usize].name.clone())
                } else {
                    None
                };
                let ed =
                    mesh.edge_descriptor_mut(EdgeRegionIndex::from_nr1(refedges[0].index)).expect("edge descriptor");
                ed.set_surfnr(0, refedges[0].surfnr1);
                ed.set_surfnr(1, refedges[0].surfnr2);
                if let Some(n) = name {
                    if n.get() != "default" {
                        ed.name = n;
                    }
                }
            }
        }
        Ok(())
    }

    /// `FollowEdge`: returns the end point (1-based in `hsp`, 0 if none)
    /// and whether the edge runs along the surfaces' cross product.
    fn follow_edge(
        &self,
        pi1: usize,
        hsp: &[i32],
        h: f64,
        mesh: &Mesh,
        edgepoints: &mut Vec<Point3>,
        curvelength: &mut Vec<f64>,
    ) -> (usize, bool) {
        let geometry = &*self.geometry;
        let mparam = self.mparam;
        let size = geometry.max_size();
        let epspointdist2 = (size * 1e-6) * (size * 1e-6);
        let uselocalh = mparam.uselocalh;
        let sp = &self.specpoints[hsp[pi1 - 1] as usize];
        let s1_rep = geometry.surface(sp.s1 as usize);
        let s2_rep = geometry.surface(sp.s2 as usize);
        let s1 = geometry.surface(sp.s1_orig as usize);
        let s2 = geometry.surface(sp.s2_orig as usize);
        let mut p = sp.p;
        let mut t = s1.calc_gradient(&p).cross(&s2.calc_gradient(&p));
        t.normalize();
        let pos = sp.v * t > 0.0;
        if !pos {
            t *= -1.0;
        }
        edgepoints.push(p);
        curvelength.push(0.0);
        let mut len = 0.0;
        let mut loch = s1.loc_h(&p, 3.0, 1.0, mparam, h).min(s2.loc_h(&p, 3.0, 1.0, mparam, h));
        if uselocalh {
            let lh = mesh.get_h(p, 1);
            if lh < loch {
                loch = lh;
            }
        }
        let mut steplen = 0.1 * loch;
        let mut ep;
        loop {
            if p[0].abs() + p[1].abs() + p[2].abs() > 100000.0 * size {
                ep = 0;
                eprintln!("Give up line");
                break;
            }
            if steplen > 0.1 * loch {
                steplen = 0.1 * loch;
            }
            steplen *= 2.0;
            let mut np;
            let mut pnp;
            loop {
                steplen *= 0.5;
                np = p + steplen * t;
                pnp = np;
                project_to_edge(s1, s2, &mut pnp);
                if dist(&np, &pnp) <= 0.1 * steplen {
                    break;
                }
            }
            let cursteplen = steplen;
            if dist(&np, &pnp) < 0.01 * steplen {
                steplen *= 2.0;
            }
            np = pnp;
            ep = 0;
            let mut hvtmin = 1.5 * cursteplen;
            let d = (2.0 * cursteplen) * Vec3::new(1., 1., 1.);
            let locind = self.searchtree.get_intersecting(&(p - d), &(p + d));
            for li in locind {
                let spl = &self.specpoints[li as usize];
                let mut hv = spl.p - p;
                if hv.length2() > 9.0 * cursteplen * cursteplen {
                    continue;
                }
                let hvt = hv * t;
                hv -= hvt * t;
                if hv.length() < 0.2 * cursteplen
                    && hvt > 0.0
                    && hvt < hvtmin
                    && spl.unconditional
                    && (spl.v + t).length() < 0.4
                {
                    let mut hep = spl.p;
                    project_to_edge(s1, s2, &mut hep);
                    if dist2(&hep, &spl.p) < epspointdist2 {
                        let mut ept = s1.calc_gradient(&hep).cross(&s2.calc_gradient(&hep));
                        ept /= ept.length();
                        if !pos {
                            ept *= -1.0;
                        }
                        if (spl.v + ept).length() < 1e-4 {
                            np = spl.p;
                            for (jj, &hj) in hsp.iter().enumerate() {
                                if hj == li {
                                    ep = jj + 1;
                                }
                            }
                            if ep == 0 {
                                eprintln!("endpoint not found");
                            }
                            hvtmin = hvt;
                        }
                    }
                }
            }
            loch = s1_rep.loc_h(&np, 3.0, 1.0, mparam, h).min(s2_rep.loc_h(&np, 3.0, 1.0, mparam, h));
            loch = loch.max(mparam.minh);
            if uselocalh {
                let lh = mesh.get_h(np, 1);
                if lh < loch {
                    loch = lh;
                }
            }
            len += dist(&p, &np) / loch;
            edgepoints.push(np);
            curvelength.push(len);
            p = np;
            t = s1.calc_gradient(&p).cross(&s2.calc_gradient(&p));
            t.normalize();
            if !pos {
                t *= -1.0;
            }
            if ep != 0 {
                break;
            }
        }
        (ep, pos)
    }

    /// `AnalyzeEdge`
    fn analyze_edge(
        &mut self,
        s1: i32,
        s2: i32,
        pos: bool,
        layer: i32,
        edgepoints: &[Point3],
    ) -> Result<(Vec<RefEdge>, Vec<bool>), EdgeError> {
        let size = self.geometry.max_size();
        let ideps = self.ideps;
        let mut refedges: Vec<RefEdge> = Vec::new();
        let mut refedgesinv: Vec<bool> = Vec::new();
        let mut edges_priority: Vec<i32> = Vec::new();
        let mut locsurfind: Vec<i32> = Vec::new();
        let mut locsurfind2: Vec<i32> = Vec::new();
        let mut hp = netgen_gprim::point::center2(&edgepoints[0], &edgepoints[1]);
        {
            let g = &*self.geometry;
            project_to_edge(g.surface(s1 as usize), g.surface(s2 as usize), &mut hp);
        }
        let mut t = {
            let g = &*self.geometry;
            g.surface(s1 as usize).calc_gradient(&hp).cross(&g.surface(s2 as usize).calc_gradient(&hp))
        };
        t.normalize();
        if !pos {
            t *= -1.0;
        }
        for i in 0..self.geometry.toplevelobjects.len() {
            let tlo = &self.geometry.toplevelobjects[i];
            if tlo.layer != layer {
                continue;
            }
            let sol = tlo.solid.clone();
            let surf = tlo.surface;
            let Some(locsol) = sol.tangential_solid(&self.geometry.prims, &hp, &mut locsurfind, size * ideps) else {
                continue;
            };
            let mut bb = BBox::new(hp, hp);
            bb.increase(1e-8 * size);
            let boxp = BoxSphere::new(bb);
            let pids = locsol.primitive_ids();
            for &p in &pids {
                self.geometry.prims[p].reduce_prim(&boxp);
            }
            locsol.calc_surface_inverse(&mut self.geometry.prims);
            if surf.is_none() {
                locsol.tangential_surface_indices(&self.geometry.prims, &hp, &mut locsurfind, ideps * size);
            } else {
                let sr = self.geometry.surf_ref(surf.unwrap_or_default());
                locsurfind.clear();
                locsurfind.push(-1);
                for j in 0..self.geometry.n_surf() {
                    if self.geometry.surf_ref(j) == sr {
                        locsurfind[0] = j as i32;
                        break;
                    }
                }
            }
            for &p in &pids {
                self.geometry.prims[p].unreduce_prim();
            }
            let g = &*self.geometry;
            let prims = &g.prims;
            let mut j = locsurfind.len();
            while j > 0 {
                j -= 1;
                if g.surface(locsurfind[j] as usize).calc_function_value(&hp).abs() > ideps * size {
                    locsurfind.swap_remove(j);
                }
            }
            for &lsi in &locsurfind {
                let rlsi = g.surface_class_representant(lsi);
                let surf_l = g.surface(lsi as usize);
                let mut n = surf_l.normal_vector(&hp);
                if surf_l.data().inverse {
                    n *= -1.0;
                }
                if (t * n).abs() > 1e-4 {
                    continue;
                }
                let rn = g.surface(rlsi as usize).normal_vector(&hp);
                let sameasref = n * rn > 0.0;
                let mut m = t.cross(&n);
                if !sameasref {
                    m *= -1.;
                }
                m.normalize();
                let mut eps = 1e-8 * size;
                let mut pre_ok = [false; 2];
                let mut flip = false;
                loop {
                    eps *= 0.5;
                    let in00 = locsol.vec_in_solid2(prims, &hp, &m, &n, eps);
                    let in01 = locsol.vec_in_solid2(prims, &hp, &m, &(-1. * n), eps);
                    pre_ok[0] = in00 == InSolid::Outside && in01 == InSolid::Inside;
                    if in00 == InSolid::Inside && in01 == InSolid::Outside {
                        pre_ok[0] = true;
                        flip = true;
                    }
                    let mm = -1. * m;
                    let in10 = locsol.vec_in_solid2(prims, &hp, &mm, &n, eps);
                    let in11 = locsol.vec_in_solid2(prims, &hp, &mm, &(-1. * n), eps);
                    pre_ok[1] = in10 == InSolid::Outside && in11 == InSolid::Inside;
                    if in10 == InSolid::Inside && in11 == InSolid::Outside {
                        pre_ok[1] = true;
                        flip = true;
                    }
                    if !(pre_ok[0] && pre_ok[1] && eps > 1e-16 * size) {
                        break;
                    }
                }
                eps = 1e-8 * size;
                for k in 1..=2 {
                    let edgeinv = k == 2;
                    let mut ok = pre_ok[k - 1]
                        || (locsol.vec_in_solid2(prims, &hp, &m, &n, eps) == InSolid::Outside
                            && locsol.vec_in_solid2(prims, &hp, &m, &(-1.0 * n), eps) == InSolid::Inside);
                    let grad = surf_l.calc_gradient(&hp);
                    let hesse = surf_l.calc_hesse(&hp);
                    let fac = -(m * (hesse * m)) / (grad * grad);
                    let m2 = fac * grad;
                    if locsol.tangential_solid3(prims, &hp, &m, &m2, &mut locsurfind2, ideps * size).is_none() {
                        ok = false;
                    }
                    if ok {
                        let mut hi = 0;
                        for l in 1..=refedges.len() {
                            if hi != 0 {
                                break;
                            }
                            if refedges[l - 1].si == rlsi && refedgesinv[l - 1] == edgeinv {
                                hi = l;
                            }
                        }
                        if hi == 0 {
                            refedges.push(RefEdge {
                                si: rlsi,
                                domin: -1,
                                domout: -1,
                                tlosurf: -1,
                                surfnr1: s1,
                                surfnr2: s2,
                                ..RefEdge::default()
                            });
                            hi = refedges.len();
                            refedgesinv.push(edgeinv);
                            edges_priority.push(i32::from(pre_ok[k - 1]));
                        } else {
                            let ii = i as i32;
                            if edges_priority[hi - 1] / 10 == -ii - 1 {
                                edges_priority[hi - 1] = 10 * (ii + 1);
                            } else {
                                edges_priority[hi - 1] = -10 * (ii + 1);
                            }
                        }
                        if surf.is_none() {
                            let mut inside = sameasref;
                            if flip {
                                inside = !inside;
                            }
                            if inside {
                                refedges[hi - 1].domin = i as i32;
                            } else {
                                refedges[hi - 1].domout = i as i32;
                            }
                        } else {
                            refedges[hi - 1].tlosurf = i as i32;
                        }
                        if pre_ok[k - 1] {
                            edges_priority[hi - 1] = 1;
                        }
                    }
                    m *= -1.0;
                }
            }
        }
        if refedges.is_empty() {
            return Err(EdgeError("No edges found, something wrong.".into()));
        }
        let g = &*self.geometry;
        let mut todelete = vec![false; refedges.len()];
        for i in 0..refedges.len() - 1 {
            let mut j = i + 1;
            while !todelete[i] && j < refedges.len() {
                if !todelete[j] {
                    let (a, b) = (&refedges[i], &refedges[j]);
                    if a.si == b.si
                        && a.domin == b.domin
                        && a.domout == b.domout
                        && g.surface_class_representant(a.surfnr1) == g.surface_class_representant(b.surfnr1)
                        && g.surface_class_representant(a.surfnr2) == g.surface_class_representant(b.surfnr2)
                    {
                        if edges_priority[i] < 10 && edges_priority[i] < edges_priority[j] {
                            todelete[i] = true;
                        } else if edges_priority[j] < 10 && edges_priority[i] > edges_priority[j] {
                            todelete[j] = true;
                        }
                    }
                }
                j += 1;
            }
        }
        let mut num = refedges.len();
        let mut i = refedges.len();
        while num > 2 && i > 0 {
            i -= 1;
            if todelete[i] {
                refedges.swap_remove(i);
                refedgesinv.swap_remove(i);
                num -= 1;
            }
        }
        Ok((refedges, refedgesinv))
    }

    fn add_segment(&mut self, mesh: &mut Mesh, seg: Segment, si_val: i8) {
        mesh.add_segment(seg);
        self.seg_seginfo.push(si_val);
    }

    /// `StoreEdge`
    fn store_edge(
        &mut self,
        refedges: &[RefEdge],
        refedgesinv: &[bool],
        edgepoints: &[Point3],
        curvelength: &[f64],
        layer: i32,
        mesh: &mut Mesh,
    ) {
        let maxsize = self.geometry.max_size();
        let len = *curvelength.last().expect("curvelength");
        let mut ne = (len + 0.5) as i32;
        if ne == 0 {
            ne = 1;
        }
        if dist(&edgepoints[0], edgepoints.last().expect("edgepoints")) < 1e-8 * maxsize && ne <= 6 {
            ne = 6;
        }
        let corr = len / f64::from(ne);
        let mut p = edgepoints[0];
        let di = 1e-7 * maxsize;
        let dv = Vec3::new(di, di, di);
        let locsearch = self.meshpoint_tree.get_intersecting(&(p - dv), &(p + dv));
        let mut lastpi = locsearch.first().copied().unwrap_or(PointIndex::INVALID);
        if !lastpi.is_valid() {
            lastpi = mesh.add_point_with(p, layer, PointType::Fixed);
            self.meshpoint_tree.insert(&p, lastpi);
        }
        let mut j = 1usize;
        for i in 1..=ne {
            let fi = f64::from(i);
            while curvelength[j - 1] < fi * corr && j < curvelength.len() {
                j += 1;
            }
            let lam = (fi * corr - curvelength[j - 2]) / (curvelength[j - 1] - curvelength[j - 2]);
            let mut np = Point3::new(
                (1. - lam) * edgepoints[j - 2][0] + lam * edgepoints[j - 1][0],
                (1. - lam) * edgepoints[j - 2][1] + lam * edgepoints[j - 1][1],
                (1. - lam) * edgepoints[j - 2][2] + lam * edgepoints[j - 1][2],
            );
            let mut thispi = PointIndex::INVALID;
            if i == ne {
                let locsearch = self.meshpoint_tree.get_intersecting(&(np - dv), &(np + dv));
                if let Some(&f) = locsearch.first() {
                    thispi = f;
                }
            }
            if !thispi.is_valid() {
                {
                    let g = &*self.geometry;
                    project_to_edge(
                        g.surface(refedges[0].surfnr1 as usize),
                        g.surface(refedges[0].surfnr2 as usize),
                        &mut np,
                    );
                }
                thispi = mesh.add_point_with(np, layer, if i == ne { PointType::Fixed } else { PointType::Edge });
                self.meshpoint_tree.insert(&np, thispi);
            }
            for (k, re) in refedges.iter().enumerate() {
                let mut seg = if refedgesinv[k] { Segment::new(lastpi, thispi) } else { Segment::new(thispi, lastpi) };
                seg.set_index(EdgeRegionIndex::from_nr1(re.index));
                let si_val = if k == 0 {
                    if refedgesinv[k] {
                        2
                    } else {
                        1
                    }
                } else {
                    0
                };
                self.add_segment(mesh, seg, si_val);
                let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor").clone();
                let g = &*self.geometry;
                let mut maxh =
                    g.surface(ed.surfnr(0) as usize).data().maxh.min(g.surface(ed.surfnr(1) as usize).data().maxh);
                if ed.domain_in() != -1 {
                    let tlo = &g.toplevelobjects[ed.domain_in() as usize];
                    maxh = maxh.min(tlo.solid.maxh.get());
                    maxh = maxh.min(tlo.maxh);
                    mesh.restrict_local_h(p, maxh, 1);
                    mesh.restrict_local_h(np, maxh, 1);
                }
                if ed.domain_out() != -1 {
                    let tlo = &g.toplevelobjects[ed.domain_out() as usize];
                    maxh = maxh.min(tlo.solid.maxh.get());
                    maxh = maxh.min(tlo.maxh);
                    mesh.restrict_local_h(p, maxh, 1);
                    mesh.restrict_local_h(np, maxh, 1);
                }
                if ed.tlosurface() != -1 {
                    let hi = g.toplevelobjects[ed.tlosurface() as usize].maxh;
                    maxh = maxh.min(hi);
                    mesh.restrict_local_h(p, maxh, 1);
                    mesh.restrict_local_h(np, maxh, 1);
                }
            }
            p = np;
            lastpi = thispi;
        }
    }

    /// `StoreShortEdge`
    fn store_short_edge(
        &mut self,
        refedges: &[RefEdge],
        refedgesinv: &[bool],
        edgepoints: &[Point3],
        layer: i32,
        mesh: &mut Mesh,
    ) {
        let maxsize = self.geometry.max_size();
        let find_or_add = |this: &mut Self, mesh: &mut Mesh, p: Point3| {
            let found = mesh.points().iter().position(|q| dist(q.point(), &p) < 1e-6 * maxsize);
            match found {
                Some(i) => PointIndex::from_usize(i),
                None => {
                    let pi = mesh.add_point_with(p, layer, PointType::Fixed);
                    this.meshpoint_tree.insert(&p, pi);
                    pi
                }
            }
        };
        let pi1 = find_or_add(self, mesh, edgepoints[0]);
        let pi2 = find_or_add(self, mesh, *edgepoints.last().expect("edgepoints"));
        for (k, re) in refedges.iter().enumerate() {
            let mut seg = if refedgesinv[k] { Segment::new(pi1, pi2) } else { Segment::new(pi2, pi1) };
            seg.set_index(EdgeRegionIndex::from_nr1(re.index));
            let si_val = if k == 0 {
                if refedgesinv[k] {
                    2
                } else {
                    1
                }
            } else {
                0
            };
            self.add_segment(mesh, seg, si_val);
        }
    }

    /// `CopyEdge`: the segments of edge `copyfromedge` mapped by
    /// identification `copyedgeidentification` (1-based).
    #[allow(clippy::too_many_arguments)]
    fn copy_edge(
        &mut self,
        refedges: &[RefEdge],
        refedgesinv: &[bool],
        copyfromedge: i32,
        from: [Point3; 2],
        to: [Point3; 2],
        copyedgeidentification: usize,
        layer: i32,
        mesh: &mut Mesh,
    ) -> Result<(), EdgeError> {
        let size = self.geometry.max_size();
        let identnr = copyedgeidentification as i32;
        for i in 0..2 {
            let (fromp, top) = (from[i], to[i]);
            let mut frompi = PointIndex::INVALID;
            let mut topi = PointIndex::INVALID;
            for (k, q) in mesh.points().iter().enumerate() {
                if dist2(q.point(), &fromp) <= 1e-16 * size {
                    frompi = PointIndex::from_usize(k);
                }
                if dist2(q.point(), &top) <= 1e-16 * size {
                    topi = PointIndex::from_usize(k);
                }
            }
            if !topi.is_valid() {
                topi = mesh.add_point_with(top, layer, PointType::Fixed);
                self.meshpoint_tree.insert(&top, topi);
            }
            let g = &*self.geometry;
            let csi = &g.identifications[copyedgeidentification - 1];
            let (pf, pt_) = (pt(mesh, frompi), pt(mesh, topi));
            if csi.identifiable_pts(g, &pf, &pt_) {
                mesh.identifications_mut().add(frompi, topi, identnr);
            } else if csi.identifiable_pts(g, &pt_, &pf) {
                mesh.identifications_mut().add(topi, frompi, identnr);
            } else {
                return Err(EdgeError("edgeflw.cpp: should identify, but cannot".into()));
            }
        }
        let nseg = mesh.segments().len();
        for i in 0..nseg {
            let oldseg = mesh.segments()[i];
            let oldseg_ednr = mesh.edge_descriptor(oldseg.index()).map_or(-1, EdgeRegion::edgenr);
            if oldseg_ednr != copyfromedge || self.seg_seginfo[i] == 0 {
                continue;
            }
            let g = &*self.geometry;
            let ident = &g.identifications[copyedgeidentification - 1];
            let npi1 = ident.get_identified_point(g, mesh, oldseg[0]);
            let npi2 = ident.get_identified_point(g, mesh, oldseg[1]);
            for (k, re) in refedges.iter().enumerate() {
                let mut inv = refedgesinv[k];
                if self.seg_seginfo[i] == 1 {
                    inv = !inv;
                }
                let mut seg = if inv { Segment::new(npi1, npi2) } else { Segment::new(npi2, npi1) };
                seg.set_index(EdgeRegionIndex::from_nr1(re.index));
                let si_val = if k == 0 {
                    if refedgesinv[k] {
                        2
                    } else {
                        1
                    }
                } else {
                    0
                };
                self.add_segment(mesh, seg, si_val);
            }
        }
        Ok(())
    }

    /// `SplitEqualOneSegEdges`: if two or more edges share the same end
    /// points, they need at least two segments.
    fn split_equal_one_seg_edges(&mut self, mesh: &mut Mesh) {
        let cntedge = self.cntedge as usize;
        let seg_ednr = |mesh: &Mesh, seg: &Segment| mesh.edge_descriptor(seg.index()).map_or(-1, EdgeRegion::edgenr);
        let mut osedges = vec![2i32; cntedge];
        for (si, seg) in mesh.segments().iter().enumerate() {
            let e = seg_ednr(mesh, seg);
            if self.seg_seginfo[si] != 0 && e >= 1 && e as usize <= cntedge {
                osedges[(e - 1) as usize] -= 1;
            }
        }
        for o in &mut osedges {
            *o = i32::from(*o > 0);
        }
        let mut osedgesht: HashMap<[PointIndex; 2], i32> = HashMap::new();
        let key = |seg: &Segment| {
            let (a, b) = (seg.pnums()[0], seg.pnums()[1]);
            if a < b {
                [a, b]
            } else {
                [b, a]
            }
        };
        for (si, seg) in mesh.segments().iter().enumerate() {
            let e = seg_ednr(mesh, seg);
            if self.seg_seginfo[si] != 0 && e >= 1 && e as usize <= cntedge && osedges[(e - 1) as usize] != 0 {
                let i2 = key(seg);
                let v = if osedgesht.contains_key(&i2) { 2 } else { 1 };
                osedgesht.insert(i2, v);
            }
        }
        self.point_on_edge_problem = false;
        let keys: Vec<[PointIndex; 2]> = osedgesht.keys().copied().collect();
        for i2 in keys {
            let p1 = pt(mesh, i2[0]);
            let p2 = pt(mesh, i2[1]);
            let mut v = p2 - p1;
            let vlen = v.length();
            v /= vlen;
            for (k, q) in mesh.points().iter().enumerate() {
                let pi = PointIndex::from_usize(k);
                if pi != i2[0] && pi != i2[1] {
                    let p = *q.point();
                    let lam = (p - p1) * v;
                    if lam > 0.0 && lam < vlen {
                        let hp = p1 + lam * v;
                        if dist(&p, &hp) < 1e-4 * vlen {
                            eprintln!("WARNING: Point on edge !!!");
                            osedgesht.insert(i2, 2);
                            self.point_on_edge_problem = true;
                        }
                    }
                }
            }
        }
        let mut edgenewp = vec![PointIndex::INVALID; cntedge];
        let nseg = mesh.segments().len();
        for si in 0..nseg {
            let seg = mesh.segments()[si];
            let e = seg_ednr(mesh, &seg);
            if self.seg_seginfo[si] != 0 && e >= 1 && e as usize <= cntedge {
                let i2 = key(&seg);
                if osedgesht.get(&i2) == Some(&2) && !edgenewp[(e - 1) as usize].is_valid() {
                    let mut newp = netgen_gprim::point::center2(&pt(mesh, seg.pnums()[0]), &pt(mesh, seg.pnums()[1]));
                    let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
                    let g = &*self.geometry;
                    project_to_edge(g.surface(ed.surfnr(0) as usize), g.surface(ed.surfnr(1) as usize), &mut newp);
                    let layer = layer_of(mesh, seg.pnums()[0]);
                    let np = mesh.add_point_with(newp, layer, PointType::Edge);
                    edgenewp[(e - 1) as usize] = np;
                    self.meshpoint_tree.insert(&newp, np);
                }
            }
        }
        for si in 0..nseg {
            let seg = mesh.segments()[si];
            let e = seg_ednr(mesh, &seg);
            if e >= 1 && e as usize <= cntedge && edgenewp[(e - 1) as usize].is_valid() {
                let mut newseg = seg;
                newseg[0] = edgenewp[(e - 1) as usize];
                mesh.segments_mut()[si][1] = edgenewp[(e - 1) as usize];
                mesh.add_segment(newseg);
                let v = self.seg_seginfo[si];
                self.seg_seginfo.push(v);
            }
        }
    }

    /// `FindClosedSurfaces`: smooth closed surfaces without edges get a
    /// pair of segments.
    fn find_closed_surfaces(&mut self, h: f64, mesh: &mut Mesh) {
        let g = &*self.geometry;
        let nsurf = g.n_surf();
        let size = g.max_size();
        let mut pointatsurface = vec![false; nsurf];
        for seg in mesh.segments() {
            let fdi = mesh.edge_descriptor(seg.index()).map_or(-1, |ed| ed.index().nr1());
            let classrep = g.surface_class_representant(fdi);
            pointatsurface[classrep as usize] = true;
        }
        let mut tansurfind = Vec::new();
        let mut layer = 0;
        for i in 0..nsurf {
            let classrep = g.surface_class_representant(i as i32);
            if pointatsurface[classrep as usize] {
                continue;
            }
            let s = g.surface(i);
            let p1 = s.surface_point();
            let nv = s.normal_vector(&p1);
            let mut hloc = s.loc_h(&p1, 3.0, 1.0, self.mparam, h).min(mesh.get_h(p1, 1));
            let mut domin = -1;
            let mut domout = -1;
            for (j, tlo) in g.toplevelobjects.iter().enumerate() {
                if tlo.surface.is_some() {
                    continue;
                }
                let tansol = tlo.solid.tangential_solid(&g.prims, &p1, &mut tansurfind, self.ideps * size);
                layer = tlo.layer;
                if let Some(tansol) = tansol {
                    tansurfind = tansol.surface_indices(&g.prims);
                    if tansurfind.len() == 1 && tansurfind[0] == i as i32 {
                        hloc = hloc.min(tlo.maxh);
                        if !tansol.vector_in(&g.prims, &p1, &nv, 1e-6) {
                            domin = j as i32;
                        } else {
                            domout = j as i32;
                        }
                    }
                }
            }
            let mut tv = nv.normal();
            tv *= hloc / tv.length();
            let mut p2 = p1 + tv;
            s.project(&mut p2);
            if domin != -1 || domout != -1 {
                let a = mesh.add_point_with(p1, layer, PointType::Edge);
                let b = mesh.add_point_with(p2, layer, PointType::Edge);
                let mut seg1 = Segment::new(a, b);
                let mut seg2 = Segment::new(b, a);
                for s in [&mut seg1, &mut seg2] {
                    s.epgeominfo_mut(0).gi.trignum = 1;
                    s.epgeominfo_mut(1).gi.trignum = 1;
                }
                let mut ed = EdgeRegion::default();
                ed.set_edgenr(-1);
                ed.set_surfnr(0, i as i32);
                ed.set_surfnr(1, i as i32);
                ed.set_tlosurface(-1);
                ed.set_domain_in(domin);
                ed.set_domain_out(domout);
                let edsi = mesh.add_edge_descriptor(ed);
                mesh.edge_descriptor_mut(edsi).expect("edge descriptor").set_index(FaceRegionIndex::from_nr1(i as i32));
                seg1.set_index(edsi);
                seg2.set_index(edsi);
                mesh.add_segment(seg1);
                self.seg_seginfo.push(0);
                mesh.add_segment(seg2);
                self.seg_seginfo.push(0);
            }
        }
    }
}
