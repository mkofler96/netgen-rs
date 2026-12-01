//! The sweeps, the unlocking by need, the boundary release, the
//! straightening and the driver of `extend_curving.cpp`.

use netgen_gprim::{Inverse, Mat3, Point3, Vec3};
use netgen_mesh::{ElementType, Mesh, PointIndex, PointType};

use super::bernstein::{cholesky_solve, int_rule, smax, smin, Distortion, RuleType};
use super::{pidx, tet_edges, Block, BlockWork, ElemEval, ExtendCurvingInfo, ExtendCurvingParameters, Optimizer};
use crate::curvedelems::{compress_coefficients, raise_order};

/// ngcore's `ComputeColoring`: colours such that items of one colour share
/// no dof, 32 colours at a time.
fn compute_coloring(n: usize, ndofs: usize, dofs: impl Fn(usize) -> Vec<usize>) -> (Vec<i32>, usize) {
    let mut colors = vec![-1i32; n];
    let mut mask = vec![0u32; ndofs];
    let mut colored = 0;
    let mut current_color = 0;
    let mut maxcolor = 0;
    while colored < n {
        mask.fill(0);
        for i in 0..n {
            if colors[i] > -1 {
                continue;
            }
            let ds = dofs(i);
            let mut check = 0u32;
            for &d in &ds {
                check |= mask[d];
            }
            if check != 0xFFFF_FFFF {
                let mut checkbit = 1u32;
                let mut color = current_color;
                while check & checkbit != 0 {
                    color += 1;
                    checkbit = checkbit.wrapping_mul(2);
                }
                colors[i] = color;
                maxcolor = maxcolor.max(color);
                colored += 1;
                for &d in &ds {
                    mask[d] |= checkbit;
                }
            }
        }
        current_color += 32;
    }
    (colors, (maxcolor + 1) as usize)
}

impl Optimizer<'_> {
    // ------------------------------------------------------------
    //   sweeps
    // ------------------------------------------------------------

    /// All active entities, or (release) the released ones and the free
    /// interior entities of their elements (`BuildBlocks`).
    fn build_blocks(&mut self, near_released: bool) {
        self.blocks.clear();
        let (nedges, nfaces) = (self.efree.len(), self.ffree.len());
        if near_released {
            let mut ue = vec![false; nedges];
            let mut uf = vec![false; nfaces];
            let mark = |els: &[usize], ue: &mut Vec<bool>, uf: &mut Vec<bool>| {
                for &ei in els {
                    for &e in &self.eledges[ei] {
                        if self.efree[e] {
                            ue[e] = true;
                        }
                    }
                    for &f in &self.elfaces[ei] {
                        if self.ffree[f] {
                            uf[f] = true;
                        }
                    }
                }
            };
            for e in 0..nedges {
                if self.ereleased[e] {
                    ue[e] = true;
                    mark(&self.edge2el[e], &mut ue, &mut uf);
                }
            }
            for f in 0..nfaces {
                if self.freleased[f] {
                    uf[f] = true;
                    mark(&self.face2el[f], &mut ue, &mut uf);
                }
            }
            for e in 0..nedges {
                if ue[e] {
                    self.blocks.push(Block { face: false, nr: e });
                }
            }
            for f in 0..nfaces {
                if uf[f] {
                    self.blocks.push(Block { face: true, nr: f });
                }
            }
        } else {
            for e in 0..nedges {
                if self.efree[e] || self.ereleased[e] {
                    self.blocks.push(Block { face: false, nr: e });
                }
            }
            for f in 0..nfaces {
                if self.ffree[f] || self.freleased[f] {
                    self.blocks.push(Block { face: true, nr: f });
                }
            }
        }
        let (col, ncol) = compute_coloring(self.blocks.len(), self.ne(), |i| self.elements(self.blocks[i]).to_vec());
        self.colors = vec![Vec::new(); ncol];
        for (i, &c) in col.iter().enumerate() {
            self.colors[c as usize].push(i);
        }
        self.eblock = vec![-1; nedges];
        self.fblock = vec![-1; nfaces];
        for (i, b) in self.blocks.iter().enumerate() {
            if b.face {
                self.fblock[b.nr] = i as i32;
            } else {
                self.eblock[b.nr] = i as i32;
            }
        }
        self.dirty = vec![true; self.blocks.len()];
    }

    fn mark_neighbours_dirty(&mut self, bl: Block) {
        let els = self.elements(bl).to_vec();
        for ei in els {
            for &e in &self.eledges[ei] {
                if self.eblock[e] >= 0 {
                    self.dirty[self.eblock[e] as usize] = true;
                }
            }
            for &f in &self.elfaces[ei] {
                if self.fblock[f] >= 0 {
                    self.dirty[self.fblock[f] as usize] = true;
                }
            }
        }
    }

    fn sweep(&mut self) -> f64 {
        let mut maxchange = 0.0;
        let mut work = BlockWork::default();
        for icol in 0..self.colors.len() {
            let mut mc = 0.0;
            for i in 0..self.colors[icol].len() {
                let bi = self.colors[icol][i];
                if !self.dirty[bi] {
                    continue;
                }
                self.dirty[bi] = false;
                let bl = self.blocks[bi];
                let ch = self.block_step(bl, &mut work);
                if ch > 1e-7 {
                    self.mark_neighbours_dirty(bl);
                }
                mc = smax(mc, ch);
            }
            maxchange = smax(maxchange, mc);
        }
        maxchange
    }

    /// The elements adjacent to the blocks (`RegionElements`).
    fn region_elements(&self) -> Vec<usize> {
        let mut mark = vec![false; self.ne()];
        for &bl in &self.blocks {
            for &ei in self.elements(bl) {
                mark[ei] = true;
            }
        }
        (0..mark.len()).filter(|&i| mark[i]).collect()
    }

    fn update_bounds(&mut self, els: &[usize], t: f64, depth: i32) {
        for &ei in els {
            let (lo, up) = self.element_bounds(ei, t, depth);
            self.lower[ei] = lo;
            self.upper[ei] = up;
        }
    }

    /// Sweeps until all targets reach `t` or the coefficients stop moving,
    /// returns the largest relative change of the last sweep (`Optimize`).
    fn optimize(&mut self, t: f64, targets: &[usize], maxsweeps: i32) -> f64 {
        if self.blocks.is_empty() {
            return 0.0;
        }
        self.touched = vec![false; self.ne()];
        let mut change = 0.0;
        for _ in 0..maxsweeps {
            self.touched.fill(false);
            change = self.sweep();
            let upd: Vec<usize> = (0..self.touched.len()).filter(|&i| self.touched[i]).collect();
            self.update_bounds(&upd, t, 1);
            let nbelow = targets.iter().filter(|&&ei| self.lower[ei] < t).count();
            if nbelow == 0 || change < 1e-4 {
                break;
            }
        }
        // sharpen the undecided ones
        let region = self.region_elements();
        let amb: Vec<usize> = region.into_iter().filter(|&ei| self.lower[ei] < t && self.upper[ei] >= t).collect();
        let depth = self.params.bezier_depth;
        self.update_bounds(&amb, t, depth);
        change
    }

    // ------------------------------------------------------------
    //   unlocking by need
    // ------------------------------------------------------------

    /// A boundary face whose own parametrisation folds makes the element
    /// invalid at that face for any interior bending (`SurfaceFolded`).
    fn surface_folded(&self, ei: usize, t: f64) -> bool {
        let n = self.order + 2;
        let ev = self.evaluator();
        for &f in &self.elfaces[ei] {
            if !self.ffixed[f] || self.freleased[f] {
                continue;
            }
            let Some(sei) = self.face2sel[f] else { continue };
            let sel = &self.mesh.surface_elements()[sei];
            if sel.typ() != ElementType::Trig {
                continue;
            }
            let ns = (self.point(sel[0]) - self.point(sel[2])).cross(&(self.point(sel[1]) - self.point(sel[2])));
            for i in 0..=n {
                for j in 0..=n - i {
                    let (_, dx) =
                        ev.surface_transformation(sei, [f64::from(i) / f64::from(n), f64::from(j) / f64::from(n)]);
                    let nc = Vec3::new(dx[0][0], dx[1][0], dx[2][0]).cross(&Vec3::new(dx[0][1], dx[1][1], dx[2][1]));
                    if nc * ns < t * (ns * ns) {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn unfixable_by_bending(&self, ei: usize, t: f64) -> bool {
        self.surface_folded(ei, t) || self.fixed_corner(ei, t)
    }

    /// A corner with det below `t` whose edges are all fixed: bending
    /// cannot repair it (`FixedCorner`).
    fn fixed_corner(&self, ei: usize, t: f64) -> bool {
        let mut ev = ElemEval::default();
        self.setup_eval(ei, &mut ev);
        if !ev.is_tet() {
            return false;
        }
        let edges = tet_edges();
        let eledges = &self.eledges[ei];
        let vxi = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]];
        for (v, x) in vxi.iter().enumerate() {
            let (jc, js) = ev.jacobians(&self.ce, *x);
            if jc.det() / js.det() >= t {
                continue;
            }
            let mut allfixed = true;
            for i in 0..6 {
                if (edges[i][0] as usize == v || edges[i][1] as usize == v)
                    && (!self.efixed[eledges[i]] || self.ereleased[eledges[i]])
                {
                    allfixed = false;
                }
            }
            if allfixed {
                return true;
            }
        }
        false
    }

    /// An inner vertex at or behind a curved boundary face of the element
    /// (`Pierced`).
    fn pierced(&self, ei: usize) -> bool {
        let el = &self.mesh.volume_elements()[ei];
        if el.typ() != ElementType::Tet {
            return false;
        }
        let lfaces = ElementType::Tet.faces();
        let faces = &self.elfaces[ei];
        let n = self.order + 2;
        let ev = self.evaluator();
        for i in 0..4 {
            if !self.ffixed[faces[i]] {
                continue;
            }
            let Some(sei) = self.face2sel[faces[i]] else { continue };
            let vl = (6 - lfaces[i][0] - lfaces[i][1] - lfaces[i][2]) as usize;
            if self.vfixed[pidx(el[vl])] {
                continue;
            }
            let a = self.point(el[lfaces[i][0] as usize]);
            let b = self.point(el[lfaces[i][1] as usize]);
            let c = self.point(el[lfaces[i][2] as usize]);
            let mut nrm = (b - a).cross(&(c - a));
            nrm.normalize();
            let pv = self.point(el[vl]);
            if (pv - a) * nrm < 0.0 {
                nrm = -1.0 * nrm;
            }
            let hv = (pv - a) * nrm;
            for ix in 0..=n {
                for iy in 0..=n - ix {
                    let (x, _) =
                        ev.surface_transformation(sei, [f64::from(ix) / f64::from(n), f64::from(iy) / f64::from(n)]);
                    if (x - a) * nrm >= hv {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn classify(&mut self) {
        let mut causes = vec![0; 5];
        for ei in 0..self.ne() {
            if self.lower[ei] >= self.params.eps {
                continue;
            }
            let allbnd = self.mesh.volume_elements()[ei]
                .pnums()
                .iter()
                .all(|&p| self.mesh.points()[pidx(p)].typ() != PointType::Inner);
            let cause = if self.surface_folded(ei, self.params.eps) {
                0
            } else if allbnd {
                1
            } else if self.pierced(ei) {
                2
            } else if self.fixed_corner(ei, self.params.eps) {
                3
            } else {
                4
            };
            causes[cause] += 1;
        }
        self.info.causes = causes;
    }

    // ------------------------------------------------------------
    //   vertex relaxation before the bending
    // ------------------------------------------------------------

    /// A Newton step with a difference Hessian on the distortion energy as
    /// a function of the position of vertex `v` (`VertexStep`).
    fn vertex_step(&mut self, v: PointIndex, p0: &[Point3]) -> f64 {
        struct VertexIp {
            jc: Mat3,
            js: Mat3,
            jrefinv: Mat3,
            dl: Vec3,
            w: f64,
            detref: f64,
        }
        let x0 = self.point(v).to_vector();
        let els = self.vert2el[pidx(v)].clone();
        let mut h = 0.0;
        for &ei in &els {
            h += netgen_gprim::math::cbrt(self.elvol[ei].abs());
        }
        h /= els.len().max(1) as f64;
        let mut ips = Vec::new();
        let mut ev = ElemEval::default();
        let mut sm: f64 = 1e300;
        for &ei in &els {
            if self.mesh.volume_elements()[ei].typ() != ElementType::Tet {
                return 0.0;
            }
            self.setup_eval(ei, &mut ev);
            let lv = (0..ev.nv).rev().find(|&j| ev.pnums[j] == v).expect("vertex of the element");
            let ir = int_rule(RuleType::Tet, self.quad_n);
            for (i, x) in ir.pts.iter().enumerate() {
                let (mut jc, mut js) = ev.jacobians(&self.ce, *x);
                let mut jref = Mat3::splat(0.0);
                for j in 0..ev.nv {
                    for a in 0..3 {
                        for k in 0..3 {
                            jref[(a, k)] += p0[pidx(ev.pnums[j])][a] * ev.dshapes[j][k];
                        }
                    }
                }
                let jrefinv = jref.inverse();
                let detref = jref.det();
                let dl = ev.dshape(lv);
                sm = smin(sm, (jc * jrefinv).det());
                for a in 0..3 {
                    for k in 0..3 {
                        jc[(a, k)] -= x0[a] * dl[k];
                        js[(a, k)] -= x0[a] * dl[k];
                    }
                }
                ips.push(VertexIp { jc, js, jrefinv, dl, w: ir.w[i] * detref.abs(), detref });
            }
        }
        let epsreg = 1e-2;
        let dist = Distortion { delta2: if sm < epsreg { epsreg * (epsreg - sm) } else { 0.0 } };
        let energy = |x: Vec3| -> f64 {
            let mut e = 0.0;
            for ip in &ips {
                let (mut jc, mut js) = (ip.jc, ip.js);
                for a in 0..3 {
                    for k in 0..3 {
                        jc[(a, k)] += x[a] * ip.dl[k];
                        js[(a, k)] += x[a] * ip.dl[k];
                    }
                }
                // the straight element must keep its orientation
                if js.det() / ip.detref < 0.1 {
                    return 1e300;
                }
                let f = dist.eval(&(jc * ip.jrefinv), None, None);
                if f >= 1e300 {
                    return 1e300;
                }
                e += ip.w * f;
            }
            e
        };
        let e0 = energy(x0);
        if e0 >= 1e300 {
            return 0.0;
        }
        let d = 1e-4 * h;
        let mut g = Vec3::new(0.0, 0.0, 0.0);
        let mut hm = Mat3::splat(0.0);
        for i in 0..3 {
            let (mut xp, mut xm) = (x0, x0);
            xp[i] += d;
            xm[i] -= d;
            let (ep, em) = (energy(xp), energy(xm));
            if ep >= 1e300 || em >= 1e300 {
                return 0.0;
            }
            g[i] = (ep - em) / (2.0 * d);
            hm[(i, i)] = (ep - 2.0 * e0 + em) / (d * d);
        }
        for i in 0..3 {
            for j in i + 1..3 {
                let (mut xpp, mut xpm, mut xmp, mut xmm) = (x0, x0, x0, x0);
                xpp[i] += d;
                xpp[j] += d;
                xpm[i] += d;
                xpm[j] -= d;
                xmp[i] -= d;
                xmp[j] += d;
                xmm[i] -= d;
                xmm[j] -= d;
                let v = (energy(xpp) - energy(xpm) - energy(xmp) + energy(xmm)) / (4.0 * d * d);
                hm[(i, j)] = v;
                hm[(j, i)] = v;
            }
        }
        let trace = hm[(0, 0)] + hm[(1, 1)] + hm[(2, 2)];
        let mut mu = 0.0;
        let mut hd = [0.0; 9];
        let mut dir = [0.0; 3];
        let mg = [-g[0], -g[1], -g[2]];
        let mut ok = false;
        for _ in 0..10 {
            if ok {
                break;
            }
            for i in 0..3 {
                for j in 0..3 {
                    hd[3 * i + j] = hm[(i, j)] + if i == j { mu } else { 0.0 };
                }
            }
            ok = cholesky_solve(3, &hd, &mg, &mut dir);
            if !ok {
                mu = if mu == 0.0 { 1e-6 * trace.abs() / 3.0 + 1e-300 } else { 10.0 * mu };
            }
        }
        if !ok {
            return 0.0;
        }
        let gd = g[0] * dir[0] + g[1] * dir[1] + g[2] * dir[2];
        if gd >= 0.0 {
            return 0.0;
        }
        let mut alpha = 1.0;
        for _ in 0..15 {
            let x = x0 + alpha * Vec3::new(dir[0], dir[1], dir[2]);
            if energy(x) <= e0 + 1e-4 * alpha * gd {
                self.mesh.points_mut()[pidx(v)].set_point(x.to_point());
                return (x - x0).length() / h;
            }
            alpha *= 0.5;
        }
        0.0
    }

    /// Moves inner vertices around the bad elements (`MakeRoom`).
    fn make_room(&mut self) {
        let np = self.mesh.points().len();
        let mut cand = vec![false; np];
        let mut any = false;
        for ei in 0..self.ne() {
            if self.lower[ei] < self.params.quality {
                for &p in self.mesh.volume_elements()[ei].pnums() {
                    cand[pidx(p)] = true;
                    any = true;
                }
            }
        }
        if !any {
            return;
        }
        for _ in 0..self.params.vertex_layers {
            let mut next = cand.clone();
            for pi in 0..np {
                if cand[pi] {
                    for &ei in &self.vert2el[pi] {
                        for &pj in self.mesh.volume_elements()[ei].pnums() {
                            next[pidx(pj)] = true;
                        }
                    }
                }
            }
            cand = next;
        }
        let verts: Vec<usize> = (0..np).filter(|&p| cand[p] && !self.vfixed[p]).collect();
        if verts.is_empty() {
            return;
        }
        let p0: Vec<Point3> = self.mesh.points().iter().map(|p| *p.point()).collect();
        let (col, ncol) = compute_coloring(verts.len(), self.ne(), |i| self.vert2el[verts[i]].clone());
        let mut vcolors = vec![Vec::new(); ncol];
        for (i, &c) in col.iter().enumerate() {
            vcolors[c as usize].push(i);
        }
        for _ in 0..self.params.vertex_sweeps {
            let mut maxchange = 0.0;
            for row in &vcolors {
                let mut mc = 0.0;
                for &i in row {
                    mc = smax(mc, self.vertex_step(PointIndex::from_usize(verts[i]), &p0));
                }
                maxchange = smax(maxchange, mc);
            }
            if maxchange < 1e-4 {
                break;
            }
        }

        // the straight elements changed: volumes and bounds
        let mut changed = vec![false; self.ne()];
        for &pi in &verts {
            let dd = netgen_gprim::dist(self.mesh.points()[pi].point(), &p0[pi]);
            if dd > 0.0 {
                self.info.nmoved += 1;
                let mut h = 0.0;
                for &ei in &self.vert2el[pi] {
                    changed[ei] = true;
                    h += netgen_gprim::math::cbrt(self.elvol[ei].abs());
                }
                h /= self.vert2el[pi].len().max(1) as f64;
                self.info.max_vertex_move = smax(self.info.max_vertex_move, dd / h);
            }
        }
        for ei in 0..self.ne() {
            if changed[ei] {
                self.elvol[ei] = self.mesh.volume_elements()[ei].volume(self.mesh.points());
                let (lo, up) = self.element_bounds(ei, self.params.quality, -1);
                self.lower[ei] = lo;
                self.upper[ei] = up;
            }
        }
    }

    /// Frees the interior entities of the elements and raises their order
    /// (`Unlock`).
    fn unlock(&mut self, els: &[usize], depth: i32) {
        let mut newe = Vec::new();
        let mut newf = Vec::new();
        for &ei in els {
            if self.eldepth[ei] == -1 {
                self.eldepth[ei] = depth;
            }
            for &e in &self.eledges[ei] {
                if !self.efixed[e] && !self.efree[e] {
                    self.efree[e] = true;
                    self.edepth[e] = depth;
                    newe.push(e);
                }
            }
            for &f in &self.elfaces[ei] {
                if !self.ffixed[f] && !self.ffree[f] {
                    self.ffree[f] = true;
                    self.fdepth[f] = depth;
                    newf.push(f);
                }
            }
        }
        for &e in &newe {
            for &ei in &self.edge2el[e] {
                if self.eldepth[ei] == -1 {
                    self.eldepth[ei] = depth + 1;
                }
            }
        }
        for &f in &newf {
            for &ei in &self.face2el[f] {
                if self.eldepth[ei] == -1 {
                    self.eldepth[ei] = depth + 1;
                }
            }
        }
        raise_order(&mut self.ce, &self.topo, &newe, &newf);
    }

    fn bend_interior(&mut self) {
        let q = self.params.quality;
        let mut bad: Vec<usize> = (0..self.ne()).filter(|&ei| self.lower[ei] < q).collect();
        if bad.is_empty() {
            return;
        }
        let mut stalled = vec![false; self.ne()];
        for &ei in &bad {
            if self.unfixable_by_bending(ei, q) {
                stalled[ei] = true;
            }
        }
        self.info.depth_histogram = vec![0; (self.params.max_depth + 1) as usize];
        for depth in 0..=self.params.max_depth {
            let active: Vec<usize> = bad.iter().copied().filter(|&ei| !stalled[ei]).collect();
            if active.is_empty() {
                break;
            }
            self.info.depth_histogram[depth as usize] = active.len();
            let before = self.lower.clone();
            if depth == 0 {
                self.unlock(&active, 0);
            } else {
                // next layer: elements sharing an edge with the still-bad ones
                let mut layer = Vec::new();
                let mut mark = vec![false; self.ne()];
                for &ei in &active {
                    for &e in &self.eledges[ei] {
                        for &nb in &self.edge2el[e] {
                            if !mark[nb] {
                                mark[nb] = true;
                                layer.push(nb);
                            }
                        }
                    }
                }
                self.unlock(&layer, depth);
            }
            self.build_blocks(false);
            let ms = self.params.max_sweeps;
            self.optimize(q, &active, ms);
            let mut stillbad = Vec::new();
            for &ei in &active {
                if self.lower[ei] >= q {
                    continue;
                }
                stillbad.push(ei);
                // a layer that closed less than 1% of the gap will not be helped by the next one
                if self.lower[ei] - before[ei] < 0.01 * (q - before[ei]) {
                    stalled[ei] = true;
                }
            }
            bad = stillbad;
        }
    }

    // ------------------------------------------------------------
    //   release of boundary curving
    // ------------------------------------------------------------

    fn surface_samples(&self, sei: usize) -> Vec<Point3> {
        let n = 2 * self.order + 1;
        let typ = self.mesh.surface_elements()[sei].typ();
        let quad = typ == ElementType::Quad || typ == ElementType::Quad8;
        let ev = self.evaluator();
        let mut pts = Vec::new();
        for i in 0..=n {
            for j in 0..=n {
                if !quad && i + j > n {
                    continue;
                }
                pts.push(ev.surface_transformation(sei, [f64::from(i) / f64::from(n), f64::from(j) / f64::from(n)]).0);
            }
        }
        pts
    }

    fn store_surface_samples(&mut self, sei: usize) {
        if self.surf_samples.contains_key(&sei) {
            return;
        }
        let pts = self.surface_samples(sei);
        self.surf_samples.insert(sei, pts);
    }

    fn release_boundary(&mut self) {
        let eps = self.params.eps;
        self.edgecoeffs0 = self.ce.edgecoeffs.clone();
        self.facecoeffs0 = self.ce.facecoeffs.clone();
        self.elambda = vec![0.0; self.efixed.len()];
        self.flambda = vec![0.0; self.ffixed.len()];

        for pass in 0..self.params.max_release_passes {
            let mut bad: Vec<usize> = (0..self.ne()).filter(|&ei| self.lower[ei] < eps).collect();
            if bad.is_empty() {
                break;
            }

            // boundary entities of the bad elements and `pass` layers around them
            let mut layer = bad.clone();
            let mut mark = vec![false; self.ne()];
            for &ei in &bad {
                mark[ei] = true;
            }
            for _ in 0..pass {
                let mut next = Vec::new();
                for &ei in &layer {
                    for &p in self.mesh.volume_elements()[ei].pnums() {
                        for &nb in &self.vert2el[pidx(p)] {
                            if !mark[nb] {
                                mark[nb] = true;
                                next.push(nb);
                            }
                        }
                    }
                }
                layer = next;
            }
            let marked: Vec<usize> = (0..mark.len()).filter(|&i| mark[i]).collect();

            // free the interior of these elements too; raising the order
            // reallocates, so the reference of released entities is remapped
            let oldeidx = self.ce.edgecoeffsindex.clone();
            let oldfidx = self.ce.facecoeffsindex.clone();
            let olde0 = self.edgecoeffs0.clone();
            let oldf0 = self.facecoeffs0.clone();
            self.unlock(&marked, 0);
            self.edgecoeffs0 = self.ce.edgecoeffs.clone();
            self.facecoeffs0 = self.ce.facecoeffs.clone();
            let idx = &self.ce.edgecoeffsindex;
            for e in 0..self.ereleased.len() {
                if self.ereleased[e] {
                    let m = (oldeidx[e + 1] - oldeidx[e]).min(idx[e + 1] - idx[e]);
                    for j in 0..m {
                        self.edgecoeffs0[(idx[e] + j) as usize] = olde0[(oldeidx[e] + j) as usize];
                    }
                }
            }
            let idx = &self.ce.facecoeffsindex;
            for f in 0..self.freleased.len() {
                if self.freleased[f] {
                    let m = (oldfidx[f + 1] - oldfidx[f]).min(idx[f + 1] - idx[f]);
                    for j in 0..m {
                        self.facecoeffs0[(idx[f] + j) as usize] = oldf0[(oldfidx[f] + j) as usize];
                    }
                }
            }

            let mut nnew = 0;
            for &ei in &marked {
                for k in 0..self.eledges[ei].len() {
                    let e = self.eledges[ei][k];
                    if self.efixed[e]
                        && !self.ereleased[e]
                        && self.ce.edgecoeffsindex[e + 1] > self.ce.edgecoeffsindex[e]
                    {
                        for sei in self.edge2sel[e].clone() {
                            self.store_surface_samples(sei);
                        }
                        self.ereleased[e] = true;
                        nnew += 1;
                    }
                }
                for k in 0..self.elfaces[ei].len() {
                    let f = self.elfaces[ei][k];
                    if self.ffixed[f]
                        && !self.freleased[f]
                        && self.ce.facecoeffsindex[f + 1] > self.ce.facecoeffsindex[f]
                    {
                        if let Some(sei) = self.face2sel[f] {
                            self.store_surface_samples(sei);
                        }
                        self.freleased[f] = true;
                        nnew += 1;
                    }
                }
            }
            if nnew == 0 && pass > 0 {
                break;
            }
            self.info.nreleased += nnew;
            self.build_blocks(true);

            let region = self.region_elements();
            // continuation in the fidelity weight
            let lam_floor = 1e-5;
            let lam_start = 1e8;
            for e in 0..self.ereleased.len() {
                if self.ereleased[e] && self.elambda[e] == 0.0 {
                    self.elambda[e] = lam_start;
                }
            }
            for f in 0..self.freleased.len() {
                if self.freleased[f] && self.flambda[f] == 0.0 {
                    self.flambda[f] = lam_start;
                }
            }
            let mut isbad = vec![false; self.ne()];
            let mut last = false;
            let mut radius = 1;
            let done;
            loop {
                self.dirty.fill(true);
                let ms = if last { self.params.max_sweeps } else { self.params.max_sweeps.min(3) };
                let change = self.optimize(eps, &bad, ms);
                // released entities may have hurt neighbours, they join the targets
                bad = region.iter().copied().filter(|&ei| self.lower[ei] < eps).collect();
                let d = bad.is_empty();
                if d || last {
                    done = d;
                    break;
                }

                // lower the weight only on entities within `radius` vertex
                // layers of a still invalid element
                isbad.fill(false);
                let mut front = bad.clone();
                for &ei in &bad {
                    isbad[ei] = true;
                }
                for _ in 0..radius {
                    let mut next = Vec::new();
                    for &ei in &front {
                        for &p in self.mesh.volume_elements()[ei].pnums() {
                            for &nb in &self.vert2el[pidx(p)] {
                                if !isbad[nb] {
                                    isbad[nb] = true;
                                    next.push(nb);
                                }
                            }
                        }
                    }
                    front = next;
                }
                let factor = if change < 1e-3 { 10.0 } else { 2.0 };
                let mut nlowered = 0;
                let lower_lam = |lam: &mut f64, els: &[usize], nlowered: &mut usize| {
                    if *lam > lam_floor {
                        for &ei in els {
                            if isbad[ei] {
                                *lam = smax(lam_floor, *lam / factor);
                                *nlowered += 1;
                                break;
                            }
                        }
                    }
                };
                for e in 0..self.ereleased.len() {
                    if self.ereleased[e] {
                        lower_lam(&mut self.elambda[e], &self.edge2el[e], &mut nlowered);
                    }
                }
                for f in 0..self.freleased.len() {
                    if self.freleased[f] {
                        lower_lam(&mut self.flambda[f], &self.face2el[f], &mut nlowered);
                    }
                }
                // everything near the invalid elements is at the floor:
                // widen, then one last full optimization
                if nlowered == 0 {
                    if radius < 3 {
                        radius += 1;
                    } else {
                        last = true;
                    }
                }
            }
            if done {
                break;
            }
        }

        // geometric error on the touched surface elements
        let mut err = self.info.geometry_error;
        for (&sei, old) in &self.surf_samples {
            let now = self.surface_samples(sei);
            for (a, b) in now.iter().zip(old) {
                err = smax(err, netgen_gprim::dist(a, b));
            }
        }
        self.info.geometry_error = err;
    }

    // ------------------------------------------------------------
    //   straightening
    // ------------------------------------------------------------

    fn straighten(&mut self) {
        struct Cand {
            bl: Block,
            depth: i32,
            rel: f64,
        }
        let maxc = |s: &Self, bl: Block| s.coefs(bl).iter().fold(0.0, |m, c| smax(m, c.length()));
        let mut cands = Vec::new();
        for e in 0..self.efree.len() {
            if self.efree[e] {
                let bl = Block { face: false, nr: e };
                let mx = maxc(self, bl);
                if mx > 0.0 {
                    cands.push(Cand { bl, depth: self.edepth[e], rel: mx / self.entity_size(bl) });
                }
            }
        }
        for f in 0..self.ffree.len() {
            if self.ffree[f] {
                let bl = Block { face: true, nr: f };
                let mx = maxc(self, bl);
                if mx > 0.0 {
                    cands.push(Cand { bl, depth: self.fdepth[f], rel: mx / self.entity_size(bl) });
                }
            }
        }
        let tol = self.params.straighten_tol;
        if tol > 0.0 {
            for e in 0..self.efixed.len() {
                if self.efixed[e] && !self.ereleased[e] {
                    let bl = Block { face: false, nr: e };
                    let mx = maxc(self, bl);
                    if mx > 0.0 && mx < tol * self.entity_size(bl) {
                        cands.push(Cand { bl, depth: -1, rel: mx / self.entity_size(bl) });
                    }
                }
            }
            for f in 0..self.ffixed.len() {
                if self.ffixed[f] && !self.freleased[f] {
                    let bl = Block { face: true, nr: f };
                    let mx = maxc(self, bl);
                    if mx > 0.0 && mx < tol * self.entity_size(bl) {
                        cands.push(Cand { bl, depth: -1, rel: mx / self.entity_size(bl) });
                    }
                }
            }
        }
        // upstream's std::sort is not stable; equal keys are left in
        // their order here
        cands
            .sort_by(|a, b| b.depth.cmp(&a.depth).then(a.rel.partial_cmp(&b.rel).unwrap_or(std::cmp::Ordering::Equal)));

        for cand in &cands {
            let save: Vec<Vec3> = self.coefs(cand.bl).to_vec();
            for c in self.coefs_mut(cand.bl) {
                *c = Vec3::new(0.0, 0.0, 0.0);
            }
            let mut ok = true;
            let mut newb = Vec::new();
            for &ei in self.elements(cand.bl) {
                let t = smin(self.params.quality, self.lower[ei] - 1e-12);
                let (lo, up) = self.element_bounds(ei, t, -1);
                newb.push((lo, up));
                if lo < t {
                    ok = false;
                    break;
                }
            }
            if ok {
                let els = self.elements(cand.bl).to_vec();
                for (i, ei) in els.into_iter().enumerate() {
                    self.lower[ei] = newb[i].0;
                    self.upper[ei] = newb[i].1;
                }
                if cand.depth == -1 {
                    for s in &save {
                        self.info.geometry_error = smax(self.info.geometry_error, s.length());
                    }
                }
            } else {
                self.coefs_mut(cand.bl).copy_from_slice(&save);
            }
        }
    }

    // ------------------------------------------------------------
    //   driver
    // ------------------------------------------------------------

    fn run(&mut self) {
        self.setup();
        for ei in 0..self.ne() {
            if self.is_element_curved(ei) {
                self.info.ncurved_before += 1;
            }
            if self.lower[ei] < self.params.quality {
                self.info.nbad += 1;
            }
        }
        if self.params.move_vertices && self.info.nbad > 0 {
            self.make_room();
        }
        self.bend_interior();
        self.classify();
        if self.params.reduce && self.info.nbad > 0 {
            self.release_boundary();
        }
        if self.info.nbad > 0 {
            self.straighten();
        }
        compress_coefficients(&mut self.ce);
        let eps = self.params.eps;
        for ei in 0..self.ne() {
            if self.lower[ei] < eps {
                if self.upper[ei] >= eps {
                    let (lo, up) = self.element_bounds(ei, eps, self.params.bezier_depth + 3);
                    self.lower[ei] = lo;
                    self.upper[ei] = up;
                    if lo >= eps {
                        if self.is_element_curved(ei) {
                            self.info.ncurved_after += 1;
                        }
                        continue;
                    }
                    if up >= eps {
                        self.info.nundecided += 1;
                    }
                }
                self.info.nremaining += 1;
            }
            if self.is_element_curved(ei) {
                self.info.ncurved_after += 1;
            }
        }
    }
}

/// Repairs invalid curved elements of a 3D mesh (`ExtendCurving`): bends
/// the interior near elements whose `det J_c / det J_s` falls below the
/// quality, and reduces the boundary curving where that is not enough.
/// Does nothing for straight or rational curving.
///
/// # Errors
///
/// If the mesh is not 3D.
///
/// # Panics
///
/// For meshes with other than tetrahedral volume elements.
pub fn extend_curving(mesh: &mut Mesh, params: &ExtendCurvingParameters) -> Result<ExtendCurvingInfo, String> {
    if mesh.dimension() != 3 {
        return Err("ExtendCurving: only 3D volume meshes are supported".into());
    }
    if mesh.curved.order <= 1 || mesh.curved.rational {
        return Ok(ExtendCurvingInfo::default());
    }
    mesh.update_topology();
    let mut opt = Optimizer::new(mesh, params);
    opt.run();
    Ok(opt.finish())
}

/// [`extend_curving`], then the curved flags of the elements
/// (`Mesh::ExtendCurving`).
///
/// # Errors
///
/// If the mesh is not 3D.
pub fn mesh_extend_curving(mesh: &mut Mesh, params: &ExtendCurvingParameters) -> Result<ExtendCurvingInfo, String> {
    let info = extend_curving(mesh, params)?;
    let topo = crate::curvedelems::Topo::new(mesh);
    let ce = mesh.curved.clone();
    let nse = mesh.surface_elements().len();
    for sei in 0..nse {
        let el = &mesh.surface_elements()[sei];
        let curved = if el.typ() != ElementType::Trig {
            true
        } else if !ce.ishighorder {
            false
        } else {
            let edges = topo.element_edges(el.typ(), el.pnums());
            let f = topo.surface_face(mesh, sei);
            let mut ndof = 3;
            if ce.order > 1 {
                for e in edges {
                    ndof += (ce.edgecoeffsindex[e + 1] - ce.edgecoeffsindex[e]) as usize;
                }
                ndof += (ce.facecoeffsindex[f + 1] - ce.facecoeffsindex[f]) as usize;
            }
            ndof > 3
        };
        mesh.surface_element_mut(netgen_mesh::index::SurfaceElementIndex::from_usize(sei))
            .expect("element")
            .set_curved(curved);
    }
    for ei in 0..mesh.volume_elements().len() {
        let el = &mesh.volume_elements()[ei];
        let curved = el.typ() != ElementType::Tet || {
            let e = topo.element_edges(el.typ(), el.pnums());
            let f = topo.element_faces(el.typ(), el.pnums());
            crate::curvedelems::element_ndof(&ce, 4, &e, &f) > 4
        };
        mesh.volume_element_mut(netgen_mesh::index::ElementIndex::from_usize(ei)).expect("element").set_curved(curved);
    }
    Ok(info)
}

/// Certified bounds of `min det J_c / det J_s` per volume element, refined
/// by `bezier_depth` subdivisions (`CurvedElementQuality`).
///
/// # Panics
///
/// For meshes with other than tetrahedral volume elements.
pub fn curved_element_quality(mesh: &mut Mesh, bezier_depth: i32) -> (Vec<f64>, Vec<f64>) {
    let params = ExtendCurvingParameters { bezier_depth, ..ExtendCurvingParameters::default() };
    mesh.update_topology();
    let opt = Optimizer::new(mesh, &params);
    let ne = opt.ne();
    let (mut lower, mut upper) = (vec![0.0; ne], vec![0.0; ne]);
    for ei in 0..ne {
        let (lo, up) = opt.element_bounds(ei, f64::NAN, -1);
        lower[ei] = lo;
        upper[ei] = up;
    }
    opt.finish();
    (lower, upper)
}
