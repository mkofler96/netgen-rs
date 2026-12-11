//! Rule-based improvement of quad-dominated surface meshes
//! (`MeshOptimize2d::GenericImprove` of `improve2gen.cpp`), which edge
//! swapping runs instead when quads touch surface points.
//!
//! Each rule replaces a pattern of neighbouring elements (two triangles,
//! two or three quads, a quad and triangles) by fewer or better shaped
//! ones, if that does not raise the deviation of the node valences from 4
//! and keeps or lowers the summed Jacobian badness.

use netgen_mesh::{Element2d, FaceRegionIndex, PointGeomInfo, PointIndex, SurfaceElementIndex};

use crate::improve2::MeshOptimize2d;

/// An improvement rule (`ImprovementRule`); points are 0-based.
struct ImprovementRule {
    oldels: Vec<Vec<usize>>,
    newels: Vec<Vec<usize>>,
    deledges: Vec<[usize; 2]>,
    incelsonnode: Vec<i32>,
    reused: Vec<bool>,
    bonus: i32,
    onp: usize,
}

impl ImprovementRule {
    fn new(oldels: &[&[usize]], newels: &[&[usize]], deledges: &[[usize; 2]], onp: usize, bonus: i32) -> Self {
        // upstream's points p1..p7 are 1-based
        let z = |els: &[&[usize]]| els.iter().map(|e| e.iter().map(|&p| p - 1).collect()).collect::<Vec<Vec<usize>>>();
        let oldels = z(oldels);
        let newels = z(newels);
        let mut incelsonnode = vec![0; onp];
        let mut reused = vec![false; onp];
        for el in &oldels {
            for &p in el {
                incelsonnode[p] -= 1;
            }
        }
        for el in &newels {
            for &p in el {
                incelsonnode[p] += 1;
                reused[p] = true;
            }
        }
        Self {
            oldels,
            newels,
            deledges: deledges.iter().map(|e| [e[0] - 1, e[1] - 1]).collect(),
            incelsonnode,
            reused,
            bonus,
            onp,
        }
    }
}

/// The rules in upstream's order.
fn rules() -> Vec<ImprovementRule> {
    vec![
        // 2 triangles to quad
        ImprovementRule::new(&[&[1, 2, 3], &[3, 2, 4]], &[&[1, 2, 4, 3]], &[[2, 3]], 4, 2),
        // 2 quad to 1 quad
        ImprovementRule::new(&[&[1, 2, 3, 4], &[4, 3, 2, 5]], &[&[1, 2, 5, 4]], &[[2, 3], [3, 4]], 5, 0),
        // swap quads
        ImprovementRule::new(&[&[1, 2, 3, 4], &[3, 2, 5, 6]], &[&[1, 6, 3, 4], &[1, 2, 5, 6]], &[[2, 3]], 6, 0),
        // three quads to 2
        ImprovementRule::new(
            &[&[1, 2, 3, 4], &[2, 5, 6, 3], &[3, 6, 7, 4]],
            &[&[1, 2, 5, 4], &[4, 5, 6, 7]],
            &[[2, 3], [3, 4], [3, 6]],
            7,
            -1,
        ),
        // quad + 2 connected trigs to quad
        ImprovementRule::new(
            &[&[1, 2, 3, 4], &[2, 5, 3], &[3, 5, 4]],
            &[&[1, 2, 5, 4]],
            &[[2, 3], [3, 4], [3, 5]],
            5,
            0,
        ),
        // quad + 2 non-connected trigs to quad (a and b)
        ImprovementRule::new(
            &[&[1, 2, 3, 4], &[2, 6, 3], &[1, 4, 5]],
            &[&[1, 3, 4, 5], &[1, 2, 6, 3]],
            &[[1, 4], [2, 3]],
            6,
            0,
        ),
        ImprovementRule::new(
            &[&[1, 2, 3, 4], &[2, 6, 3], &[1, 4, 5]],
            &[&[1, 2, 4, 5], &[4, 2, 6, 3]],
            &[[1, 4], [2, 3]],
            6,
            0,
        ),
        // two quad + trig -> one quad + trig
        ImprovementRule::new(
            &[&[1, 2, 3, 4], &[2, 5, 6, 3], &[4, 3, 6]],
            &[&[1, 2, 6, 4], &[2, 5, 6]],
            &[[2, 3], [3, 4], [3, 6]],
            6,
            -1,
        ),
        // swap quad + trig (a and b)
        ImprovementRule::new(&[&[1, 2, 3, 4], &[2, 5, 3]], &[&[2, 5, 3, 4], &[1, 2, 4]], &[[2, 3]], 5, 0),
        ImprovementRule::new(&[&[1, 2, 3, 4], &[2, 5, 3]], &[&[1, 2, 5, 3], &[1, 3, 4]], &[[2, 3]], 5, 0),
    ]
}

fn sidx(si: SurfaceElementIndex) -> usize {
    si.idx().expect("invalid surface element")
}

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

impl MeshOptimize2d<'_> {
    /// Rule-based improvement of the current face, or of every face if
    /// none is set (`GenericImprove`); compresses the mesh.
    pub fn generic_improve(&mut self) {
        if !self.faceindex.is_valid() {
            for fi in 0..self.mesh.face_descriptors().len() {
                self.faceindex = FaceRegionIndex::from_usize(fi);
                self.generic_improve();
            }
            self.faceindex = FaceRegionIndex::INVALID;
            return;
        }
        let faceindex = self.faceindex;
        let np = self.mesh.points().len();
        let ne = self.mesh.surface_elements().len();
        let surfnr = self.mesh.face_descriptor(faceindex).expect("face descriptor").surfnr();
        let rules = rules();

        let mut elonnode: Vec<Vec<SurfaceElementIndex>> = vec![Vec::new(); np];
        let mut nelonnode = vec![-4i32; np];
        for (i, el) in self.mesh.surface_elements().iter().enumerate() {
            if el.index() == faceindex && !el.is_deleted() {
                for &pi in el.pnums() {
                    elonnode[pidx(pi)].push(SurfaceElementIndex::from_usize(i));
                }
            }
            if !el.is_deleted() {
                for &pi in el.pnums() {
                    nelonnode[pidx(pi)] += 1;
                }
            }
        }
        let mut nbels: Vec<Vec<SurfaceElementIndex>> = vec![Vec::new(); ne];
        for (i, el) in self.mesh.surface_elements().iter().enumerate() {
            if el.index() == faceindex && !el.is_deleted() {
                for &pi in el.pnums() {
                    for &nbel in &elonnode[pidx(pi)] {
                        if !nbels[i].contains(&nbel) {
                            nbels[i].push(nbel);
                        }
                    }
                }
            }
        }

        for rule in &rules {
            let nold = rule.oldels.len();
            let mut elmap = vec![SurfaceElementIndex::INVALID; nold];
            let mut pmap = vec![PointIndex::INVALID; rule.onp];
            let mut pgi = vec![PointGeomInfo::default(); rule.onp];

            for sei in 0..ne {
                if self.mesh.surface_elements()[sei].is_deleted() {
                    continue;
                }
                elmap[0] = SurfaceElementIndex::from_usize(sei);
                let neighbours = &nbels[sei];
                let np0 = self.mesh.surface_elements()[sei].np();
                for rot0 in 0..np0 {
                    let el0 = &self.mesh.surface_elements()[sei];
                    let rel0 = &rule.oldels[0];
                    if el0.index() != faceindex || el0.is_deleted() || el0.np() != rel0.len() {
                        continue;
                    }
                    pmap.fill(PointIndex::INVALID);
                    // PNumMod (k + rot + 1): 0-based (k + rot) % np
                    for k in 0..el0.np() {
                        pmap[rel0[k]] = el0[(k + rot0) % el0.np()];
                        pgi[rel0[k]] = el0.geominfo()[(k + rot0) % el0.np()];
                    }

                    let mut ok = true;
                    for i in 1..nold {
                        let rel = &rule.oldels[i];
                        let mut possible = false;
                        let mut nbi = 0;
                        while nbi < neighbours.len() {
                            let el = &self.mesh.surface_elements()[sidx(neighbours[nbi])];
                            if !el.is_deleted() && el.np() == rel.len() {
                                for rot in 0..rel.len() {
                                    possible = true;
                                    for k in 0..rel.len() {
                                        if pmap[rel[k]].is_valid() && pmap[rel[k]] != el[(k + rot) % el.np()] {
                                            possible = false;
                                        }
                                    }
                                    if possible {
                                        for k in 0..el.np() {
                                            pmap[rel[k]] = el[(k + rot) % el.np()];
                                            pgi[rel[k]] = el.geominfo()[(k + rot) % el.np()];
                                        }
                                        break;
                                    }
                                }
                                if possible {
                                    break;
                                }
                            }
                            nbi += 1;
                        }
                        if !possible {
                            ok = false;
                            break;
                        }
                        elmap[i] = neighbours[nbi];
                    }

                    let mut i = 0;
                    while ok && i < rule.deledges.len() {
                        let [a, b] = rule.deledges[i];
                        ok = self.mesh.segment_between(pmap[a], pmap[b]).is_none();
                        i += 1;
                    }
                    if !ok {
                        continue;
                    }

                    let mut olddef = 0;
                    for &p in &pmap {
                        let v = nelonnode[pidx(p)];
                        olddef += v * v;
                    }
                    olddef += rule.bonus;
                    let mut newdef = 0;
                    for (j, &p) in pmap.iter().enumerate() {
                        if rule.reused[j] {
                            let v = nelonnode[pidx(p)] + rule.incelsonnode[j];
                            newdef += v * v;
                        }
                    }
                    if newdef > olddef {
                        continue;
                    }

                    let points = self.mesh.points();
                    let n = self.geo.normal(surfnr, points[pidx(pmap[0])].point(), Some(&pgi[0]));
                    let mut bad1 = 0.0;
                    for &e in &elmap {
                        bad1 += self.mesh.surface_elements()[sidx(e)].calc_jacobian_badness_n(points, &n);
                    }
                    let new_element = |rnel: &Vec<usize>| {
                        let mut nel = Element2d::from_np(rnel.len()).expect("trig or quad");
                        for (k, &p) in rnel.iter().enumerate() {
                            nel[k] = pmap[p];
                        }
                        nel
                    };
                    let mut bad2 = 0.0;
                    for rnel in &rule.newels {
                        bad2 += new_element(rnel).calc_jacobian_badness_n(points, &n);
                    }
                    if bad2 > 1e3 {
                        continue;
                    }
                    if newdef == olddef && bad2 > bad1 {
                        continue;
                    }

                    for rnel in &rule.newels {
                        let mut nel = new_element(rnel);
                        nel.set_index(faceindex);
                        for (k, &p) in rnel.iter().enumerate() {
                            nel.geominfo_mut()[k] = pgi[p];
                        }
                        self.mesh.add_surface_element(nel);
                    }
                    for &e in &elmap {
                        self.mesh.surface_element_mut(e).unwrap_or_else(|| unreachable!()).delete();
                    }
                    for (j, &p) in pmap.iter().enumerate() {
                        nelonnode[pidx(p)] += rule.incelsonnode[j];
                    }
                }
            }
        }
        self.mesh.compress();
    }
}
