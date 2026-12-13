//! Surface mesh smoothing (`MeshOptimize2d::ImproveMesh`,
//! `Opti2SurfaceMinFunction` and `Opti2SurfaceMinFunctionJacobian` of
//! `smoothing2.cpp`): every surface point moves in its tangent plane to
//! minimize the badness of its triangles (or, with quads, the Jacobian
//! badness of its elements), then back onto the surface; points of one
//! colour share no element.

use std::cell::Cell;

use netgen_gprim::point::{center3, determinant};
use netgen_gprim::{Point3, Vec3};
use netgen_mesh::{MeshPoint, PointGeomInfo, PointIndex, PointType, SurfaceElementIndex};

use crate::improve2::{
    calc_triangle_badness, calc_triangle_badness_grad, clear_point_rows, fill_point_rows, point_to_surface_elements,
    MeshOptimize2d,
};
use crate::opti::{bfgs, MinFunction, OptiParameters};
use crate::params::MeshingParameters;
use crate::smoothing3::compute_coloring;

/// The patch around the point being moved (`Opti2dLocalData`).
struct LocalData {
    sp1: MeshPoint,
    gi1: PointGeomInfo,
    normal: Vec3,
    t1: Vec3,
    t2: Vec3,
    locelements: Vec<SurfaceElementIndex>,
    locrots: Vec<usize>,
    lochs: Vec<f64>,
    loc_pnts2: Vec<Point3>,
    loc_pnts3: Vec<Point3>,
    locmetricweight: f64,
    /// upstream updates it from `lochs` inside the (const) evaluations
    loch: Cell<f64>,
    surfi: i32,
    uselocalh: bool,
}

/// Badness of the patch with the point at `sp1 + x0 t1 + x1 t2`
/// (`Opti2SurfaceMinFunction`).
struct SurfaceMinFunction<'a> {
    ld: &'a LocalData,
}

impl SurfaceMinFunction<'_> {
    fn point(&self, x: &[f64]) -> Point3 {
        let ld = self.ld;
        *ld.sp1.point() + x[0] * ld.t1 + x[1] * ld.t2
    }

    fn update_h(&self, j: usize) {
        if self.ld.uselocalh {
            self.ld.loch.set(self.ld.lochs[j]);
        }
    }
}

impl MinFunction for SurfaceMinFunction<'_> {
    fn func(&self, x: &[f64]) -> f64 {
        let ld = self.ld;
        let mut badness = 0.0;
        // upstream asks the geometry again each time, with the arguments
        // `normal` was computed from
        let n = ld.normal;
        let pp1 = self.point(x);
        for j in 0..ld.locelements.len() {
            let e1: Vec3 = ld.loc_pnts2[j] - pp1;
            let e2: Vec3 = ld.loc_pnts3[j] - pp1;
            self.update_h(j);
            let loch = ld.loch.get();
            if determinant(&e1, &e2, &n) > 1e-8 * loch * loch {
                badness += calc_triangle_badness(&pp1, &ld.loc_pnts2[j], &ld.loc_pnts3[j], ld.locmetricweight, loch);
            } else {
                badness += 1e8;
            }
        }
        badness
    }

    fn func_grad(&self, x: &[f64], g: &mut [f64]) -> f64 {
        let ld = self.ld;
        let mut vgrad = Vec3::splat(0.0);
        let mut badness = 0.0;
        let pp1 = self.point(x);
        for j in 0..ld.locelements.len() {
            let e1: Vec3 = ld.loc_pnts2[j] - pp1;
            let e2: Vec3 = ld.loc_pnts3[j] - pp1;
            self.update_h(j);
            let loch = ld.loch.get();
            if determinant(&e1, &e2, &ld.normal) > 1e-8 * loch * loch {
                let mut hgrad = Vec3::splat(0.0);
                badness += calc_triangle_badness_grad(
                    &pp1,
                    &ld.loc_pnts2[j],
                    &ld.loc_pnts3[j],
                    &mut hgrad,
                    ld.locmetricweight,
                    loch,
                );
                vgrad += hgrad;
            } else {
                badness += 1e8;
            }
        }
        g[0] = ld.t1 * vgrad;
        g[1] = ld.t2 * vgrad;
        badness
    }

    fn func_deriv(&self, x: &[f64], dir: &[f64], deriv: &mut f64) -> f64 {
        let ld = self.ld;
        *deriv = 0.0;
        let mut badness = 0.0;
        let pp1 = self.point(x);
        let dir3d = dir[0] * ld.t1 + dir[1] * ld.t2;
        for j in 0..ld.locelements.len() {
            let e1: Vec3 = ld.loc_pnts2[j] - pp1;
            let e2: Vec3 = ld.loc_pnts3[j] - pp1;
            self.update_h(j);
            let loch = ld.loch.get();
            if determinant(&e1, &e2, &ld.normal) > 1e-8 * loch * loch {
                let mut hgrad = Vec3::splat(0.0);
                badness += calc_triangle_badness_grad(
                    &pp1,
                    &ld.loc_pnts2[j],
                    &ld.loc_pnts3[j],
                    &mut hgrad,
                    ld.locmetricweight,
                    loch,
                );
                *deriv += dir3d * hgrad;
            } else {
                badness += 1e8;
            }
        }
        badness
    }
}

/// The summed Jacobian badness of the patch in the tangent plane, as a
/// function of the point's tangential coordinates
/// (`Opti2SurfaceMinFunctionJacobian`), for mixed meshes.
struct SurfaceMinFunctionJacobian<'a> {
    mesh: &'a netgen_mesh::Mesh,
    ld: &'a LocalData,
}

impl SurfaceMinFunctionJacobian<'_> {
    /// The tangential coordinates of element `j`'s corners, the moved point
    /// at `x`, and its local number.
    fn local(&self, j: usize, x: &[f64]) -> (Vec<[f64; 2]>, usize) {
        let ld = self.ld;
        let lpi = ld.locrots[j];
        let bel = &self.mesh.surface_elements()[sidx(ld.locelements[j])];
        let gpi = bel[lpi - 1];
        let pts = bel
            .pnums()
            .iter()
            .map(|&q| {
                if q == gpi {
                    [x[0], x[1]]
                } else {
                    let d: Vec3 = *self.mesh.points()[pidx(q)].point() - *ld.sp1.point();
                    [ld.t1 * d, ld.t2 * d]
                }
            })
            .collect();
        (pts, lpi)
    }
}

impl MinFunction for SurfaceMinFunctionJacobian<'_> {
    fn func(&self, x: &[f64]) -> f64 {
        let mut g = [0.0; 2];
        self.func_grad(x, &mut g)
    }

    fn func_grad(&self, x: &[f64], grad: &mut [f64]) -> f64 {
        let mut badness = 0.0;
        grad.fill(0.0);
        for j in 0..self.ld.locelements.len() {
            let (pts, lpi) = self.local(j, x);
            for (k, vdir) in [[1.0, 0.0], [0.0, 1.0]].into_iter().enumerate() {
                let (hbad, hderiv) = netgen_mesh::jacobian_badness_dir_deriv_2d(&pts, lpi, vdir);
                grad[k] += hderiv;
                if k == 0 {
                    badness += hbad;
                }
            }
        }
        badness
    }

    fn func_deriv(&self, x: &[f64], dir: &[f64], deriv: &mut f64) -> f64 {
        let mut badness = 0.0;
        *deriv = 0.0;
        for j in 0..self.ld.locelements.len() {
            let (pts, lpi) = self.local(j, x);
            let (hbad, hderiv) = netgen_mesh::jacobian_badness_dir_deriv_2d(&pts, lpi, [dir[0], dir[1]]);
            *deriv += hderiv;
            badness += hbad;
        }
        badness
    }
}

#[inline]
fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point")
}

#[inline]
fn sidx(si: SurfaceElementIndex) -> usize {
    si.idx().expect("invalid surface element")
}

/// `MeshOptimize2d::ImproveMesh`. With quads (in the face, or touching
/// surface points without a face) the smoothing is "mixed": the patch is
/// projected into the tangent plane, the point minimizes the summed
/// Jacobian badness of its elements, and the move is only checked for
/// landing on the surface.
pub(crate) fn improve_mesh_2d(opt: &mut MeshOptimize2d<'_>, mp: &MeshingParameters) {
    let faceindex = opt.faceindex;
    let geo = opt.geo;
    // on one face: the optimizer's reused tables, set and cleared at the
    // face's points and elements only
    let mut sc = std::mem::take(&mut opt.scratch);
    let mut face_points = Vec::new();
    let all_rows;
    let elementsonpoint: &Vec<Vec<SurfaceElementIndex>> = if faceindex.is_valid() {
        face_points = fill_point_rows(opt.mesh, faceindex, &mut sc.rows);
        &sc.rows
    } else {
        all_rows = point_to_surface_elements(opt.mesh, faceindex);
        &all_rows
    };
    let nse = opt.mesh.surface_elements().len();
    let np_all = opt.mesh.points().len();
    sc.cache.reserve(np_all);

    let mixed;
    let color_table: Vec<Vec<PointIndex>> = if faceindex.is_valid() {
        let seia = opt.mesh.surface_elements_of_face(faceindex);
        mixed = seia.iter().any(|&s| opt.mesh.surface_elements()[sidx(s)].np() != 3);
        let compress = &mut sc.mark;
        if compress.len() < opt.mesh.points().len() {
            compress.resize(opt.mesh.points().len(), 0);
        }
        let mut icompress: Vec<PointIndex> = Vec::new();
        for &s in &seia {
            for &pi in opt.mesh.surface_elements()[sidx(s)].pnums() {
                compress[pidx(pi)] = -1;
            }
        }
        for &s in &seia {
            for &pi in opt.mesh.surface_elements()[sidx(s)].pnums() {
                if compress[pidx(pi)] == -1 {
                    compress[pidx(pi)] = icompress.len() as i32;
                    icompress.push(pi);
                }
            }
        }
        for &pi in &icompress {
            compress[pidx(pi)] = 0;
        }
        // the face's elements numbered 0.. for the coloring: the same
        // conflicts, so the same colors, with a mask of the face's size
        let elocal = &mut sc.elocal;
        if elocal.len() < nse {
            elocal.resize(nse, 0);
        }
        for (k, &s) in seia.iter().enumerate() {
            elocal[sidx(s)] = k;
        }
        let elocal = &*elocal;
        let (colors, ncolors) = compute_coloring(icompress.len(), seia.len(), |i| {
            elementsonpoint[pidx(icompress[i])].iter().map(|&s| elocal[sidx(s)]).collect()
        });
        let mut table = vec![Vec::new(); ncolors];
        for (i, &c) in colors.iter().enumerate() {
            table[c as usize].push(icompress[i]);
        }
        table
    } else {
        mixed = opt.mesh.surface_elements().iter().any(|se| {
            se.np() != 3 && se.pnums().iter().any(|&pi| opt.mesh.points()[pidx(pi)].typ() == PointType::Surface)
        });
        let np = opt.mesh.points().len();
        let (colors, ncolors) = compute_coloring(np, nse, |i| elementsonpoint[i].iter().map(|&s| sidx(s)).collect());
        let mut table = vec![Vec::new(); ncolors];
        for (i, &c) in colors.iter().enumerate() {
            table[c as usize].push(PointIndex::from_usize(i));
        }
        table
    };

    for row in &color_table {
        let mut par = OptiParameters { maxit_linsearch: 8, maxit_bfgs: 5, ..OptiParameters::default() };
        let mut ld = LocalData {
            sp1: MeshPoint::new(Point3::default(), 1, PointType::Inner),
            gi1: PointGeomInfo::default(),
            normal: Vec3::splat(0.0),
            t1: Vec3::splat(0.0),
            t2: Vec3::splat(0.0),
            locelements: Vec::new(),
            locrots: Vec::new(),
            lochs: Vec::new(),
            loc_pnts2: Vec::new(),
            loc_pnts3: Vec::new(),
            locmetricweight: opt.metricweight,
            loch: Cell::new(mp.maxh),
            surfi: 0,
            uselocalh: mp.uselocalh,
        };
        for &pi in row {
            let mesh = &mut *opt.mesh;
            if mesh.points()[pidx(pi)].typ() != PointType::Surface {
                continue;
            }
            let row_els = &elementsonpoint[pidx(pi)];
            if row_els.is_empty() {
                continue;
            }
            ld.sp1 = mesh.points()[pidx(pi)];
            let hel = &mesh.surface_elements()[sidx(row_els[0])];
            let hpi = (0..hel.np()).find(|&j| hel[j] == pi).map_or(0, |j| j + 1);
            ld.gi1 = if hpi > 0 { hel.geominfo()[hpi - 1] } else { PointGeomInfo::default() };
            ld.locelements.clear();
            ld.locrots.clear();
            ld.lochs.clear();
            ld.loc_pnts2.clear();
            ld.loc_pnts3.clear();
            for &sei in row_els {
                let bel = &mesh.surface_elements()[sidx(sei)];
                ld.surfi = mesh.face_descriptor(bel.index()).expect("face descriptor").surfnr();
                ld.locelements.push(sei);
                let np = bel.np();
                let pt = |q: PointIndex| *mesh.points()[pidx(q)].point();
                for k in 1..=np {
                    if bel[k - 1] == pi {
                        ld.locrots.push(k);
                        ld.loc_pnts2.push(pt(bel[k % np]));
                        ld.loc_pnts3.push(pt(bel[(k + 1) % np]));
                        break;
                    }
                }
                if ld.uselocalh {
                    let pmid = center3(&pt(bel[0]), &pt(bel[1]), &pt(bel[2]));
                    let layer = mesh.points()[pidx(pi)].layer().max(0) as usize;
                    ld.lochs.push(sc.cache.h_in(mesh, sei, pmid, layer));
                }
            }
            ld.normal = sc.cache.normal(geo, ld.surfi, pi, ld.sp1.point(), &ld.gi1);
            ld.t1 = ld.normal.normal();
            ld.t2 = ld.normal.cross(&ld.t1);

            // mixed: save the patch and project it into the tangent plane
            let mut savepoints: Vec<(PointIndex, MeshPoint)> = Vec::new();
            if mixed {
                for &sei in &ld.locelements {
                    for &q in mesh.surface_elements()[sidx(sei)].pnums() {
                        savepoints.push((q, mesh.points()[pidx(q)]));
                    }
                }
                for j in 0..ld.locelements.len() {
                    let np = mesh.surface_elements()[sidx(ld.locelements[j])].np();
                    for k in 0..np {
                        let hhpi = mesh.surface_elements()[sidx(ld.locelements[j])][k];
                        let mp_ = mesh.points()[pidx(hhpi)];
                        let lam = ld.normal * (*mp_.point() - *ld.sp1.point());
                        let mut moved = MeshPoint::new(*mp_.point() - lam * ld.normal, mp_.layer(), mp_.typ());
                        moved.set_singularity(mp_.singularity());
                        mesh.points_mut()[pidx(hhpi)] = moved;
                    }
                }
            }

            let mut x = [0.0; 2];
            par.typx = 0.3 * ld.lochs[0];
            if mixed {
                let f = SurfaceMinFunctionJacobian { mesh: &*mesh, ld: &ld };
                bfgs(&mut x, &f, &par, 1e-6);
            } else {
                let f = SurfaceMinFunction { ld: &ld };
                bfgs(&mut x, &f, &par, 1e-6);
            }

            let origp = mesh.points()[pidx(pi)];
            let mut loci = 1;
            let mut fact = 1.0;
            let mut moveisok = false;
            let patch_badness = |ld: &LocalData, p: &Point3, n: &Vec3| -> f64 {
                let mut bad = 0.0;
                for j in 0..ld.locelements.len() {
                    if ld.uselocalh {
                        ld.loch.set(ld.lochs[j]);
                    }
                    let loch = ld.loch.get();
                    let e1: Vec3 = ld.loc_pnts2[j] - *p;
                    let e2: Vec3 = ld.loc_pnts3[j] - *p;
                    if determinant(&e1, &e2, n) <= 1e-8 * loch * loch {
                        return 1e10;
                    }
                    bad += calc_triangle_badness(p, &ld.loc_pnts2[j], &ld.loc_pnts3[j], ld.locmetricweight, loch);
                }
                bad
            };
            let origbad = if mixed { 0.0 } else { patch_badness(&ld, origp.point(), &ld.normal) };

            if mixed {
                // restore the other points, as saved before the projection
                let first: std::collections::HashMap<PointIndex, MeshPoint> =
                    savepoints.iter().rev().map(|&(q, p)| (q, p)).collect();
                for j in 0..ld.locelements.len() {
                    let np = mesh.surface_elements()[sidx(ld.locelements[j])].np();
                    for k in 0..np {
                        let hhpi = mesh.surface_elements()[sidx(ld.locelements[j])][k];
                        if hhpi != pi {
                            mesh.points_mut()[pidx(hhpi)] = first[&hhpi];
                        }
                    }
                }
            }

            let mut nbnormals: Vec<Vec3> = Vec::new();
            if opt.maxbend_cos > -2.0 && !mixed {
                for &sei in &ld.locelements {
                    let el = &mesh.surface_elements()[sidx(sei)];
                    for k in 0..el.np() {
                        if el[k] != pi {
                            let q = el[k];
                            let mut n =
                                sc.cache.normal(geo, ld.surfi, q, mesh.points()[pidx(q)].point(), &el.geominfo()[k]);
                            n.normalize();
                            nbnormals.push(n);
                        }
                    }
                }
            }
            let nold = ld.normal.normalized();

            while loci <= 5 && !moveisok {
                loci += 1;
                let hv = fact * (x[0] * ld.t1 + x[1] * ld.t2);
                let hnp = *origp.point() + hv;
                let mut newp = MeshPoint::new(hnp, origp.layer(), origp.typ());
                newp.set_singularity(origp.singularity());
                mesh.points_mut()[pidx(pi)] = newp;
                fact /= 2.0;
                let mut ngi = ld.gi1;
                let mut q = hnp;
                moveisok = geo.project_point_gi(ld.surfi, &mut q, &mut ngi);
                {
                    let mpt = &mut mesh.points_mut()[pidx(pi)];
                    let mut moved = MeshPoint::new(q, mpt.layer(), mpt.typ());
                    moved.set_singularity(mpt.singularity());
                    *mpt = moved;
                }
                // upstream computes this normal twice
                let mut nq = None;
                if moveisok && !mixed {
                    let n = sc.cache.normal(geo, ld.surfi, pi, &q, &ngi);
                    nq = Some(n);
                    moveisok = patch_badness(&ld, &q, &n) < origbad;
                }
                if moveisok && !nbnormals.is_empty() {
                    let nnew = nq.unwrap_or_else(|| sc.cache.normal(geo, ld.surfi, pi, &q, &ngi)).normalized();
                    for nq in &nbnormals {
                        let lim = if opt.maxbend_cos < nold * *nq { opt.maxbend_cos } else { nold * *nq };
                        if nnew * *nq < lim {
                            moveisok = false;
                            break;
                        }
                    }
                }
                if moveisok {
                    for j in 0..ld.locelements.len() {
                        let el = mesh.surface_element_mut(ld.locelements[j]).unwrap_or_else(|| unreachable!());
                        el.geominfo_mut()[ld.locrots[j] - 1] = ngi;
                    }
                } else {
                    mesh.points_mut()[pidx(pi)] = origp;
                }
            }
        }
    }
    clear_point_rows(&mut sc.rows, &face_points);
    opt.scratch = sc;
}
