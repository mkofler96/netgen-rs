//! Volume mesh smoothing (`Mesh::ImproveMesh` and its point function in
//! `smoothing3.cpp`, `CalcTetBadnessGrad` from `meshtool.cpp`, ngcore's
//! `ComputeColoring`).
//!
//! Inner points are moved one at a time to minimize the summed badness of
//! their tets (BFGS). Points are processed colour by colour: points of one
//! colour share no tet, so upstream moves them in parallel, and the port's
//! sequential order within a colour gives the same result.

use netgen_gprim::math::cbrt;
use netgen_gprim::point::determinant;
use netgen_gprim::{Point3, Vec3};
use netgen_mesh::{Element2d, ElementIndex, Mesh, MeshPoint, PointIndex, PointType};

use crate::findip::find_inner_point;
use crate::improve3::OptimizeGoal;
use crate::meshtool::calc_tet_badness;
use crate::opti::{bfgs, MinFunction, OptiParameters};
use crate::params::MeshingParameters;
use netgen_gprim::math::libm;

/// Badness of a tet and its gradient with respect to vertex `pi` (1..4)
/// (`CalcTetBadnessGrad`).
pub fn calc_tet_badness_grad(
    p1: &Point3,
    p2: &Point3,
    p3: &Point3,
    p4: &Point3,
    h: f64,
    pi: usize,
    grad: &mut Vec3,
    mp: &MeshingParameters,
) -> f64 {
    let (mut pp1, mut pp2, mut pp3, mut pp4) = (p1, p2, p3, p4);
    match pi {
        2 => {
            std::mem::swap(&mut pp1, &mut pp2);
            std::mem::swap(&mut pp3, &mut pp4);
        }
        3 => {
            std::mem::swap(&mut pp1, &mut pp3);
            std::mem::swap(&mut pp2, &mut pp4);
        }
        4 => {
            std::mem::swap(&mut pp1, &mut pp4);
            std::mem::swap(&mut pp3, &mut pp2);
        }
        _ => {}
    }
    let v1: Vec3 = *pp2 - *pp1;
    let v2: Vec3 = *pp3 - *pp1;
    let v3: Vec3 = *pp4 - *pp1;
    let v4: Vec3 = *pp3 - *pp2;
    let v5: Vec3 = *pp4 - *pp2;
    let v6: Vec3 = *pp4 - *pp3;

    let vol = determinant(&v1, &v2, &v3) * (-0.166666666666666);
    let mut gradvol = v5.cross(&v4);
    gradvol *= -1.0 / 6.0;

    let ll1 = v1.length2();
    let ll2 = v2.length2();
    let ll3 = v3.length2();
    let ll4 = v4.length2();
    let ll5 = v5.length2();
    let ll6 = v6.length2();
    let ll = ll1 + ll2 + ll3 + ll4 + ll5 + ll6;
    let l = ll.sqrt();
    let lll = l * ll;

    if vol <= 1e-24 * lll {
        *grad = Vec3::splat(0.0);
        return 1e24;
    }

    let mut gradll1: Vec3 = *pp1 - *pp2;
    let mut gradll2: Vec3 = *pp1 - *pp3;
    let mut gradll3: Vec3 = *pp1 - *pp4;
    gradll1 *= 2.0;
    gradll2 *= 2.0;
    gradll3 *= 2.0;
    let mut gradll = gradll1;
    gradll += gradll2;
    gradll += gradll3;

    let mut err = 0.0080187537 * lll / vol;
    gradll *= 0.0080187537 * 1.5 * l / vol;
    let mut graderr = gradll;
    gradvol *= -0.0080187537 * lll / (vol * vol);
    graderr += gradvol;

    if h > 0.0 {
        err += ll / (h * h) + h * h * (1.0 / ll1 + 1.0 / ll2 + 1.0 / ll3 + 1.0 / ll4 + 1.0 / ll5 + 1.0 / ll6) - 12.0;
        graderr += (1.0 / (h * h) - h * h / (ll1 * ll1)) * gradll1;
        graderr += (1.0 / (h * h) - h * h / (ll2 * ll2)) * gradll2;
        graderr += (1.0 / (h * h) - h * h / (ll3 * ll3)) * gradll3;
    }

    let mut teterrpow = mp.opterrpow;
    if teterrpow < 1.0 {
        teterrpow = 1.0;
    }
    if teterrpow == 1.0 {
        *grad = graderr;
        err
    } else if teterrpow == 2.0 {
        *grad = (2.0 * err) * graderr;
        err * err
    } else {
        let errpow = libm::pow(err, teterrpow);
        *grad = (teterrpow * errpow / err) * graderr;
        errpow
    }
}

/// Greedy colouring of `n` items so that items sharing a dof get different
/// colours, 32 colours per sweep (ngcore's `ComputeColoring`). Returns the
/// colours and their number.
pub fn compute_coloring(n: usize, ndofs: usize, dofs: impl Fn(usize) -> Vec<usize>) -> (Vec<i32>, usize) {
    let mut colors = vec![-1; n];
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
            let d = dofs(i);
            let mut check = 0u32;
            for &dof in &d {
                check |= mask[dof];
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
                for &dof in &d {
                    mask[dof] |= checkbit;
                }
            }
        }
        current_color += 32;
    }
    (colors, maxcolor as usize + 1)
}

/// The badness of the tets around one point, as a function of its position
/// (`PointFunction`).
struct PointFunction<'a> {
    mesh: &'a Mesh,
    elementsonpoint: &'a [Vec<ElementIndex>],
    mp: &'a MeshingParameters,
    actpind: PointIndex,
    h: f64,
    /// The tets around the point, in `elementsonpoint` order: their points,
    /// and which of them are the point itself. Gathered once, since only the
    /// point moves while it is optimized.
    star: Vec<([Point3; 4], [bool; 4])>,
}

impl<'a> PointFunction<'a> {
    fn new(
        mesh: &'a Mesh,
        elementsonpoint: &'a [Vec<ElementIndex>],
        mp: &'a MeshingParameters,
        actpind: PointIndex,
        h: f64,
    ) -> Self {
        let star = elementsonpoint[actpind.idx().expect("invalid point")]
            .iter()
            .map(|&ei| {
                let el = &mesh.volume_elements()[ei.idx().expect("invalid element")];
                let pts = std::array::from_fn(|k| *mesh.points()[el[k].idx().expect("invalid point")].point());
                (pts, std::array::from_fn(|k| el[k] == actpind))
            })
            .collect();
        Self { mesh, elementsonpoint, mp, actpind, h, star }
    }

    fn el_points(pts: &[Point3; 4], mine: &[bool; 4], pp: &Point3) -> [Point3; 4] {
        std::array::from_fn(|k| if mine[k] { *pp } else { pts[k] })
    }

    fn value(&self, pp: &Point3) -> f64 {
        let mut badness = 0.0;
        for (pts, mine) in &self.star {
            let p = Self::el_points(pts, mine, pp);
            badness += calc_tet_badness(&p[0], &p[1], &p[2], &p[3], -1.0, self.mp);
        }
        badness
    }

    fn value_grad(&self, pp: &Point3, grad: &mut Vec3) -> f64 {
        let mut f = 0.0;
        let mut vgrad = Vec3::splat(0.0);
        for (pts, mine) in &self.star {
            let p = Self::el_points(pts, mine, pp);
            for k in 0..4 {
                if mine[k] {
                    let mut vgradi = Vec3::splat(0.0);
                    f += calc_tet_badness_grad(&p[0], &p[1], &p[2], &p[3], -1.0, k + 1, &mut vgradi, self.mp);
                    vgrad += vgradi;
                }
            }
        }
        *grad = vgrad;
        f
    }

    /// The faces opposite the point, inward, for `FindInnerPoint`
    /// (`MovePointToInner`).
    fn inner_point(&self) -> (bool, Point3) {
        let mut faces: Vec<[Point3; 3]> = Vec::new();
        for &ei in &self.elementsonpoint[self.actpind.idx().expect("invalid point")] {
            let el = &self.mesh.volume_elements()[ei.idx().expect("invalid element")];
            for k in 1..=4 {
                if el[k - 1] == self.actpind {
                    let mut face = Element2d::default();
                    el.get_face(k, &mut face);
                    let pt = |pi: PointIndex| *self.mesh.points()[pi.idx().expect("invalid point")].point();
                    faces.push([pt(face[0]), pt(face[2]), pt(face[1])]);
                }
            }
        }
        find_inner_point(&faces)
    }
}

/// [`PointFunction`] in offset coordinates around the start point
/// (`Opti3FreeMinFunction`).
struct Opti3FreeMinFunction<'a, 'b> {
    pf: &'b PointFunction<'a>,
    sp1: Point3,
}

impl MinFunction for Opti3FreeMinFunction<'_, '_> {
    fn func(&self, x: &[f64]) -> f64 {
        let pp = Point3::new(self.sp1[0] + x[0], self.sp1[1] + x[1], self.sp1[2] + x[2]);
        self.pf.value(&pp)
    }
    fn func_grad(&self, x: &[f64], g: &mut [f64]) -> f64 {
        let pp = Point3::new(self.sp1[0] + x[0], self.sp1[1] + x[1], self.sp1[2] + x[2]);
        let mut vgrad = Vec3::splat(0.0);
        let val = self.pf.value_grad(&pp, &mut vgrad);
        for j in 0..3 {
            g[j] = vgrad[j];
        }
        val
    }
    fn func_deriv(&self, x: &[f64], dir: &[f64], deriv: &mut f64) -> f64 {
        let pp = Point3::new(self.sp1[0] + x[0], self.sp1[1] + x[1], self.sp1[2] + x[2]);
        let vdir = Vec3::new(dir[0], dir[1], dir[2]);
        let mut vgrad = Vec3::splat(0.0);
        let f = self.pf.value_grad(&pp, &mut vgrad);
        *deriv = vdir * vgrad;
        f
    }
    fn grad_stopping(&self, x: &[f64]) -> f64 {
        let f = self.func(x);
        1e-3 * f / self.pf.h
    }
}

/// Smooths the inner points of the tet mesh (`Mesh::ImproveMesh`): each
/// inner point not adjacent to a non-tet moves to minimize the summed badness
/// of its tets, starting from an inner point of its star if its current
/// position makes a tet inverted.
pub fn improve_mesh(mesh: &mut Mesh, mp: &MeshingParameters, _goal: OptimizeGoal) {
    mesh.build_boundary_edges(false);
    let np = mesh.points().len();
    let ne = mesh.volume_elements().len();

    // points of non-tets are not moved
    let mut non_tet_points = vec![false; np];
    for el in mesh.volume_elements() {
        if el.np() != 4 {
            for &pi in el.pnums() {
                non_tet_points[pi.idx().expect("invalid point")] = true;
            }
        }
    }
    let mut elementsonpoint: Vec<Vec<ElementIndex>> = vec![Vec::new(); np];
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        let dom = mp.only3d_domain_nr;
        if el.np() != 4 || (dom != 0 && dom != el.index().nr1()) {
            continue;
        }
        for &pi in el.pnums() {
            if !non_tet_points[pi.idx().expect("invalid point")] {
                elementsonpoint[pi.idx().expect("invalid point")].push(ElementIndex::from_usize(ei));
            }
        }
    }
    for row in &mut elementsonpoint {
        row.sort();
    }

    let (colors, ncolors) = compute_coloring(np, ne, |i| {
        elementsonpoint[i].iter().map(|ei| ei.idx().unwrap_or_else(|| unreachable!())).collect()
    });
    let mut color_table: Vec<Vec<PointIndex>> = vec![Vec::new(); ncolors];
    for (i, &c) in colors.iter().enumerate() {
        color_table[c as usize].push(PointIndex::from_usize(i));
    }

    let pointh: Vec<f64> = if mesh.has_local_h(1) {
        mesh.points().iter().map(|p| mesh.get_h(*p.point(), p.layer().max(0) as usize)).collect()
    } else {
        let mut ph = vec![0.0; np];
        for el in mesh.volume_elements() {
            let h = cbrt(el.volume(mesh.points()));
            for &pi in el.pnums() {
                let k = pi.idx().expect("invalid point");
                if h > ph[k] {
                    ph[k] = h;
                }
            }
        }
        ph
    };

    let par = OptiParameters { maxit_linsearch: 20, maxit_bfgs: 20, ..OptiParameters::default() };
    // Points of one color share no tet: each one's optimization reads only
    // the other points of its tets, so they can run at once and give the
    // sequential result. Upstream's point function stores every trial
    // position as `points[pi] = Point<3>(...)`, through MeshPoint's
    // converting constructor: the point ends up in layer 1, not singular.
    for row in &color_table {
        let moved = for_each_parallel(row, |&pi| {
            let k = pi.idx().expect("invalid point");
            if mesh.points()[k].typ() != PointType::Inner {
                return None;
            }
            Some((k, smooth_point(mesh, &elementsonpoint, mp, pi, pointh[k], &par)))
        });
        for (k, p) in moved.into_iter().flatten() {
            mesh.points_mut()[k] = MeshPoint::new(p, 1, PointType::Inner);
        }
    }
}

/// The optimized position of inner point `pi` with mesh size `lh`
/// (one step of `ImproveMesh`): BFGS on the badness of its tets, from an
/// inner point of its star if the start is invalid. Reads only the other
/// points of its tets.
fn smooth_point(
    mesh: &Mesh,
    elementsonpoint: &[Vec<ElementIndex>],
    mp: &MeshingParameters,
    pi: PointIndex,
    lh: f64,
    par: &OptiParameters,
) -> Point3 {
    let par = OptiParameters { typx: lh, ..*par };
    let start = *mesh.points()[pi.idx().expect("invalid point")].point();
    let pf = PointFunction::new(mesh, elementsonpoint, mp, pi, lh);
    let (pok, sp1) = {
        let freeminf = Opti3FreeMinFunction { pf: &pf, sp1: start };
        if freeminf.func(&[0.0; 3]) < 1e10 {
            (true, start)
        } else {
            let (hi, hp) = pf.inner_point();
            (hi, if hi { hp } else { start })
        }
    };
    if !pok {
        return sp1;
    }
    let mut x = [0.0; 3];
    let freeminf = Opti3FreeMinFunction { pf: &pf, sp1 };
    bfgs(&mut x, &freeminf, &par, 1e-8);
    Point3::new(sp1[0] + x[0], sp1[1] + x[1], sp1[2] + x[2])
}

/// `f` over `items`, results in order: on scoped threads where there are
/// any (not on wasm32), else in turn. `f` must not depend on the order.
fn for_each_parallel<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        let threads = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
        if threads > 1 && items.len() >= 64 {
            let chunk = items.len().div_ceil(threads);
            return std::thread::scope(|scope| {
                let f = &f;
                let handles: Vec<_> =
                    items.chunks(chunk).map(|c| scope.spawn(move || c.iter().map(f).collect::<Vec<R>>())).collect();
                handles.into_iter().flat_map(|h| h.join().expect("smoothing thread panicked")).collect()
            });
        }
    }
    items.iter().map(f).collect()
}

/// The summed badness of the tets spanned by a point and a group of faces
/// (`PointFunction1`), with numeric derivatives of step `1e-6 h`.
pub(crate) struct PointFunction1<'a> {
    pub(crate) points: &'a [MeshPoint],
    pub(crate) faces: &'a [[PointIndex; 3]],
    pub(crate) mp: &'a MeshingParameters,
    pub(crate) h: f64,
}

impl PointFunction1<'_> {
    fn pt(&self, pi: PointIndex) -> &Point3 {
        self.points[pi.idx().expect("invalid point")].point()
    }
}

impl MinFunction for PointFunction1<'_> {
    fn func(&self, vp: &[f64]) -> f64 {
        let pp = Point3::new(vp[0], vp[1], vp[2]);
        let mut badness = 0.0;
        for el in self.faces {
            badness += calc_tet_badness(self.pt(el[0]), self.pt(el[2]), self.pt(el[1]), &pp, 0.0, self.mp);
        }
        badness
    }

    fn func_deriv(&self, x: &[f64], dir: &[f64], deriv: &mut f64) -> f64 {
        let eps = 1e-6;
        let mut sum = 0.0;
        for d in dir {
            sum += d * d;
        }
        let dirlen = f64::sqrt(sum);
        if dirlen < 1e-14 {
            *deriv = 0.0;
            return self.func(x);
        }
        let s = eps * self.h / dirlen;
        let hx: [f64; 3] = std::array::from_fn(|i| 1.0 * x[i] + s * dir[i]);
        let fr = self.func(&hx);
        let s = -eps * self.h / dirlen;
        let hx: [f64; 3] = std::array::from_fn(|i| 1.0 * x[i] + s * dir[i]);
        let fl = self.func(&hx);
        *deriv = (fr - fl) / (2.0 * eps * self.h) * dirlen;
        self.func(x)
    }

    fn func_grad(&self, x: &[f64], g: &mut [f64]) -> f64 {
        let eps = 1e-6;
        let mut hx = [x[0], x[1], x[2]];
        for i in 0..3 {
            hx[i] = x[i] + eps * self.h;
            let fr = self.func(&hx);
            hx[i] = x[i] - eps * self.h;
            let fl = self.func(&hx);
            hx[i] = x[i];
            g[i] = (fr - fl) / (2.0 * eps * self.h);
        }
        self.func(x)
    }

    fn grad_stopping(&self, x: &[f64]) -> f64 {
        let f = self.func(x);
        1e-8 * f * f
    }
}

/// The summed Jacobian badness of the elements at one point, as a function
/// of its offset (`JacobianPointFunction`, without its plane constraint).
///
/// Like upstream, an evaluation writes the moved point into the point
/// array and then writes back the start point, both through `MeshPoint`'s
/// converting constructor: the point ends up in layer 1, not singular.
struct JacobianPointFunction<'a> {
    points: std::cell::RefCell<Vec<MeshPoint>>,
    elements: &'a [netgen_mesh::Element],
    elementsonpoint: &'a [Vec<ElementIndex>],
    actpind: usize,
}

impl JacobianPointFunction<'_> {
    /// Runs `f` with the point moved by `x`, then puts it back.
    fn with_moved<R>(&self, x: &[f64], f: impl FnOnce(&[MeshPoint]) -> R) -> R {
        let k = self.actpind;
        let hp = *self.points.borrow()[k].point();
        self.points.borrow_mut()[k] = MeshPoint::new(hp + Vec3::new(x[0], x[1], x[2]), 1, PointType::Inner);
        let r = f(&self.points.borrow());
        self.points.borrow_mut()[k] = MeshPoint::new(hp, 1, PointType::Inner);
        r
    }

    /// The elements at the point with the point's local number in each
    /// (the last one, as upstream searches).
    fn local_elements(&self) -> impl Iterator<Item = (&netgen_mesh::Element, usize)> {
        self.elementsonpoint[self.actpind].iter().map(|ei| {
            let el = &self.elements[ei.idx().expect("invalid element")];
            let lpi = el.pnums().iter().rposition(|pi| pi.idx() == Some(self.actpind)).map_or(0, |k| k + 1);
            (el, lpi)
        })
    }
}

impl MinFunction for JacobianPointFunction<'_> {
    fn func(&self, x: &[f64]) -> f64 {
        self.with_moved(x, |points| {
            let mut badness = 0.0;
            for ei in &self.elementsonpoint[self.actpind] {
                badness += self.elements[ei.idx().expect("invalid element")].calc_jacobian_badness(points);
            }
            badness
        })
    }

    fn func_grad(&self, x: &[f64], g: &mut [f64]) -> f64 {
        self.with_moved(x, |points| {
            let mut badness = 0.0;
            g.fill(0.0);
            for (el, lpi) in self.local_elements() {
                let (bad, hderiv) = el.calc_jacobian_badness_gradient(points, lpi);
                badness += bad;
                for k in 0..3 {
                    g[k] += hderiv[k];
                }
            }
            badness
        })
    }

    fn func_deriv(&self, x: &[f64], dir: &[f64], deriv: &mut f64) -> f64 {
        self.with_moved(x, |points| {
            let mut badness = 0.0;
            *deriv = 0.0;
            let vdir = Vec3::new(dir[0], dir[1], dir[2]);
            for (el, lpi) in self.local_elements() {
                let (bad, hderiv) = el.calc_jacobian_badness_dir_deriv(points, lpi, &vdir);
                badness += bad;
                *deriv += hderiv;
            }
            badness
        })
    }
}

/// Smooths the mesh by the elements' Jacobian badness
/// (`Mesh::ImproveMeshJacobian`): every inner point in turn (with
/// [`OptimizeGoal::WorstCase`] only the points of elements with badness
/// above 1) moved by BFGS to minimize the summed badness of its elements.
///
/// Upstream's badness has integration points for tets only, so a point of
/// any other element has a NaN badness and stays where it is (`el not
/// ok`).
pub fn improve_mesh_jacobian(mesh: &mut Mesh, _mp: &MeshingParameters, goal: OptimizeGoal) {
    let np = mesh.points().len();

    let mut badnodes = vec![false; np];
    for el in mesh.volume_elements() {
        if el.calc_jacobian_badness(mesh.points()) > 1.0 {
            for pi in el.pnums() {
                badnodes[pi.idx().expect("invalid point")] = true;
            }
        }
    }

    let pointh: Vec<f64> = if mesh.has_local_h(1) {
        mesh.points().iter().map(|p| mesh.get_h(*p.point(), p.layer().max(0) as usize)).collect()
    } else {
        let mut ph = vec![0.0; np];
        for el in mesh.volume_elements() {
            let h = cbrt(el.volume(mesh.points()));
            for pi in &el.pnums()[..el.nv()] {
                let k = pi.idx().expect("invalid point");
                if h > ph[k] {
                    ph[k] = h;
                }
            }
        }
        ph
    };

    let mut elementsonpoint: Vec<Vec<ElementIndex>> = vec![Vec::new(); np];
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        for pi in el.pnums() {
            elementsonpoint[pi.idx().expect("invalid point")].push(ElementIndex::from_usize(ei));
        }
    }

    let par = OptiParameters { maxit_linsearch: 20, maxit_bfgs: 20, ..OptiParameters::default() };
    let points = mesh.points().to_vec();
    let elements = mesh.volume_elements().to_vec();
    let mut pf = JacobianPointFunction {
        points: std::cell::RefCell::new(points),
        elements: &elements,
        elementsonpoint: &elementsonpoint,
        actpind: 0,
    };
    for k in 0..np {
        if pf.points.borrow()[k].typ() != PointType::Inner {
            continue;
        }
        if goal == OptimizeGoal::WorstCase && !badnodes[k] {
            continue;
        }
        let par = OptiParameters { typx: pointh[k], ..par };
        pf.actpind = k;
        let mut x = [0.0; 3];
        if pf.func(&x) < 1e10 {
            bfgs(&mut x, &pf, &par, 1e-8);
            // `points[pi](i) += x(i)` on the point the evaluations left in
            // layer 1
            let mut points = pf.points.borrow_mut();
            let p = *points[k].point();
            points[k] = MeshPoint::new(Point3::new(p[0] + x[0], p[1] + x[1], p[2] + x[2]), 1, PointType::Inner);
        }
    }
    let points = pf.points.into_inner();
    mesh.points_mut().clone_from_slice(&points);
}

/// `MeshOptimize2d::ProjectBoundaryPoints`: `dest[i]` becomes `from[i]`
/// projected onto surface `surfaceindex[i]`, where that is not negative.
pub fn project_boundary_points(
    geo: &dyn crate::geometry::SurfaceGeometry,
    surfaceindex: &[i32],
    from: &[Point3],
    dest: &mut [Point3],
) {
    for i in 0..surfaceindex.len() {
        if surfaceindex[i] >= 0 {
            dest[i] = from[i];
            geo.project_point(surfaceindex[i], &mut dest[i]);
        }
    }
}

/// `MeshOptimize2d::ImproveVolumeMesh`: the surface points of face
/// `faceindex` (all faces for an invalid index) moved by BFGS to minimize
/// the Jacobian badness of their volume elements, projected back onto the
/// surface (halving the step up to five times). Upstream has no callers.
///
/// Like upstream, evaluating the badness turns a point into an inner point
/// in layer 1 (through `MeshPoint`'s converting constructor), and so does
/// restoring a point after a failed projection.
pub fn improve_volume_mesh(
    mesh: &mut Mesh,
    geo: &dyn crate::geometry::SurfaceGeometry,
    faceindex: netgen_mesh::index::FaceRegionIndex,
) {
    use netgen_mesh::index::{FaceRegionIndex, SurfaceElementIndex};
    if !faceindex.is_valid() {
        for fi in 0..mesh.nfd() {
            improve_volume_mesh(mesh, geo, FaceRegionIndex::from_usize(fi));
        }
        return;
    }
    let np = mesh.points().len();
    let seia = mesh.surface_elements_of_face(faceindex);
    let mut elementsonsurface: Vec<Vec<SurfaceElementIndex>> = vec![Vec::new(); np];
    for &sei in &seia {
        let el = &mesh.surface_elements()[sei.idx().expect("element")];
        for p in el.pnums() {
            elementsonsurface[p.idx().expect("valid point")].push(sei);
        }
    }
    let mut elementsonpoint: Vec<Vec<ElementIndex>> = vec![Vec::new(); np];
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        for pi in el.pnums() {
            elementsonpoint[pi.idx().expect("invalid point")].push(ElementIndex::from_usize(ei));
        }
    }
    let base = OptiParameters { maxit_linsearch: 8, maxit_bfgs: 5, ..OptiParameters::default() };
    let elements = mesh.volume_elements().to_vec();
    let mut pf = JacobianPointFunction {
        points: std::cell::RefCell::new(mesh.points().to_vec()),
        elements: &elements,
        elementsonpoint: &elementsonpoint,
        actpind: 0,
    };
    for k in 0..np {
        if pf.points.borrow()[k].typ() != PointType::Surface || elementsonsurface[k].is_empty() {
            continue;
        }
        let pi = PointIndex::from_usize(k);
        let first = mesh.surface_elements()[elementsonsurface[k][0].idx().expect("element")];
        if first.index() != faceindex {
            continue;
        }
        let hpi = first.pnums().iter().position(|&p| p == pi).unwrap_or(0);
        let gi1 = first.geominfo()[hpi];
        let mut locelements = Vec::new();
        let mut surfi = -1;
        for &sei in &elementsonsurface[k] {
            let bel = &mesh.surface_elements()[sei.idx().expect("element")];
            surfi = mesh.face_descriptor(bel.index()).expect("face descriptor").surfnr();
            if let Some(r) = bel.pnums().iter().position(|&p| p == pi) {
                locelements.push((sei, r));
            }
        }
        let lh = mesh.get_h(*pf.points.borrow()[k].point(), 1);
        let par = OptiParameters { typx: lh, ..base };
        pf.actpind = k;
        let mut x = [0.0; 3];
        if pf.func(&x) >= 1e10 {
            continue;
        }
        bfgs(&mut x, &pf, &par, 1e-8);
        let origp = *pf.points.borrow()[k].point();
        let mut fact = 1.0;
        for _ in 1..=5 {
            let moved = Point3::new(origp[0] + x[0] * fact, origp[1] + x[1] * fact, origp[2] + x[2] * fact);
            fact /= 2.;
            let mut ngi = gi1;
            let mut p = moved;
            let moveisok = geo.project_point_gi(surfi, &mut p, &mut ngi);
            if moveisok {
                pf.points.borrow_mut()[k].set_point(p);
                for &(sei, r) in &locelements {
                    mesh.surface_element_mut(sei).expect("element").geominfo_mut()[r] = ngi;
                }
                break;
            }
            pf.points.borrow_mut()[k] = MeshPoint::new(origp, 1, PointType::Inner);
        }
    }
    let points = pf.points.into_inner();
    mesh.points_mut().clone_from_slice(&points);
}
