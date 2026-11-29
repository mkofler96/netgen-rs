//! Replays `tests/data/gprim.golden`, recorded from the C++ netgen build by
//! `goldens/build.sh`, and requires **bit-identical** results.
//!
//! Each line is `<name> <inputs...> | <outputs...>`; doubles are hex IEEE-754
//! bits, integers decimal. Mismatches are collected per record kind and
//! reported together.

use std::collections::BTreeMap;

use netgen_gprim::adtree::{BoxTree, PointTree3};
use netgen_gprim::bbox::{BBox, BoxSphere};
use netgen_gprim::geom3d::*;
use netgen_gprim::geomtest3d::*;
use netgen_gprim::mat::{Inverse, Mat};
use netgen_gprim::point::*;
use netgen_gprim::transform::Transformation;

struct Tokens<'a> {
    it: std::str::SplitWhitespace<'a>,
}

impl<'a> Tokens<'a> {
    fn new(s: &'a str) -> Self {
        Self { it: s.split_whitespace() }
    }
    fn tok(&mut self) -> &'a str {
        self.it.next().expect("record ended early")
    }
    fn d(&mut self) -> f64 {
        f64::from_bits(u64::from_str_radix(self.tok(), 16).expect("bad hex double"))
    }
    fn i(&mut self) -> i64 {
        self.tok().parse().expect("bad integer")
    }
    fn n(&mut self) -> usize {
        usize::try_from(self.i()).expect("negative count")
    }
    fn p2(&mut self) -> Point2 {
        Point2::new(self.d(), self.d())
    }
    fn p3(&mut self) -> Point3 {
        Point3::new(self.d(), self.d(), self.d())
    }
    fn v2(&mut self) -> Vec2 {
        Vec2::new(self.d(), self.d())
    }
    fn v3(&mut self) -> Vec3 {
        Vec3::new(self.d(), self.d(), self.d())
    }
    fn m<const H: usize, const W: usize>(&mut self) -> Mat<H, W> {
        let mut m = Mat::splat(0.0);
        for a in 0..H {
            for b in 0..W {
                m[(a, b)] = self.d();
            }
        }
        m
    }
    fn done(&mut self) -> bool {
        self.it.next().is_none()
    }
}

/// Collects the actual outputs of one record, in the same layout as the C++
/// writer, to compare against the expected token list.
#[derive(Default)]
struct Out(Vec<String>);

impl Out {
    fn d(&mut self, x: f64) -> &mut Self {
        self.0.push(format!("{:016x}", x.to_bits()));
        self
    }
    fn i(&mut self, x: impl Into<i64>) -> &mut Self {
        self.0.push(x.into().to_string());
        self
    }
    fn b(&mut self, x: bool) -> &mut Self {
        self.i(i64::from(x))
    }
    fn p<const D: usize>(&mut self, x: &Point<D>) -> &mut Self {
        for k in 0..D {
            self.d(x[k]);
        }
        self
    }
    fn v<const D: usize>(&mut self, x: &Vector<D>) -> &mut Self {
        for k in 0..D {
            self.d(x[k]);
        }
        self
    }
    fn m<const H: usize, const W: usize>(&mut self, x: &Mat<H, W>) -> &mut Self {
        for a in 0..H {
            for b in 0..W {
                self.d(x[(a, b)]);
            }
        }
        self
    }
}

fn run(name: &str, t: &mut Tokens<'_>, o: &mut Out) {
    match name {
        "vec3" => {
            let (a, b) = (t.v3(), t.v3());
            o.d(a.length()).v(&a.normalized()).v(&a.cross(&b)).v(&a.normal()).d(a * b).d(determinant(
                &a,
                &b,
                &a.cross(&b),
            ));
        }
        "ccw" => {
            let (p1, p2, p3, eps) = (t.p2(), t.p2(), t.p2(), t.d());
            o.b(cw(&p1, &p2, &p3)).b(ccw(&p1, &p2, &p3)).b(ccw_eps(&p1, &p2, &p3, eps));
        }
        "center" => {
            let (a, b, c, e) = (t.p3(), t.p3(), t.p3(), t.p3());
            o.p(&center2(&a, &b)).p(&center3(&a, &b, &c)).p(&center4(&a, &b, &c, &e)).d(dist(&a, &b)).d(dist2(&a, &b));
        }
        "mat3" => {
            let (m, b, x) = (t.m::<3, 3>(), t.m::<3, 3>(), t.v3());
            o.d(m.det()).m(&m.inverse()).m(&(m * b)).v(&(m * x)).m(&m.transpose());
        }
        "eig3" => {
            let m = t.m::<3, 3>();
            o.v(&m.eigenvalues());
        }
        "mat2" => {
            let m = t.m::<2, 2>();
            o.d(m.det()).m(&m.inverse());
        }
        "mat23" => {
            let (m, rhs) = (t.m::<2, 3>(), t.v2());
            o.m(&m.inverse()).m(&m.transpose().inverse()).v(&m.stable_solve(&rhs));
        }
        "bbox" => {
            let (a, b, c, nr) = (t.p3(), t.p3(), t.p3(), t.n());
            let mut bx = BBox::new(a, b);
            bx.add(&c);
            let bs = BoxSphere::new(bx);
            let sub = bs.sub_box(nr);
            let mut sc = bx;
            sc.scale(0.7);
            o.p(bx.pmin()).p(bx.pmax()).p(&bx.center()).d(bx.diam()).d(bs.diam()).d(bs.inner());
            o.p(sub.bbox().pmin()).p(sub.bbox().pmax()).p(sub.center()).d(sub.diam()).d(sub.inner());
            o.p(sc.pmin()).p(sc.pmax());
        }
        "angle" => {
            let (a, b) = (t.v3(), t.v3());
            o.d(angle(&a, &b)).v(&unit_normal(&a));
        }
        "solve3" => {
            let (c1, c2, c3, rhs) = (t.v3(), t.v3(), t.v3(), t.v3());
            match solve_linear_system(&c1, &c2, &c3, &rhs) {
                Some(sol) => o.i(0).v(&sol),
                None => o.i(1),
            };
        }
        "solve_ls" => {
            let (c1, c2, rhs) = (t.v3(), t.v3(), t.v2());
            let s1 = solve_linear_system_ls(&c1, &c2, &rhs);
            let s2 = solve_linear_system_ls2(&c1, &c2, &rhs);
            let s3 = pseudo_inverse(&c1, &c2);
            o.b(s1.is_none()).b(s2.is_none()).b(s3.is_none());
            if let Some(s) = s1 {
                o.v(&s);
            }
            if let Some((s, x, y)) = s2 {
                o.v(&s).d(x).d(y);
            }
            if let Some((i1, i2)) = s3 {
                o.v(&i1).v(&i2);
            }
        }
        "quadfunc" => {
            let (p, v, q) = (t.p3(), t.v3(), t.p3());
            o.d(QuadraticFunction3d::new(&p, &v).eval(&q));
        }
        "reftrafo" => {
            let (p1, p2, p3, h, q) = (t.p3(), t.p3(), t.p3(), t.d(), t.p3());
            let tr = ReferenceTransform::new(&p1, &p2, &p3, h);
            o.p(&tr.to_plain(&q)).p(&tr.from_plain(&q));
        }
        "angle2" => {
            let (a, b) = (t.v2(), t.v2());
            o.d(fast_atan2(a[0], a[1]))
                .d(angle2(&a))
                .d(fast_angle2(&a))
                .d(angle2_between(&a, &b))
                .d(fast_angle2_between(&a, &b));
        }
        "tri_line" => {
            let (t0, t1, t2, l0, l1) = (t.p3(), t.p3(), t.p3(), t.p3(), t.p3());
            o.b(intersect_triangle_line([&t0, &t1, &t2], [&l0, &l1]));
        }
        "tet_tri" => {
            let tp = [t.p3(), t.p3(), t.p3(), t.p3()];
            let rp = [t.p3(), t.p3(), t.p3()];
            let tetpi = [t.i(), t.i(), t.i(), t.i()];
            let tripi = [t.i(), t.i(), t.i()];
            let tet = [&tp[0], &tp[1], &tp[2], &tp[3]];
            let tri = [&rp[0], &rp[1], &rp[2]];
            o.b(intersect_tet_triangle::<i64>(tet, tri, None)).b(intersect_tet_triangle(
                tet,
                tri,
                Some((&tetpi, &tripi)),
            ));
        }
        "tri_tri" => {
            let a = [t.p3(), t.p3(), t.p3()];
            let b = [t.p3(), t.p3(), t.p3()];
            o.b(intersect_triangle_triangle([&a[0], &a[1], &a[2]], [&b[0], &b[1], &b[2]]));
        }
        "localcoords" => {
            let (e1, e2, v) = (t.v3(), t.v3(), t.v3());
            let (l1, l2) = local_coordinates(&e1, &e2, &v);
            o.d(l1).d(l2);
        }
        "centers" => {
            let p = [t.p3(), t.p3(), t.p3(), t.p3()];
            let cs = calc_sphere_center([&p[0], &p[1], &p[2], &p[3]]);
            let ct = calc_triangle_center([&p[0], &p[1], &p[2]]);
            o.b(cs.is_none()).b(ct.is_none());
            if let Some(c) = cs {
                o.p(&c);
            }
            if let Some(c) = ct {
                o.p(&c);
            }
        }
        "cylinder" => {
            let (p1, p2, p3, p4) = (t.p3(), t.p3(), t.p3(), t.p3());
            let (n1, n2, h1, h2) = (t.v3(), t.v3(), t.d(), t.d());
            o.d(compute_cylinder_radius(&p1, &p2, &p3, &p4)).d(compute_cylinder_radius_normals(&n1, &n2, h1, h2));
        }
        "mindist" => {
            let (a, b, c, p, d) = (t.p3(), t.p3(), t.p3(), t.p3(), t.p3());
            let (a2, b2, c2, p2) = (t.p2(), t.p2(), t.p2(), t.p2());
            let (dll, l1, l2) = min_dist_ll2(&a, &b, &c, &d);
            o.d(min_dist_lp2(&a, &b, &p)).d(min_dist_tp2(&a, &b, &c, &p)).d(dll).d(l1).d(l2);
            o.d(min_dist_lp2_2d(&a2, &b2, &p2)).d(min_dist_tp2_2d(&a2, &b2, &c2, &p2));
        }
        "trafo" => {
            let (c, q, axes, al, be, ga) = (t.p3(), t.p3(), t.v3(), t.d(), t.d(), t.d());
            let pp = [t.p3(), t.p3(), t.p3(), t.p3()];
            let v = t.v3();
            let te = Transformation::<3>::euler_rotation(&c, al, be, ga);
            let ta = Transformation::<3>::axis_angle_rotation(&c, &axes, al);
            let tt = Transformation::<3>::from_tet([&pp[0], &pp[1], &pp[2], &pp[3]]);
            o.p(&te.apply(&q)).p(&ta.apply(&q)).p(&ta.inverse().apply(&q)).p(&tt.apply(&q)).v(&ta.apply_vec(&v));
        }
        "ptree3" => {
            let mut tree = PointTree3::new(&Point3::splat(-1.0), &Point3::splat(1.0));
            for i in 0..t.n() {
                tree.insert(&t.p3(), i as i64);
            }
            for _ in 0..t.n() {
                tree.delete_element(t.i());
            }
            for _ in 0..t.n() {
                let p = t.p3();
                tree.insert(&p, t.i());
            }
            let nq = t.n();
            let qs: Vec<(Point3, Point3)> = (0..nq).map(|_| (t.p3(), t.p3())).collect();
            for (a, b) in &qs {
                let pis = tree.get_intersecting(a, b);
                o.i(pis.len() as i64);
                for x in pis {
                    o.i(x);
                }
            }
        }
        "boxtree3" => {
            let mut tree = BoxTree::<3, i64>::new(&Point3::splat(-1.0), &Point3::splat(1.0));
            for i in 0..t.n() {
                let (a, b) = (t.p3(), t.p3());
                tree.insert(&a, &b, i as i64);
            }
            for _ in 0..t.n() {
                tree.delete_element(t.i());
            }
            let nq = t.n();
            let qs: Vec<(Point3, Point3)> = (0..nq).map(|_| (t.p3(), t.p3())).collect();
            o.i(tree.n_leaves() as i64).i(tree.n_nodes() as i64);
            for (a, b) in &qs {
                let pis = tree.get_intersecting(a, b);
                o.i(pis.len() as i64);
                for x in pis {
                    o.i(x);
                }
            }
        }
        other => panic!("unknown golden record kind {other:?}"),
    }
}

#[test]
fn gprim_matches_cpp_bit_for_bit() {
    let data = include_str!("data/gprim.golden");
    let mut checked: BTreeMap<&str, usize> = BTreeMap::new();
    let mut failures: BTreeMap<&str, Vec<String>> = BTreeMap::new();

    for (lineno, line) in data.lines().enumerate() {
        let (inputs, expected) = line.split_once(" | ").or_else(|| line.split_once(" |")).expect("record without '|'");
        let mut t = Tokens::new(inputs);
        let name = t.tok();
        let mut o = Out::default();
        run(name, &mut t, &mut o);
        assert!(t.done(), "line {}: {name}: unread inputs", lineno + 1);

        *checked.entry(name).or_default() += 1;
        let want: Vec<&str> = expected.split_whitespace().collect();
        if o.0 != want {
            let at = o.0.iter().zip(&want).position(|(a, b)| a != b).unwrap_or(o.0.len().min(want.len()));
            let show = |v: Option<&str>| match v {
                Some(s) if s.len() == 16 => {
                    format!("{s} ({})", f64::from_bits(u64::from_str_radix(s, 16).unwrap_or(0)))
                }
                Some(s) => s.to_string(),
                None => "<missing>".into(),
            };
            failures.entry(name).or_default().push(format!(
                "line {}: output #{at}: got {}, want {}",
                lineno + 1,
                show(o.0.get(at).map(String::as_str)),
                show(want.get(at).copied())
            ));
        }
    }

    let total: usize = checked.values().sum();
    if !failures.is_empty() {
        let mut msg = String::new();
        for (name, f) in &failures {
            msg += &format!("\n{name}: {} of {} records differ, e.g.\n", f.len(), checked[name]);
            for line in f.iter().take(3) {
                msg += &format!("    {line}\n");
            }
        }
        panic!("{} of {total} golden records differ from C++:{msg}", failures.values().map(Vec::len).sum::<usize>());
    }
    eprintln!("{total} golden records bit-identical across {} kinds", checked.len());
}
