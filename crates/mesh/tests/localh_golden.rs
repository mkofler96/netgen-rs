//! Replays `tests/data/localh.golden`, written by
//! `goldens/cpp/localh_golden.cpp`: mesh size trees built by operation
//! sequences, directly (`tree`) or through a [`Mesh`] (`mesh`). The whole box
//! list and all query results must be bit-identical.

use netgen_gprim::{BBox, Point3};
use netgen_mesh::{Element2d, FaceRegion, FaceRegionIndex, LocalH, Mesh, PointIndex, PointType, RestrictH, Segment};

struct Tokens<'a>(std::str::SplitWhitespace<'a>);

impl<'a> Tokens<'a> {
    fn tok(&mut self) -> &'a str {
        self.0.next().expect("record ended early")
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
    fn p(&mut self) -> Point3 {
        Point3::new(self.d(), self.d(), self.d())
    }
}

#[derive(Default)]
struct Out(Vec<String>);

impl Out {
    fn d(&mut self, x: f64) {
        self.0.push(format!("{:016x}", x.to_bits()));
    }
    fn f(&mut self, x: f32) {
        self.0.push(format!("{:08x}", x.to_bits()));
    }
    fn i(&mut self, x: impl Into<i64>) {
        self.0.push(x.into().to_string());
    }
    fn p(&mut self, p: &Point3) {
        for k in 0..3 {
            self.d(p[k]);
        }
    }
    fn points(&mut self, pts: &[Point3]) {
        self.i(pts.len() as i64);
        for p in pts {
            self.p(p);
        }
    }
    fn tree(&mut self, lh: &LocalH) {
        self.i(lh.n_boxes() as i64);
        self.i(i64::from(lh.root()));
        for (id, b) in lh.boxes().iter().enumerate() {
            let x = b.xmid();
            for v in [x[0], x[1], x[2], b.h2()] {
                self.f(v);
            }
            self.d(b.hopt());
            let fl = b.flags;
            self.i(i64::from(fl.cutboundary)
                | i64::from(fl.isinner) << 1
                | i64::from(fl.oldcell) << 2
                | i64::from(fl.pinner) << 3);
            match b.father() {
                Some(f) => {
                    let fb = lh.grading_box(f);
                    let me = (0..8).find(|&k| fb.child(k) == Some(id as u32));
                    self.i(i64::from(f));
                    self.i(me.map_or(-1, |k| k as i64));
                }
                None => {
                    self.i(-1);
                    self.i(-1);
                }
            }
        }
    }
}

fn inner(p: &Point3) -> bool {
    p[0] + 0.5 * p[1] < 0.1
}

fn tree_case(t: &mut Tokens) -> Out {
    let dim = t.n();
    let (pmin, pmax) = (t.p(), t.p());
    let grading = t.d();
    let mut lh = LocalH::new(pmin, pmax, grading, dim);
    for _ in 0..t.n() {
        match t.tok() {
            "S" => {
                let p = t.p();
                lh.set_h(p, t.d());
            }
            "C" => {
                let (a, b) = (t.p(), t.p());
                lh.cut_boundary(&BBox::new(a, b));
            }
            "F" => lh.clear_flags(),
            "R" => lh.clear_root_flags(),
            "W" => lh.widen_refinement(),
            "V" => lh.convexify(),
            "I" => lh.find_inner_boxes_by(&inner),
            "D" => lh.delete(),
            "K" => {
                let (a, b) = (t.p(), t.p());
                if let Some(c) = lh.copy_in(&BBox::new(a, b)) {
                    lh = c;
                }
            }
            op => panic!("unknown tree op {op}"),
        }
    }
    let q: Vec<Point3> = (0..t.n()).map(|_| t.p()).collect();
    let boxes: Vec<(Point3, Point3)> = (0..3).map(|_| (t.p(), t.p())).collect();
    assert_eq!(t.tok(), "|");

    let mut o = Out::default();
    o.tree(&lh);
    for p in &q {
        o.d(lh.get_h(*p));
    }
    for (a, b) in &boxes {
        o.d(lh.get_min_h(*a, *b));
    }
    o.points(&lh.inner_points());
    o.points(&lh.outer_points());
    o
}

fn mesh_case(t: &mut Tokens) -> Out {
    let mut mesh = Mesh::new();
    mesh.set_dimension(t.i() as i32);
    for _ in 0..t.n() {
        let p = t.p();
        mesh.add_point(p);
    }
    for k in 0..3 {
        mesh.add_face_descriptor(FaceRegion::new(k + 1, 1, 0, 0));
    }
    for _ in 0..t.n() {
        let nep = t.n();
        let fd = t.i() as i32;
        let mut el = Element2d::from_np(nep).expect("element type");
        for j in 0..nep {
            el[j] = PointIndex::from_nr1(t.i() as i32);
        }
        el.set_index(FaceRegionIndex::from_nr1(fd));
        mesh.add_surface_element(el);
    }
    for _ in 0..t.n() {
        let (a, b) = (PointIndex::from_nr1(t.i() as i32), PointIndex::from_nr1(t.i() as i32));
        mesh.add_segment(Segment::new(a, b));
    }
    for _ in 0..t.n() {
        let (a, b) = (PointIndex::from_nr1(t.i() as i32), PointIndex::from_nr1(t.i() as i32));
        mesh.identifications_mut().add(a, b, 1);
    }
    mesh.set_minimal_h(t.d());
    mesh.set_global_h(t.d());

    for _ in 0..t.n() {
        match t.tok() {
            "L" => {
                let g = t.d();
                mesh.calc_local_h(g, 1);
            }
            "P" => {
                let g = t.d();
                mesh.calc_local_h_from_point_distances(g, 1);
            }
            "U" => {
                let (g, e) = (t.d(), t.d());
                mesh.calc_local_h_from_surface_curvature(g, e, 1);
            }
            "S" => {
                let p = t.p();
                mesh.restrict_local_h(p, t.d(), 1);
            }
            "T" => {
                let (a, b) = (t.p(), t.p());
                mesh.restrict_local_h_line(a, b, t.d(), 1);
            }
            "B" => {
                let (a, b) = (t.p(), t.p());
                mesh.set_local_h_box(a, b, t.d(), 1);
            }
            "E" => {
                let rht = [RestrictH::Face, RestrictH::SurfaceElement, RestrictH::Point, RestrictH::Segment][t.n()];
                let nr = t.i() as i32;
                mesh.restrict_local_h_by(rht, nr, t.d());
            }
            "Z" => {
                let mut text = String::new();
                let nmsp = t.n();
                text += &format!("{nmsp}\n");
                for _ in 0..nmsp {
                    let (p, h) = (t.p(), t.d());
                    text += &format!("{:?} {:?} {:?} {:?}\n", p[0], p[1], p[2], h);
                }
                let nmsl = t.n();
                text += &format!("{nmsl}\n");
                for _ in 0..nmsl {
                    let (a, b, h) = (t.p(), t.p(), t.d());
                    text += &format!("{:?} {:?} {:?} {:?} {:?} {:?} {:?}\n", a[0], a[1], a[2], b[0], b[1], b[2], h);
                }
                mesh.load_local_mesh_size(&text).expect("mesh size text");
            }
            op => panic!("unknown mesh op {op}"),
        }
    }
    let q: Vec<Point3> = (0..t.n()).map(|_| t.p()).collect();
    let boxes: Vec<(Point3, Point3)> = (0..2).map(|_| (t.p(), t.p())).collect();
    assert_eq!(t.tok(), "|");

    let mut o = Out::default();
    for (a, b) in [mesh.get_box(-1), mesh.get_box(2), mesh.get_box_of_type(PointType::Surface)] {
        o.p(&a);
        o.p(&b);
    }
    match mesh.local_h(1) {
        Some(lh) => {
            o.i(1);
            o.tree(lh);
        }
        None => o.i(0),
    }
    for p in &q {
        o.d(mesh.get_h(*p, 1));
    }
    for (a, b) in &boxes {
        o.d(mesh.get_min_h(*a, *b, 1));
    }
    o
}

#[test]
fn localh_matches_cpp() {
    let text = include_str!("data/localh.golden");
    let mut failures = Vec::new();
    let mut count = 0;
    for (lineno, line) in text.lines().enumerate() {
        let mut t = Tokens(line.split_whitespace());
        let kind = t.tok();
        let out = match kind {
            "tree" => tree_case(&mut t),
            "mesh" => mesh_case(&mut t),
            k => panic!("unknown record kind {k}"),
        };
        let expected: Vec<&str> = t.0.collect();
        count += 1;
        if out.0 != expected {
            let at = out.0.iter().zip(&expected).position(|(a, b)| a != b).unwrap_or(out.0.len().min(expected.len()));
            failures.push(format!(
                "line {} ({kind}): first difference at output token {at} of {} (C++ {:?}, Rust {:?})",
                lineno + 1,
                expected.len(),
                expected.get(at),
                out.0.get(at)
            ));
        }
    }
    assert!(count >= 300, "only {count} records");
    assert!(failures.is_empty(), "{} of {count} records differ:\n{}", failures.len(), failures.join("\n"));
}
