//! Replays `tests/data/rules3.golden` (from `goldens/cpp/rules3_golden.cpp`):
//! every parsed field of the built-in volume rules, and free zone
//! transformations and queries. Records run in order on the same rule
//! objects, since the free zone state carries over like upstream's.

use netgen_gprim::Point3;
use netgen_meshing::index::RulePointIndex;
use netgen_meshing::linalg::DenseMatrix;
use netgen_meshing::rule3::{builtin, load_rules, VNetRule};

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
    fn s(&mut self, x: &str) {
        // the golden is whitespace-separated, so names with spaces span tokens
        let t = format!("{}:{}", x.len(), x);
        self.0.extend(t.split_whitespace().map(str::to_owned));
    }
    fn p(&mut self, p: &Point3) {
        for k in 0..3 {
            self.d(p[k]);
        }
    }
    fn m(&mut self, m: &DenseMatrix) {
        self.i(m.height() as i64);
        self.i(m.width() as i64);
        for a in 1..=m.height() {
            for b in 1..=m.width() {
                self.d(m.get(a, b));
            }
        }
    }
}

fn dump_rule(r: &VNetRule) -> Out {
    let mut o = Out::default();
    o.s(r.name());
    o.i(r.quality());
    o.i(r.noldp() as i64);
    o.i(r.noldf() as i64);
    o.i(r.flags().len() as i64);
    for &c in r.flags() {
        o.i(c);
    }
    o.i(r.np() as i64);
    for k in 0..r.np() {
        o.p(r.point(RulePointIndex::from_usize(k)));
    }
    o.i(r.tolerances().len() as i64);
    for &t in r.tolerances() {
        o.d(t);
    }
    o.i(r.nf() as i64);
    for k in 1..=r.nf() {
        let f = r.face(k);
        o.i(f.np() as i64);
        for p in f.pnums() {
            o.i(p.nr1());
        }
    }
    o.i(r.ndelf() as i64);
    for &d in r.delfaces() {
        o.i(d);
    }
    o.i(r.ned() as i64);
    for e in r.edges() {
        o.i(e[0]);
        o.i(e[1]);
    }
    o.i(r.ne() as i64);
    for k in 1..=r.ne() {
        let el = r.element(k);
        o.i(el.typ() as u8);
        o.i(el.np() as i64);
        for p in el.pnums() {
            o.i(p.nr1());
        }
    }
    o.i(r.no() as i64);
    for k in 1..=r.no() {
        for p in r.orientation(k) {
            o.i(p.nr1());
        }
    }
    o.i(r.freezone().len() as i64);
    for p in r.freezone() {
        o.p(p);
    }
    o.i(r.freezonelimit().len() as i64);
    for p in r.freezonelimit() {
        o.p(p);
    }
    o.i(r.freezonepi().len() as i64);
    for &x in r.freezonepi() {
        o.i(x);
    }
    o.i(r.freesets().len() as i64);
    for fs in r.freesets() {
        o.i(fs.len() as i64);
        for &x in fs {
            o.i(x);
        }
    }
    o.i(r.freefaces().len() as i64);
    for ff in r.freefaces() {
        o.i(ff.len() as i64);
        for t in ff {
            for &x in t {
                o.i(x);
            }
        }
    }
    o.i(r.freeedges().len() as i64);
    for fe in r.freeedges() {
        o.i(fe.len() as i64);
        for e in fe {
            o.i(e[0]);
            o.i(e[1]);
        }
    }
    o.i(r.noldf() as i64);
    for k in 1..=r.noldf() {
        o.i(r.fnearness(k));
    }
    o.i(r.noldp() as i64);
    for k in 0..r.noldp() {
        o.i(r.pnearness(RulePointIndex::from_usize(k)));
    }
    o.i(r.max_pnearness());
    o.m(r.old_u_to_new_u());
    o.m(r.old_u_to_free_zone());
    o.m(r.old_u_to_free_zone_limit());
    o
}

fn zone_case(r: &mut VNetRule, t: &mut Tokens) -> Out {
    let tolclass = t.i() as i32;
    let np = r.np();
    let allp: Vec<f64> = (0..3 * np).map(|_| t.d()).collect();
    let q: Vec<Point3> = (0..8).map(|_| t.p()).collect();
    let tris: Vec<([Point3; 3], [i32; 3], bool)> = (0..10)
        .map(|_| {
            let mut pts = [Point3::default(); 3];
            let mut pi = [0; 3];
            for j in 0..3 {
                pts[j] = t.p();
                pi[j] = t.i() as i32;
            }
            (pts, pi, t.i() != 0)
        })
        .collect();
    let quads: Vec<([Point3; 4], [i32; 4], bool)> = (0..4)
        .map(|_| {
            let mut pts = [Point3::default(); 4];
            let mut pi = [0; 4];
            for j in 0..4 {
                pts[j] = t.p();
                pi[j] = t.i() as i32;
            }
            (pts, pi, t.i() != 0)
        })
        .collect();
    let dp: Vec<Point3> = (0..r.noldp()).map(|_| t.p()).collect();
    assert_eq!(t.tok(), "|");

    let mut o = Out::default();
    r.set_free_zone_transformation(&allp, tolclass);
    o.i(r.trans_free_zone().len() as i64);
    for p in r.trans_free_zone() {
        o.p(p);
    }
    o.p(&r.fzbox.pmin());
    o.p(&r.fzbox.pmax());
    for m in r.free_face_inequalities() {
        o.m(m);
    }
    o.i(r.convex_free_zone());
    for p in &q {
        o.i(r.is_in_free_zone(p));
        o.i(r.fzbox.contains(p));
    }
    for (pts, pi, newone) in &tris {
        o.i(r.is_triangle_in_free_zone(&pts[0], &pts[1], &pts[2], pi, *newone));
    }
    for (pts, pi, newone) in &quads {
        o.i(r.is_quad_in_free_zone(&pts[0], &pts[1], &pts[2], &pts[3], pi, *newone));
    }
    for (k, p) in dp.iter().enumerate() {
        o.f(r.calc_point_dist(RulePointIndex::from_usize(k), p));
    }
    o
}

#[test]
fn rules_match_cpp() {
    let mut sets: Vec<Vec<VNetRule>> =
        [builtin::TETRULES, builtin::PRISMRULES2, builtin::PYRAMIDRULES, builtin::PYRAMIDRULES2, builtin::HEXRULES]
            .iter()
            .map(|t| load_rules(t).expect("rules parse").0)
            .collect();

    let text = include_str!("data/rules3.golden");
    let mut failures = Vec::new();
    let mut count = 0;
    for (lineno, line) in text.lines().enumerate() {
        let mut t = Tokens(line.split_whitespace());
        let kind = t.tok();
        let (set, idx) = (t.i() as usize, t.i() as usize);
        let rule = &mut sets[set][idx];
        let out = match kind {
            "rule" => {
                assert_eq!(t.tok(), "|");
                dump_rule(rule)
            }
            "zone" => zone_case(rule, &mut t),
            k => panic!("unknown record {k}"),
        };
        let expected: Vec<&str> = t.0.collect();
        count += 1;
        if out.0 != expected {
            let at = out.0.iter().zip(&expected).position(|(a, b)| a != b).unwrap_or(out.0.len().min(expected.len()));
            failures.push(format!(
                "line {} ({kind} {set}/{idx} {}): token {at} of {}: C++ {:?}, Rust {:?}",
                lineno + 1,
                sets[set][idx].name(),
                expected.len(),
                expected.get(at),
                out.0.get(at)
            ));
        }
    }
    assert!(count >= 390, "only {count} records");
    assert!(failures.is_empty(), "{} of {count} records differ:\n{}", failures.len(), failures.join("\n"));
}
