// Golden-data generator for the netgen-gprim port.
//
// Built against the real netgen sources (see goldens/build.sh): calls the C++
// gprim functions on pseudo-random and degenerate inputs and writes one record
// per line:
//
//   <name> <inputs...> | <outputs...>
//
// Doubles are written as the 16 hex digits of their IEEE-754 bits, integers in
// decimal. The Rust test (crates/gprim/tests/golden.rs) reads the inputs,
// recomputes, and requires bit-identical outputs.

#include <mystdlib.h>
#include <myadt.hpp>
#include <gprim.hpp>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

using namespace netgen;

namespace netgen {
// Declared in the headers but not exported from libnglib; the harness
// compiles their source files directly (see build.sh).
double MinDistLL2(const Point<3> &, const Point<3> &, const Point<3> &, const Point<3> &, double &, double &);
}

static uint64_t state = 0x853c49e6748fea9bULL;
static uint64_t next_u64() {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return state;
}
static double rnd() { return double(next_u64() >> 11) / double(1ULL << 53) * 2.0 - 1.0; }
static int rndint(int n) { return int((next_u64() >> 33) % uint64_t(n)); }

static Point<3> rp3() { return Point<3>(rnd(), rnd(), rnd()); }
static Point<2> rp2() { return Point<2>(rnd(), rnd()); }
static Vec<3> rv3() { return Vec<3>(rnd(), rnd(), rnd()); }
static Vec<2> rv2() { return Vec<2>(rnd(), rnd()); }

struct Rec {
  std::string s;
  bool out = false;
  explicit Rec(const char *name) : s(name) {}
  Rec &d(double x) {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    char buf[24];
    std::snprintf(buf, sizeof buf, " %016llx", (unsigned long long)u);
    s += buf;
    return *this;
  }
  Rec &i(long long x) {
    s += " " + std::to_string(x);
    return *this;
  }
  template <int D> Rec &p(const Point<D> &x) {
    for (int k = 0; k < D; k++) d(x(k));
    return *this;
  }
  template <int D> Rec &v(const Vec<D> &x) {
    for (int k = 0; k < D; k++) d(x(k));
    return *this;
  }
  template <int H, int W> Rec &m(const Mat<H, W> &x) {
    for (int a = 0; a < H; a++)
      for (int b = 0; b < W; b++) d(x(a, b));
    return *this;
  }
  Rec &sep() {
    s += " |";
    return *this;
  }
  ~Rec() { std::printf("%s\n", s.c_str()); }
};

// a point near the plane / line of others, to hit degenerate branches
static Point<3> near_combination(const Point<3> &a, const Point<3> &b, const Point<3> &c, double eps) {
  double s = rnd(), t = rnd();
  return a + s * (b - a) + t * (c - a) + eps * rv3();
}

int main() {
  const int N = 300;

  // ---- point.rs ----
  for (int k = 0; k < N; k++) {
    Vec<3> a = rv3(), b = rv3();
    if (k % 10 == 0) a = Vec<3>(0, 0, 0);
    Vec<3> n = a;
    n.Normalize();
    Rec("vec3").v(a).v(b).sep().d(a.Length()).v(n).v(Cross(a, b)).v(a.GetNormal()).d(a * b).d(Determinant(a, b, Cross(a, b)));
  }
  for (int k = 0; k < N; k++) {
    Point<2> p1 = rp2(), p2 = rp2(), p3 = rp2();
    if (k % 7 == 0) p3 = p1 + 2.0 * (p2 - p1) + 1e-12 * rv2();
    double eps = (k % 3) * 1e-3;
    Rec("ccw").p(p1).p(p2).p(p3).d(eps).sep().i(CW(p1, p2, p3)).i(CCW(p1, p2, p3)).i(CCW(p1, p2, p3, eps));
  }
  for (int k = 0; k < N; k++) {
    Point<3> a = rp3(), b = rp3(), c = rp3(), e = rp3();
    Rec("center").p(a).p(b).p(c).p(e).sep().p(Center(a, b)).p(Center(a, b, c)).p(Center(a, b, c, e)).d(Dist(a, b)).d(Dist2(a, b));
  }

  // ---- mat.rs ----
  for (int k = 0; k < N; k++) {
    Mat<3, 3> m, b, inv;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        m(i, j) = rnd();
        b(i, j) = rnd();
      }
    if (k % 10 == 0)
      for (int j = 0; j < 3; j++) m(2, j) = m(0, j) + m(1, j);
    CalcInverse(m, inv);
    Vec<3> x = rv3();
    Rec("mat3").m(m).m(b).v(x).sep().d(Det(m)).m(inv).m(m * b).v(m * x).m(Trans(m));
  }
  for (int k = 0; k < N; k++) {
    Mat<3, 3> m;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j <= i; j++) m(i, j) = m(j, i) = rnd();
    Vec<3> ev;
    EigenValues(m, ev);
    Rec("eig3").m(m).sep().v(ev);
  }
  for (int k = 0; k < N; k++) {
    Mat<2, 2> m, inv;
    for (int i = 0; i < 4; i++) m(i / 2, i % 2) = rnd();
    if (k % 10 == 0) {
      m(1, 0) = 2 * m(0, 0);
      m(1, 1) = 2 * m(0, 1);
    }
    CalcInverse(m, inv);
    Rec("mat2").m(m).sep().d(Det(m)).m(inv);
  }
  for (int k = 0; k < N; k++) {
    Mat<2, 3> m;
    Mat<3, 2> inv23, mt, inv32_in;
    Mat<2, 3> inv32;
    for (int i = 0; i < 6; i++) m(i / 3, i % 3) = rnd();
    CalcInverse(m, inv23);
    mt = Trans(m);
    CalcInverse(mt, inv32);
    Vec<2> rhs = rv2();
    Rec("mat23").m(m).v(rhs).sep().m(inv23).m(inv32).v(StableSolve(m, rhs));
  }

  // ---- bbox.rs ----
  for (int k = 0; k < N; k++) {
    Point<3> a = rp3(), b = rp3(), c = rp3();
    if (k % 5 == 0) b(1) = -0.0, a(1) = 0.0;
    Box<3> box(a, b);
    box.Add(c);
    BoxSphere<3> bs(box);
    BoxSphere<3> sub;
    int nr = k % 8;
    bs.GetSubBox(nr, sub);
    Box<3> sc = box;
    sc.Scale(0.7);
    Rec("bbox").p(a).p(b).p(c).i(nr).sep().p(box.PMin()).p(box.PMax()).p(box.Center()).d(box.Diam()).d(bs.Diam()).d(bs.Inner()).p(sub.PMin()).p(sub.PMax()).p(sub.Center()).d(sub.Diam()).d(sub.Inner()).p(sc.PMin()).p(sc.PMax());
  }

  // ---- geom3d.rs ----
  for (int k = 0; k < N; k++) {
    Vec<3> a = rv3(), b = rv3();
    if (k % 10 == 0) b = -3.0 * a;
    if (k % 13 == 0) a = Vec<3>(0, 0, 0);
    Rec("angle").v(a).v(b).sep().d(Angle(a, b)).v(GetNormal(a));
  }
  for (int k = 0; k < N; k++) {
    Vec<3> c1 = rv3(), c2 = rv3(), c3 = rv3(), rhs = rv3();
    if (k % 8 == 0) c3 = c1 - c2;
    if (k % 11 == 0) c1 = Vec<3>(0, 0, 0);
    Vec<3> sol(0, 0, 0);
    int err = SolveLinearSystem(c1, c2, c3, rhs, sol);
    Rec r("solve3");
    r.v(c1).v(c2).v(c3).v(rhs).sep().i(err);
    if (!err) r.v(sol);
  }
  for (int k = 0; k < N; k++) {
    Vec<3> c1 = rv3(), c2 = rv3();
    if (k % 8 == 0) c2 = 2.0 * c1;
    if (k % 11 == 0) c1 = Vec<3>(0, 0, 0);
    Vec<2> rhs = rv2();
    Vec<3> s1, s2, i1, i2;
    double x = 0, y = 0;
    int e1 = SolveLinearSystemLS(c1, c2, rhs, s1);
    int e2 = SolveLinearSystemLS2(c1, c2, rhs, s2, x, y);
    int e3 = PseudoInverse(c1, c2, i1, i2);
    Rec r("solve_ls");
    r.v(c1).v(c2).v(rhs).sep().i(e1).i(e2).i(e3);
    if (!e1) r.v(s1);
    if (!e2) r.v(s2).d(x).d(y);
    if (!e3) r.v(i1).v(i2);
  }
  for (int k = 0; k < N; k++) {
    Point<3> p = rp3(), q = rp3();
    Vec<3> v = rv3();
    QuadraticFunction3d f(p, v);
    Rec("quadfunc").p(p).v(v).p(q).sep().d(f.Eval(q));
  }
  for (int k = 0; k < N; k++) {
    Point<3> p1 = rp3(), p2 = rp3(), p3 = rp3(), q = rp3(), pq;
    double h = 0.1 + rnd() * rnd();
    referencetransform t;
    t.Set(p1, p2, p3, h);
    Point<3> pl, back;
    t.ToPlain(q, pl);
    t.FromPlain(q, back);
    Rec("reftrafo").p(p1).p(p2).p(p3).d(h).p(q).sep().p(pl).p(back);
  }
  for (int k = 0; k < N; k++) {
    Vec<2> a = rv2(), b = rv2();
    if (k % 9 == 0) a = Vec<2>(0, 0);
    if (k % 7 == 0) b = Vec<2>(rnd(), 0);
    if (k % 5 == 0) b = Vec<2>(0, rnd());
    Rec("angle2").v(a).v(b).sep().d(Fastatan2(a(0), a(1))).d(Angle(a)).d(FastAngle(a)).d(Angle(a, b)).d(FastAngle(a, b));
  }

  // ---- geomtest3d.rs ----
  for (int k = 0; k < N; k++) {
    Point<3> t0 = rp3(), t1 = rp3(), t2 = rp3(), l0 = rp3(), l1 = rp3();
    if (k % 6 == 0) l1 = near_combination(t0, t1, t2, 0.0);
    if (k % 10 == 0) l1 = l0 + ((t1 - t0) + 1e-14 * rv3());
    const Point<3> *tri[3] = {&t0, &t1, &t2};
    const Point<3> *line[2] = {&l0, &l1};
    Rec("tri_line").p(t0).p(t1).p(t2).p(l0).p(l1).sep().i(IntersectTriangleLine(tri, line));
  }
  for (int k = 0; k < 3 * N; k++) {
    Point<3> tp[4] = {rp3(), rp3(), rp3(), rp3()};
    Point<3> rp[3] = {rp3(), rp3(), rp3()};
    for (int j = 0; j < 3; j++)
      if (k % 2 == 0) rp[j] = Center(tp[0], tp[1], tp[2], tp[3]) + 0.6 * (rp[j] - tp[0]);
    int nshare = k % 4; // share 0..3 corners
    int tetpi[4] = {10, 11, 12, 13};
    int tripi[3] = {20, 21, 22};
    for (int j = 0; j < nshare; j++) {
      int t = (j + k) % 4;
      rp[j] = tp[t];
      tripi[j] = tetpi[t];
    }
    const Point<3> *tet[4] = {&tp[0], &tp[1], &tp[2], &tp[3]};
    const Point<3> *tri[3] = {&rp[0], &rp[1], &rp[2]};
    Rec r("tet_tri");
    for (auto &q : tp) r.p(q);
    for (auto &q : rp) r.p(q);
    for (int x : tetpi) r.i(x);
    for (int x : tripi) r.i(x);
    r.sep().i(IntersectTetTriangle(tet, tri)).i(IntersectTetTriangle(tet, tri, tetpi, tripi));
  }
  {
    std::ostream *saved = ngcore::testout;
    static std::ostringstream sink; // IntersectTriangleTriangle logs to testout
    ngcore::testout = &sink;
    for (int k = 0; k < N; k++) {
      Point<3> a[3] = {rp3(), rp3(), rp3()};
      Point<3> b[3] = {rp3(), rp3(), rp3()};
      if (k % 5 == 0) b[0] = a[1];
      for (int j = 0; j < 3 && k % 2; j++) b[j] = a[0] + 0.5 * (b[j] - a[0]);
      const Point<3> *t1[3] = {&a[0], &a[1], &a[2]};
      const Point<3> *t2[3] = {&b[0], &b[1], &b[2]};
      Rec("tri_tri").p(a[0]).p(a[1]).p(a[2]).p(b[0]).p(b[1]).p(b[2]).sep().i(IntersectTriangleTriangle(t1, t2));
    }
    ngcore::testout = saved;
  }
  for (int k = 0; k < N; k++) {
    Vec<3> e1 = rv3(), e2 = rv3(), v = rv3();
    double l1, l2;
    LocalCoordinates(e1, e2, v, l1, l2);
    Rec("localcoords").v(e1).v(e2).v(v).sep().d(l1).d(l2);
  }
  {
    std::ostream *saved = ngcore::testout;
    static std::ostringstream sink;
    ngcore::testout = &sink;
    for (int k = 0; k < N; k++) {
      Point<3> p[4] = {rp3(), rp3(), rp3(), rp3()};
      if (k % 7 == 0) p[3] = near_combination(p[0], p[1], p[2], 0.0);
      if (k % 9 == 0) p[2] = p[0] + 3.0 * (p[1] - p[0]);
      const Point<3> *pts[4] = {&p[0], &p[1], &p[2], &p[3]};
      Point<3> cs(0, 0, 0), ct(0, 0, 0);
      int es = CalcSphereCenter(pts, cs);
      int et = CalcTriangleCenter(pts, ct);
      Rec r("centers");
      r.p(p[0]).p(p[1]).p(p[2]).p(p[3]).sep().i(es).i(et);
      if (!es) r.p(cs);
      if (!et) r.p(ct);
    }
    ngcore::testout = saved;
  }
  for (int k = 0; k < N; k++) {
    Point<3> p1 = rp3(), p2 = rp3(), p3 = rp3(), p4 = rp3();
    if (k % 8 == 0) p4 = p3 + 2.0 * (p2 - p1);
    Vec<3> n1 = rv3(), n2 = rv3();
    if (k % 6 == 0) n2 = 2.0 * n1;
    double h1 = rnd(), h2 = rnd();
    Rec("cylinder").p(p1).p(p2).p(p3).p(p4).v(n1).v(n2).d(h1).d(h2).sep().d(ComputeCylinderRadius(p1, p2, p3, p4)).d(ComputeCylinderRadius(n1, n2, h1, h2));
  }
  for (int k = 0; k < 2 * N; k++) {
    Point<3> a = rp3(), b = rp3(), c = rp3(), p = rp3(), d = rp3();
    if (k % 7 == 0) b = a;
    if (k % 5 == 0) d = c + (b - a);
    Point<2> a2 = rp2(), b2 = rp2(), c2 = rp2(), p2 = rp2();
    double l1 = 0, l2 = 0;
    double dll = MinDistLL2(a, b, c, d, l1, l2);
    Rec("mindist").p(a).p(b).p(c).p(p).p(d).p(a2).p(b2).p(c2).p(p2).sep().d(MinDistLP2(a, b, p)).d(MinDistTP2(a, b, c, p)).d(dll).d(l1).d(l2).d(MinDistLP2(a2, b2, p2)).d(MinDistTP2(a2, b2, c2, p2));
  }

  // ---- transform.rs ----
  for (int k = 0; k < N; k++) {
    Point<3> c = rp3(), q = rp3();
    Vec<3> axes = rv3();
    if (k % 4 == 0) axes = Vec<3>(0, 0, rnd());
    double al = 3 * rnd(), be = 3 * rnd(), ga = 3 * rnd();
    Transformation<3> te(c, al, be, ga);
    Transformation<3> ta(c, axes, al);
    Transformation<3> ti = ta.CalcInverse();
    Point<3> pp[4] = {rp3(), rp3(), rp3(), rp3()};
    Transformation<3> tt(pp);
    Vec<3> v = rv3();
    Rec("trafo").p(c).p(q).v(axes).d(al).d(be).d(ga).p(pp[0]).p(pp[1]).p(pp[2]).p(pp[3]).v(v).sep().p(te(q)).p(ta(q)).p(ti(q)).p(tt(q)).v(ta(v));
  }

  // ---- adtree.rs ----
  for (int run = 0; run < 3; run++) {
    int npts = 3000;
    Point<3> pmin(-1, -1, -1), pmax(1, 1, 1);
    Point3dTree<int> tree(pmin, pmax);
    Rec r("ptree3");
    r.i(npts);
    std::vector<Point<3>> pts;
    for (int i = 0; i < npts; i++) {
      Point<3> p = rp3();
      if (run == 2) p(2) = 0.25; // many equal coordinates
      pts.push_back(p);
      r.p(p);
      tree.Insert(p, i);
    }
    int ndel = 800;
    r.i(ndel);
    for (int k = 0; k < ndel; k++) {
      int i = (k * 7919 + run) % npts;
      r.i(i);
      tree.DeleteElement(i);
    }
    int nre = 300; // reinsert into freed nodes
    r.i(nre);
    for (int k = 0; k < nre; k++) {
      int i = npts + k;
      Point<3> p = rp3();
      r.p(p).i(i);
      tree.Insert(p, i);
    }
    int nq = 40;
    r.i(nq);
    std::vector<Point<3>> qs;
    for (int q = 0; q < nq; q++) {
      Point<3> c = rp3();
      double h = 0.3 * std::abs(rnd());
      Point<3> a(c(0) - h, c(1) - h, c(2) - h), b(c(0) + h, c(1) + h, c(2) + h);
      r.p(a).p(b);
      qs.push_back(a);
      qs.push_back(b);
    }
    r.sep();
    Array<int> pis;
    for (int q = 0; q < nq; q++) {
      tree.GetIntersecting(qs[2 * q], qs[2 * q + 1], pis);
      r.i(pis.Size());
      for (int x : pis) r.i(x);
    }
  }
  for (int run = 0; run < 3; run++) {
    int nbox = 4000;
    Point<3> pmin(-1, -1, -1), pmax(1, 1, 1);
    BoxTree<3, int> tree(pmin, pmax);
    Rec r("boxtree3");
    r.i(nbox);
    for (int i = 0; i < nbox; i++) {
      Point<3> c = rp3();
      double h = 0.02 * std::abs(rnd());
      if (run == 1) h = 0.01;               // equal sizes: many equal split keys
      if (run == 2) c(0) = 0.1 * rndint(5); // repeated coordinates
      Point<3> a(c(0) - h, c(1) - h, c(2) - h), b(c(0) + h, c(1) + h, c(2) + h);
      r.p(a).p(b);
      tree.Insert(a, b, i);
    }
    int ndel = 900;
    r.i(ndel);
    for (int k = 0; k < ndel; k++) {
      int i = (k * 104729 + run) % nbox;
      r.i(i);
      tree.DeleteElement(i);
    }
    int nq = 40;
    r.i(nq);
    std::vector<Point<3>> qs;
    for (int q = 0; q < nq; q++) {
      Point<3> c = rp3();
      double h = 0.2 * std::abs(rnd());
      Point<3> a(c(0) - h, c(1) - h, c(2) - h), b(c(0) + h, c(1) + h, c(2) + h);
      r.p(a).p(b);
      qs.push_back(a);
      qs.push_back(b);
    }
    r.sep().i(tree.GetNLeaves()).i(tree.GetNNodes());
    Array<int> pis;
    for (int q = 0; q < nq; q++) {
      tree.GetIntersecting(qs[2 * q], qs[2 * q + 1], pis);
      r.i(pis.Size());
      for (int x : pis) r.i(x);
    }
  }
  return 0;
}
