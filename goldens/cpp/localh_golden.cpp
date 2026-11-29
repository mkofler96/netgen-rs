// Golden-data generator for the LocalH port (crates/mesh/src/localh.rs and
// mesh_size.rs).
//
// One record per line: <kind> <inputs...> | <outputs...>
//
//   tree: a LocalH, a sequence of operations, then queries
//   mesh: a small Mesh, a sequence of mesh-size operations, then queries
//
// Doubles are 16 hex digits of their bits, floats 8, integers decimal. The
// outputs include the whole box list in creation order (centre and half size
// as floats, hopt, flags, parent and child slot), so the Rust side must build
// exactly the same tree.

#include <mystdlib.h>
#include <meshing.hpp>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>

using namespace netgen;

// Access to the private members the dump needs (LocalH's box list, the tree
// links, the private FindInnerBoxesRec), via the explicit-instantiation idiom:
// access checks do not apply to template arguments of explicit instantiations.
template <typename Tag, typename Tag::type M> struct Rob {
  friend typename Tag::type get(Tag) { return M; }
};
#define ROB(NAME, TYPE, MEMBER)                                                                                        \
  struct NAME {                                                                                                        \
    using type = TYPE;                                                                                                 \
    friend type get(NAME);                                                                                             \
  };                                                                                                                   \
  template struct Rob<NAME, MEMBER>;
ROB(LhBoxes, Array<GradingBox *> LocalH::*, &LocalH::boxes)
ROB(LhRoot, GradingBox *LocalH::*, &LocalH::root)
ROB(GbChilds, GradingBox *(GradingBox::*)[8], &GradingBox::childs)
ROB(GbFather, GradingBox *GradingBox::*, &GradingBox::father)
ROB(GbXmid, float (GradingBox::*)[3], &GradingBox::xmid)
ROB(GbH2, float GradingBox::*, &GradingBox::h2)
ROB(LhInner3, void (LocalH::*)(int (*)(const Point<3> &), GradingBox *), &LocalH::FindInnerBoxesRec)
ROB(LhInner2, void (LocalH::*)(int (*)(const Point<2> &), GradingBox *), &LocalH::FindInnerBoxesRec)

// localh.cpp's FindInnerBoxes refers to these hidden AdFront members; the
// generator never calls FindInnerBoxes
namespace netgen {
bool AdFront2::SameSide(const Point<2> &, const Point<2> &, const FlatArray<int> *) const { std::abort(); }
void AdFront3::GetFaceBoundingBox(int, Box3d &) const { std::abort(); }
int AdFront3::SameSide(const Point<3> &, const Point<3> &, const Array<int> *) const { std::abort(); }
} // namespace netgen

static Array<GradingBox *> &Boxes(LocalH &lh) { return lh.*get(LhBoxes()); }
static GradingBox *&Root(LocalH &lh) { return lh.*get(LhRoot()); }
static GradingBox *Child(GradingBox *b, int k) { return (b->*get(GbChilds()))[k]; }
static GradingBox *Father(GradingBox *b) { return b->*get(GbFather()); }

static uint64_t state = 0x9e3779b97f4a7c15ULL;
static uint64_t next_u64() {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return state;
}
static double rnd() { return double(next_u64() >> 11) / double(1ULL << 53) * 2.0 - 1.0; }
static double rnd01() { return 0.5 * (rnd() + 1.0); }
static int rndint(int n) { return int((next_u64() >> 33) % uint64_t(n)); }

static FILE *out; // netgen prints warnings to stdout, so records go to a file

struct Rec {
  std::string s;
  explicit Rec(const char *name) : s(name) {}
  Rec &d(double x) {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    char buf[24];
    std::snprintf(buf, sizeof buf, " %016llx", (unsigned long long)u);
    s += buf;
    return *this;
  }
  Rec &f(float x) {
    uint32_t u;
    std::memcpy(&u, &x, 4);
    char buf[16];
    std::snprintf(buf, sizeof buf, " %08x", u);
    s += buf;
    return *this;
  }
  Rec &i(long long x) {
    s += " " + std::to_string(x);
    return *this;
  }
  Rec &w(const char *x) {
    s += " ";
    s += x;
    return *this;
  }
  Rec &p(const Point<3> &x) { return d(x(0)).d(x(1)).d(x(2)); }
  Rec &sep() {
    s += " |";
    return *this;
  }
  ~Rec() { std::fprintf(out, "%s\n", s.c_str()); }
};

static void DumpTree(LocalH &lh, Rec &r) {
  auto &boxes = Boxes(lh);
  std::map<const GradingBox *, int> idx;
  for (int i = 0; i < boxes.Size(); i++) idx[boxes[i]] = i;
  r.i(boxes.Size()).i(idx[Root(lh)]);
  for (int i = 0; i < boxes.Size(); i++) {
    GradingBox *b = boxes[i];
    int flags = b->flags.cutboundary | (b->flags.isinner << 1) | (b->flags.oldcell << 2) | (b->flags.pinner << 3);
    int father = -1, slot = -1;
    if (GradingBox *fb = Father(b)) {
      father = idx[fb];
      for (int k = 0; k < 8; k++)
        if (Child(fb, k) == b) slot = k;
    }
    float *xmid = b->*get(GbXmid());
    r.f(xmid[0]).f(xmid[1]).f(xmid[2]).f(b->*get(GbH2())).d(b->HOpt()).i(flags).i(father).i(slot);
  }
}

static void DumpPoints(const Array<Point<3>> &pts, Rec &r) {
  r.i(pts.Size());
  for (auto &p : pts) r.p(p);
}

// a point in the region around [-s, s]^3, sometimes outside
static Point<3> rpoint(double s, int dim) {
  double k = rndint(5) == 0 ? 1.4 : 1.0;
  return Point<3>(k * s * rnd(), k * s * rnd(), dim == 3 ? k * s * rnd() : 0.0);
}

static int inner2(const Point<2> &p) { return p(0) + 0.5 * p(1) < 0.1; }
static int inner3(const Point<3> &p) { return p(0) + 0.5 * p(1) < 0.1; }

static bool stress = false; // a few deep trees: fine sizes, few operations

static void TreeCase() {
  int dim = rndint(3) == 0 ? 2 : 3;
  double s = rndint(4) == 0 ? 1e3 * rnd01() + 1 : 1.0 + rnd01();
  Point<3> pmin(-s * rnd01(), -s * rnd01(), dim == 3 ? -s * rnd01() : 0.0);
  Point<3> pmax(s * rnd01(), s * rnd01(), dim == 3 ? s * rnd01() : 0.0);
  if (rndint(6) == 0) std::swap(pmin, pmax);
  double grading = 0.2 + 0.8 * rnd01();
  Rec r("tree");
  r.i(dim).p(pmin).p(pmax).d(grading);

  auto lh = make_unique<LocalH>(pmin, pmax, grading, dim);
  int nops = stress ? 2 : 1 + rndint(8);
  r.i(nops);
  for (int k = 0; k < nops; k++) {
    int op = stress ? (k == 0 ? 0 : 15) : rndint(20);
    if (op < 9) {
      Point<3> p = rpoint(s, dim);
      double h = s * (stress ? 0.002 + 0.004 * rnd01() : rndint(8) == 0 ? 0.01 + 0.02 * rnd01() : 0.08 + 0.6 * rnd01());
      r.w("S").p(p).d(h);
      lh->SetH(p, h);
    } else if (op < 12) {
      Point<3> a = rpoint(s, dim), b = rpoint(s, dim);
      r.w("C").p(a).p(b);
      lh->CutBoundary(Box<3>(a, b));
    } else if (op == 12) {
      r.w("F");
      lh->ClearFlags();
    } else if (op == 13) {
      r.w("R");
      lh->ClearRootFlags();
    } else if (op == 14 && Boxes(*lh).Size() < 60) {
      r.w("W");
      lh->WidenRefinement();
    } else if (op == 15) {
      r.w("V");
      lh->Convexify();
    } else if (op == 16) {
      r.w("I");
      if (dim == 2)
        ((*lh).*get(LhInner2()))(inner2, Root(*lh));
      else
        ((*lh).*get(LhInner3()))(inner3, Root(*lh));
    } else if (op == 17) {
      r.w("D");
      // upstream keeps dangling pointers in its box list; rebuild the list
      // the way the Rust port does, so the dump stays defined
      Root(*lh)->DeleteChilds();
      Boxes(*lh).SetSize(1);
      Boxes(*lh)[0] = Root(*lh);
    } else if (op == 18) {
      Point<3> a = rpoint(s, dim), b = rpoint(s, dim);
      r.w("K").p(a).p(b);
      Box<3> bbox(a, b);
      // Copy returns a null root if the root misses the box
      Point<3> c = Root(*lh)->PMid();
      double h = Root(*lh)->H2();
      Box<3> rb(c - Vec<3>(h, h, h), c + Vec<3>(h, h, h));
      if (rb.Intersect(bbox)) lh = lh->Copy(bbox);
    } else {
      Point<3> p = rpoint(s, dim);
      double h = s * (0.15 + 0.5 * rnd01());
      r.w("S").p(p).d(h);
      lh->SetH(p, h);
    }
  }

  int nq = 6;
  Point<3> q[6], qa[3], qb[3];
  for (int k = 0; k < nq; k++) q[k] = rpoint(s, dim);
  for (int k = 0; k < 3; k++) {
    qa[k] = rpoint(s, dim);
    qb[k] = rpoint(s, dim);
  }
  r.i(nq);
  for (int k = 0; k < nq; k++) r.p(q[k]);
  for (int k = 0; k < 3; k++) r.p(qa[k]).p(qb[k]);
  r.sep();
  DumpTree(*lh, r);
  for (int k = 0; k < nq; k++) r.d(lh->GetH(q[k]));
  for (int k = 0; k < 3; k++) r.d(lh->GetMinH(qa[k], qb[k]));
  Array<Point<3>> inner, outer;
  lh->GetInnerPoints(inner);
  lh->GetOuterPoints(outer);
  DumpPoints(inner, r);
  DumpPoints(outer, r);
}

static void MeshCase(int kase) {
  int dim = rndint(4) == 0 ? 2 : 3;
  double s = 1.0 + 3 * rnd01();
  Mesh mesh;
  mesh.SetDimension(dim);
  Rec r("mesh");
  r.i(dim);

  int np = 4 + rndint(10);
  r.i(np);
  for (int k = 0; k < np; k++) {
    Point<3> p = rpoint(s, dim);
    r.p(p);
    mesh.AddPoint(p);
  }
  for (int k = 0; k < 3; k++) mesh.AddFaceDescriptor(FaceRegion(k + 1, 1, 0, 0));

  auto distinct = [&](int n, PointIndex *out) {
    for (int j = 0; j < n; j++) {
      bool again = true;
      while (again) {
        out[j] = PointIndex::FromNr0(rndint(np));
        again = false;
        for (int i = 0; i < j; i++)
          if (out[i] == out[j]) again = true;
      }
    }
  };

  int nse = rndint(8);
  r.i(nse);
  for (int k = 0; k < nse; k++) {
    int nps[] = {3, 3, 3, 4, 6};
    int nep = nps[rndint(5)];
    if (nep > np) nep = 3;
    Element2d el(nep);
    PointIndex pts[8];
    distinct(nep, pts);
    // neighbours share an edge with the previous element now and then
    if (k > 0 && rndint(2) == 0) {
      auto prev = mesh.SurfaceElements().Last();
      pts[0] = prev[0];
      pts[1] = prev[1];
      for (int j = 2; j < nep; j++)
        while (pts[j] == pts[0] || pts[j] == pts[1]) pts[j] = PointIndex::FromNr0(rndint(np));
      for (int j = 3; j < nep; j++)
        for (int i = 2; i < j; i++)
          while (pts[j] == pts[i] || pts[j] == pts[0] || pts[j] == pts[1]) pts[j] = PointIndex::FromNr0(rndint(np));
    }
    int fd = 1 + rndint(3);
    r.i(nep).i(fd);
    for (int j = 0; j < nep; j++) {
      el[j] = pts[j];
      r.i(pts[j].Nr1());
    }
    el.SetIndex(FaceRegionIndex::FromNr1(fd));
    mesh.AddSurfaceElement(el);
  }

  int nseg = rndint(5);
  r.i(nseg);
  for (int k = 0; k < nseg; k++) {
    PointIndex pts[2];
    distinct(2, pts);
    Segment seg;
    seg[0] = pts[0];
    seg[1] = pts[1];
    r.i(pts[0].Nr1()).i(pts[1].Nr1());
    mesh.AddSegment(seg);
  }

  int nid = rndint(3) == 0 ? 1 + rndint(3) : 0;
  r.i(nid);
  for (int k = 0; k < nid; k++) {
    PointIndex pts[2];
    distinct(2, pts);
    r.i(pts[0].Nr1()).i(pts[1].Nr1());
    mesh.GetIdentifications().Add(pts[0], pts[1], 1);
  }

  double hmin = rndint(3) == 0 ? s * 0.1 * rnd01() : 0.0;
  double hglob = rndint(3) == 0 ? s * (0.2 + rnd01()) : 1e10;
  mesh.SetMinimalH(hmin);
  mesh.SetGlobalH(hglob);
  r.d(hmin).d(hglob);

  int nops = 1 + rndint(4);
  r.i(nops);
  for (int k = 0; k < nops; k++) {
    int op = rndint(9);
    double grading = 0.3 + 0.7 * rnd01();
    if (op == 0) {
      r.w("L").d(grading);
      mesh.CalcLocalH(grading);
    } else if (op == 1 && np <= 8) {
      r.w("P").d(grading);
      mesh.CalcLocalHFromPointDistances(grading);
    } else if (op == 2) {
      double elperr = 0.5 + 2 * rnd01();
      r.w("U").d(grading).d(elperr);
      mesh.CalcLocalHFromSurfaceCurvature(grading, elperr);
    } else if (op == 3) {
      Point<3> p = rpoint(s, dim);
      double h = s * (0.1 + 0.6 * rnd01());
      r.w("S").p(p).d(h);
      mesh.RestrictLocalH(p, h);
    } else if (op == 4) {
      Point<3> a = rpoint(s, dim), b = rpoint(s, dim);
      double h = s * (0.15 + 0.6 * rnd01());
      r.w("T").p(a).p(b).d(h);
      mesh.RestrictLocalHLine(a, b, h);
    } else if (op == 5) {
      Point<3> a = rpoint(s, dim), b = rpoint(s, dim);
      r.w("B").p(a).p(b).d(grading);
      mesh.SetLocalH(a, b, grading);
    } else if (op == 6) {
      int rht = rndint(4);
      resthtype types[] = {RESTRICTH_FACE, RESTRICTH_SURFACEELEMENT, RESTRICTH_POINT, RESTRICTH_SEGMENT};
      int n = rht == 0 ? 3 : rht == 1 ? nse : rht == 2 ? np : nseg;
      if (n == 0) {
        r.w("L").d(grading);
        mesh.CalcLocalH(grading);
        continue;
      }
      int nr = 1 + rndint(n);
      double h = s * (0.15 + 0.6 * rnd01());
      r.w("E").i(rht).i(nr).d(h);
      mesh.RestrictLocalH(types[rht], nr, h);
    } else if (op == 7) {
      // mesh size file
      char fname[64];
      std::snprintf(fname, sizeof fname, "/tmp/netgen_rs_msize_%d.txt", kase);
      FILE *f = std::fopen(fname, "w");
      int nmsp = rndint(3), nmsl = rndint(2);
      r.w("Z").i(nmsp);
      std::fprintf(f, "%d\n", nmsp);
      for (int j = 0; j < nmsp; j++) {
        Point<3> p = rpoint(s, dim);
        double h = s * (0.15 + 0.6 * rnd01());
        r.p(p).d(h);
        std::fprintf(f, "%.17g %.17g %.17g %.17g\n", p(0), p(1), p(2), h);
      }
      r.i(nmsl);
      std::fprintf(f, "%d\n", nmsl);
      for (int j = 0; j < nmsl; j++) {
        Point<3> a = rpoint(s, dim), b = rpoint(s, dim);
        double h = s * (0.2 + 0.6 * rnd01());
        r.p(a).p(b).d(h);
        std::fprintf(f, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", a(0), a(1), a(2), b(0), b(1), b(2), h);
      }
      std::fclose(f);
      mesh.LoadLocalMeshSize(fname);
      std::remove(fname);
    } else {
      r.w("L").d(grading);
      mesh.CalcLocalH(grading);
    }
  }

  Point<3> q[4], qa[2], qb[2];
  for (int k = 0; k < 4; k++) q[k] = rpoint(s, dim);
  for (int k = 0; k < 2; k++) {
    qa[k] = rpoint(s, dim);
    qb[k] = rpoint(s, dim);
  }
  r.i(4);
  for (int k = 0; k < 4; k++) r.p(q[k]);
  for (int k = 0; k < 2; k++) r.p(qa[k]).p(qb[k]);
  r.sep();

  Point<3> bmin, bmax;
  mesh.GetBox(bmin, bmax);
  r.p(bmin).p(bmax);
  mesh.GetBox(bmin, bmax, 2);
  r.p(bmin).p(bmax);
  mesh.GetBox(bmin, bmax, SURFACEPOINT);
  r.p(bmin).p(bmax);
  auto &lh = mesh.GetLocalH(1);
  if (lh) {
    r.i(1);
    DumpTree(*lh, r);
  } else
    r.i(0);
  for (int k = 0; k < 4; k++) r.d(mesh.GetH(q[k]));
  // Mesh::GetMinH is not exported from libnglib; this is its body
  for (int k = 0; k < 2; k++) {
    double h = hglob;
    if (lh) {
      double hl = lh->GetMinH(qa[k], qb[k]);
      if (hl < h) h = hl;
    }
    r.d(h);
  }
}

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output file>\n", argv[0]);
    return 1;
  }
  out = std::fopen(argv[1], "w");
  static std::ostringstream sink;
  ngcore::testout = &sink;
  for (int k = 0; k < 150; k++) TreeCase();
  stress = true;
  for (int k = 0; k < 4; k++) TreeCase();
  stress = false;
  for (int k = 0; k < 150; k++) MeshCase(k);
  std::fclose(out);
  return 0;
}
