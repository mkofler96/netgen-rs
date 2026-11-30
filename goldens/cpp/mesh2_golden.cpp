// Golden-data generator for advancing front surface meshing
// (crates/meshing/src/meshing2.rs).
//
// For each case: a closed polygon in the plane z = 0 (outer boundary
// counter-clockwise, holes clockwise) is saved as <case>.vol with its
// boundary as segments, reloaded, and meshed by Meshing2 with a plane
// geometry: the mesh size tree spans the bounding box (grading 0.3) and is
// restricted to the segment lengths at the segment midpoints, then
// GenerateMesh runs with maxh. <case>.out.vol is the result and <case>.txt
// the return code. <case>.<op>.vol is the mesh after one MeshOptimize2d step
// on face 1 and Compress, <case>.opt.vol after OptimizeSurface. Linked against netgen's object files, since most of the
// mesher is not exported from libnglib.

#include <mystdlib.h>
#include <meshing.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace netgen;

static std::string outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static std::string SaveString(const Mesh &m) {
  std::ostringstream os;
  m.Save(os);
  return os.str();
}

static uint64_t state = 0x3c6ef372fe94f82bULL;
static double rnd() {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return double(state >> 11) / double(1ULL << 53) * 2.0 - 1.0;
}

// The plane z = 0 as face 1: normal +z, projection drops z.
class PlaneGeometry : public NetgenGeometry {
public:
  Vec<3> GetNormal(int, const Point<3> &, const PointGeomInfo *) const override { return Vec<3>(0, 0, 1); }
  bool ProjectPointGI(int, Point<3> &p, PointGeomInfo &gi) const override {
    p(2) = 0;
    gi.u = p(0);
    gi.v = p(1);
    return true;
  }
  void PointBetween(const Point<3> &p1, const Point<3> &p2, double secpoint, int, const PointGeomInfo &gi1,
                    const PointGeomInfo &gi2, Point<3> &newp, PointGeomInfo &newgi) const override {
    newp = p1 + secpoint * (p2 - p1);
    newgi.trignum = gi1.trignum;
    newgi.u = gi1.u + secpoint * (gi2.u - gi1.u);
    newgi.v = gi1.v + secpoint * (gi2.v - gi1.v);
    if (!ProjectPointGI(1, newp, newgi)) newgi = ProjectPoint(1, newp);
  }
  PointGeomInfo ProjectPoint(int, Point<3> &p) const override {
    p(2) = 0;
    PointGeomInfo gi;
    gi.trignum = 1;
    gi.u = p(0);
    gi.v = p(1);
    return gi;
  }
};

struct Loop {
  std::vector<Point<3>> corners; // the polygon
  int nsub;                      // subdivisions per edge
};

// Loads <name>.vol and meshes it as described above; the mesh gets the plane
// geometry, for the optimizers.
static int MeshFace(const std::string &name, Mesh &mesh, double maxh, bool quad = false) {
  {
    std::ifstream f(outdir + "/" + name + ".vol");
    mesh.Load(f);
  }
  auto geo = make_shared<PlaneGeometry>();
  mesh.SetGeometry(geo);
  Point<3> pmin, pmax;
  mesh.GetBox(pmin, pmax);
  Vec<3> diag = pmax - pmin;
  double d = diag.Length();
  pmin -= Vec<3>(0.1 * d, 0.1 * d, 0.1 * d);
  pmax += Vec<3>(0.1 * d, 0.1 * d, 0.1 * d);
  mesh.SetLocalH(pmin, pmax, 0.3);
  for (auto &seg : mesh.LineSegments())
    mesh.RestrictLocalH(Center(mesh[seg[0]], mesh[seg[1]]), Dist(mesh[seg[0]], mesh[seg[1]]));

  MeshingParameters mp;
  mp.quad = quad;
  Meshing2 meshing(*geo, mp, Box<3>(pmin, pmax));
  for (PointIndex pi : mesh.Points().Range()) meshing.AddPoint(mesh[pi], pi);
  PointGeomInfo gi;
  gi.trignum = 1;
  for (auto &seg : mesh.LineSegments()) meshing.AddBoundaryElement(seg[0], seg[1], gi, gi);
  return meshing.GenerateMesh(mesh, mp, maxh, 1);
}

static void RunCase(const std::string &name, const std::vector<Loop> &loops, double maxh, double jitter = 0) {
  {
    Mesh m;
    m.AddFaceDescriptor(FaceRegion(1, 1, 0, 0));
    m.AddEdgeDescriptor(EdgeRegion());
    for (auto &loop : loops) {
      PointIndex first = m.Points().Range().Next();
      int n = int(loop.corners.size());
      for (int c = 0; c < n; c++) {
        const Point<3> &a = loop.corners[c];
        const Point<3> &b = loop.corners[(c + 1) % n];
        for (int k = 0; k < loop.nsub; k++) {
          double t = double(k) / loop.nsub;
          Point<3> p = a + t * (b - a);
          if (k > 0 && jitter > 0) {
            Vec<3> d = b - a;
            Vec<3> nrm(-d(1), d(0), 0);
            p += (jitter * rnd() / loop.nsub) * nrm;
          }
          m.AddPoint(p);
        }
      }
      int np = n * loop.nsub;
      for (int i = 0; i < np; i++) {
        Segment seg;
        seg[0] = first + i;
        seg[1] = first + (i + 1) % np;
        seg.SetIndex(EdgeRegionIndex::FromNr1(1));
        m.AddSegment(seg);
      }
    }
    WriteFile(name + ".vol", SaveString(m));
  }

  {
    Mesh mesh;
    int res = MeshFace(name, mesh, maxh);
    WriteFile(name + ".out.vol", SaveString(mesh));
    WriteFile(name + ".txt", std::to_string(res) + "\n");
    std::printf("%s: %d points, %d trigs, result %d\n", name.c_str(), int(mesh.GetNP()), int(mesh.GetNSE()), res);
  }
  // one optimization step after meshing (s/S = topological/metric edge
  // swapping, m = smoothing, c = combining), then Compress
  const std::map<char, std::string> opname = {{'s', "swap"}, {'S', "swapmetric"}, {'m', "smooth"}, {'c', "combine"}};
  for (char op : std::string("sSmc")) {
    Mesh mesh;
    MeshFace(name, mesh, maxh);
    MeshingParameters mp;
    MeshOptimize2d opt(mesh);
    opt.SetFaceIndex(FaceRegionIndex::FromNr1(1));
    opt.SetMetricWeight(mp.elsizeweight);
    switch (op) {
    case 's': opt.EdgeSwapping(0); break;
    case 'S': opt.EdgeSwapping(1); break;
    case 'm': opt.ImproveMesh(mp); break;
    case 'c': opt.CombineImprove(); break;
    }
    mesh.Compress();
    WriteFile(name + "." + opname.at(op) + ".vol", SaveString(mesh));
  }
  {
    Mesh mesh;
    MeshFace(name, mesh, maxh);
    MeshingParameters mp;
    mesh.GetGeometry()->OptimizeSurface(mesh, mp);
    WriteFile(name + ".opt.vol", SaveString(mesh));
  }

  // the same with mp.quad: quad-dominated meshing, each optimization step
  // and OptimizeSurface on it
  {
    Mesh mesh;
    int res = MeshFace(name, mesh, maxh, true);
    WriteFile(name + ".quad.out.vol", SaveString(mesh));
    WriteFile(name + ".quad.txt", std::to_string(res) + "\n");
    int nq = 0;
    for (auto sel : mesh.SurfaceElements()) nq += sel.GetNP() == 4;
    std::printf("%s quad: %d points, %d elements (%d quads), result %d\n", name.c_str(), int(mesh.GetNP()),
                int(mesh.GetNSE()), nq, res);
  }
  for (char op : std::string("sSmc")) {
    Mesh mesh;
    MeshFace(name, mesh, maxh, true);
    MeshingParameters mp;
    mp.quad = true;
    MeshOptimize2d opt(mesh);
    opt.SetFaceIndex(FaceRegionIndex::FromNr1(1));
    opt.SetMetricWeight(mp.elsizeweight);
    switch (op) {
    case 's': opt.EdgeSwapping(0); break;
    case 'S': opt.EdgeSwapping(1); break;
    case 'm': opt.ImproveMesh(mp); break;
    case 'c': opt.CombineImprove(); break;
    }
    mesh.Compress();
    WriteFile(name + ".quad." + opname.at(op) + ".vol", SaveString(mesh));
  }
  {
    Mesh mesh;
    MeshFace(name, mesh, maxh, true);
    MeshingParameters mp;
    mp.quad = true;
    mesh.GetGeometry()->OptimizeSurface(mesh, mp);
    WriteFile(name + ".quad.opt.vol", SaveString(mesh));
  }
}

static std::vector<Point<3>> Rect(double x0, double y0, double x1, double y1, bool ccw = true) {
  std::vector<Point<3>> c = {{x0, y0, 0}, {x1, y0, 0}, {x1, y1, 0}, {x0, y1, 0}};
  if (!ccw) std::reverse(c.begin(), c.end());
  return c;
}

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[1];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  RunCase("square2", {{Rect(0, 0, 1, 1), 2}}, 0.5);
  RunCase("square4", {{Rect(0, 0, 1, 1), 4}}, 0.25);
  RunCase("square10", {{Rect(0, 0, 1, 1), 10}}, 0.1);
  RunCase("rect", {{Rect(0, 0, 3, 1), 6}}, 0.5);
  RunCase("graded", {{Rect(0, 0, 2, 1), 2}}, 0.15);
  RunCase("lshape", {{{{0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0}}, 4}}, 0.25);
  RunCase("hole", {{Rect(0, 0, 3, 3), 6}, {Rect(1, 1, 2, 2, false), 3}}, 0.5);
  {
    // regular 24-gon from integer-exact corners of a scaled grid walk
    std::vector<Point<3>> c;
    for (int i = 0; i < 24; i++) {
      double a = 2 * M_PI * i / 24;
      c.push_back(Point<3>(std::cos(a), std::sin(a), 0));
    }
    RunCase("circle", {{c, 1}}, 0.3);
  }
  RunCase("square8_jitter", {{Rect(0, 0, 1, 1), 8}}, 0.15, 0.3);
  return 0;
}
