// Golden-data generator for advancing front volume meshing
// (crates/meshing/src/meshing3.rs).
//
// For each case: a closed surface mesh is built and saved as <case>.vol; then,
// like one tet-meshing pass of MeshDomain, CalcLocalH(0.3) and Meshing3 with
// the tet rules (giveuptol 25, sloppy 5) mesh it. <case>.out.vol is the result
// and <case>.txt the return code. <case>.del.out.vol is the mesh after
// Delaunay meshing as in MeshDomain. For both results, <case>.<src>.<op>.vol
// is the mesh after one volume optimization step (combine = CombineImprove
// with OPT_REST, split = SplitImprove, split2 = SplitImprove2,
// swap = SwapImprove, swap2 = SwapImprove2, smooth = ImproveMesh) and <case>.<src>.optvol.vol after
// OptimizeVolume with the default parameters, each from a freshly loaded mesh
// with CalcLocalH(0.3); only for results without open faces, since there
// SwapImprove can meet unclosed edge rings and read points[INVALID]
// (undefined behaviour upstream). Every surface mesh also goes through
// MeshVolume and OptimizeVolume (RunVolume), as do two-domain meshes
// (<name>.md.vol). Linked against netgen's object files, since most of
// the mesher is not exported from libnglib.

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

namespace netgen {
extern const char *tetrules[];
} // namespace netgen

using namespace netgen;

static uint64_t state = 0xbb67ae8584caa73bULL;
static uint64_t next_u64() {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return state;
}
static double rnd() { return double(next_u64() >> 11) / double(1ULL << 53) * 2.0 - 1.0; }

static std::string outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

struct SurfMesh {
  std::vector<Point<3>> pts;
  std::vector<std::array<int, 3>> trigs; // 0-based, outward oriented
};

// a box [0,a]x[0,b]x[0,c] with n subdivisions per edge
static SurfMesh BoxSurface(double a, double b, double c, int n, double jitter) {
  SurfMesh s;
  std::map<std::array<long, 3>, int> index;
  auto pt = [&](int i, int j, int k) {
    std::array<long, 3> key{i, j, k};
    auto it = index.find(key);
    if (it != index.end()) return it->second;
    Point<3> p(a * i / n, b * j / n, c * k / n);
    bool inner_x = i > 0 && i < n, inner_y = j > 0 && j < n, inner_z = k > 0 && k < n;
    // jitter within the face only
    if (jitter > 0) {
      if (inner_x) p(0) += jitter * a / n * rnd();
      if (inner_y) p(1) += jitter * b / n * rnd();
      if (inner_z) p(2) += jitter * c / n * rnd();
    }
    s.pts.push_back(p);
    index[key] = int(s.pts.size()) - 1;
    return int(s.pts.size()) - 1;
  };
  // each face: a grid of quads, two triangles each, normal outward
  for (int f = 0; f < 6; f++) {
    int axis = f / 2;
    bool high = f % 2;
    for (int u = 0; u < n; u++)
      for (int v = 0; v < n; v++) {
        auto P = [&](int du, int dv) {
          int c3[3];
          int a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
          c3[axis] = high ? n : 0;
          c3[a1] = u + du;
          c3[a2] = v + dv;
          return pt(c3[0], c3[1], c3[2]);
        };
        int p00 = P(0, 0), p10 = P(1, 0), p11 = P(1, 1), p01 = P(0, 1);
        bool diag = (u + v) % 2;
        std::array<int, 3> t1, t2;
        if (!diag) {
          t1 = {p00, p10, p11};
          t2 = {p00, p11, p01};
        } else {
          t1 = {p00, p10, p01};
          t2 = {p10, p11, p01};
        }
        // (a1, a2, axis) is right-handed: these are outward for the high face
        if (!high) {
          std::swap(t1[1], t1[2]);
          std::swap(t2[1], t2[2]);
        }
        s.trigs.push_back(t1);
        s.trigs.push_back(t2);
      }
  }
  return s;
}

static SurfMesh Icosphere(double r, int level, double jitter) {
  SurfMesh s;
  double t = (1.0 + std::sqrt(5.0)) / 2.0;
  double v[12][3] = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0}, {0, -1, t}, {0, 1, t},
                     {0, -1, -t}, {0, 1, -t}, {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
  for (auto &p : v) {
    double l = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    s.pts.push_back(Point<3>(r * p[0] / l, r * p[1] / l, r * p[2] / l));
  }
  s.trigs = {{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
             {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8},
             {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
  for (int l = 0; l < level; l++) {
    std::map<std::pair<int, int>, int> mid;
    auto m = [&](int a, int b) {
      auto key = std::make_pair(std::min(a, b), std::max(a, b));
      auto it = mid.find(key);
      if (it != mid.end()) return it->second;
      Point<3> p = Center(s.pts[a], s.pts[b]);
      double len = std::sqrt(p(0) * p(0) + p(1) * p(1) + p(2) * p(2));
      s.pts.push_back(Point<3>(r * p(0) / len, r * p(1) / len, r * p(2) / len));
      mid[key] = int(s.pts.size()) - 1;
      return int(s.pts.size()) - 1;
    };
    std::vector<std::array<int, 3>> nt;
    for (auto &tr : s.trigs) {
      int a = m(tr[0], tr[1]), b = m(tr[1], tr[2]), c = m(tr[2], tr[0]);
      nt.push_back({tr[0], a, c});
      nt.push_back({tr[1], b, a});
      nt.push_back({tr[2], c, b});
      nt.push_back({a, b, c});
    }
    s.trigs = nt;
  }
  if (jitter > 0)
    for (auto &p : s.pts) {
      double f = 1 + jitter * rnd();
      p = Point<3>(f * p(0), f * p(1), f * p(2));
    }
  return s;
}

static std::string SaveString(const Mesh &m) {
  std::ostringstream os;
  m.Save(os);
  return os.str();
}

// Delaunay as in MeshDomain: open elements of domain 1, Meshing3::Delaunay,
// domain index on the new tets, open elements again.
static int RunDelaunay(const std::string &name) {
  Mesh mesh;
  {
    std::ifstream f(outdir + "/" + name + ".vol");
    mesh.Load(f);
  }
  mesh.CalcLocalH(0.3);
  MeshingParameters mp;
  mesh.CalcSurfacesOfNode();
  mesh.FindOpenElements(1);
  Meshing3 meshing(tetrules);
  for (PointIndex pi : mesh.Points().Range()) meshing.AddPoint(mesh[pi], pi);
  for (int i = 1; i <= mesh.GetNOpenElements(); i++) meshing.AddBoundaryElement(mesh.OpenElement(i));
  int oldne = mesh.GetNE();
  meshing.Delaunay(mesh, 1, mp);
  for (ElementIndex ei : mesh.VolumeElements().Range().Modify(oldne, 0))
    mesh.VolumeElement(ei).SetIndex(VolumeRegionIndex::FromNr1(1));
  mesh.FindOpenElements(1);
  WriteFile(name + ".del.out.vol", SaveString(mesh));
  WriteFile(name + ".del.txt", std::to_string(mesh.GetNOpenElements()) + "\n");
  std::printf("%s delaunay: %d points, %d tets, %d open\n", name.c_str(), int(mesh.GetNP()), int(mesh.GetNE()),
              int(mesh.GetNOpenElements()));
  return mesh.GetNOpenElements();
}

static void LoadForOpt(Mesh &mesh, const std::string &file) {
  std::ifstream f(outdir + "/" + file);
  mesh.Load(f);
  mesh.CalcLocalH(0.3);
  mesh.CalcSurfacesOfNode();
}

static void RunOpt(const std::string &name, const std::string &src) {
  const std::string file = name + "." + src + ".vol";
  MeshingParameters mp;
  const std::map<char, std::string> opname = {{'c', "combine"}, {'d', "split"}, {'D', "split2"},
                                              {'s', "swap"},    {'t', "swap2"}, {'m', "smooth"},
                                              {'j', "jacobian"}, {'w', "jacobianworst"}};
  for (char op : std::string("cdDstmjw")) {
    Mesh mesh;
    LoadForOpt(mesh, file);
    MeshOptimize3d opt(mesh, mp, op == 'c' ? OPT_REST : OPT_QUALITY);
    switch (op) {
    case 'c': opt.CombineImprove(); break;
    case 'd': opt.SplitImprove(); break;
    case 'D': opt.SplitImprove2(); break;
    case 's': opt.SwapImprove(); break;
    case 't': opt.SwapImprove2(); break;
    case 'm': opt.ImproveMesh(); break;
    case 'j': mesh.ImproveMeshJacobian(mp); break;
    case 'w': mesh.ImproveMeshJacobian(mp, OPT_WORSTCASE); break;
    }
    WriteFile(name + "." + src + "." + opname.at(op) + ".vol", SaveString(mesh));
  }
  Mesh mesh;
  LoadForOpt(mesh, file);
  // OptimizeVolume runs on mp.nthreads threads by default, and the result
  // then varies from run to run (a race upstream); serial is reproducible.
  mp.parallel_meshing = false;
  OptimizeVolume(mp, mesh);
  WriteFile(name + "." + src + ".optvol.vol", SaveString(mesh));
  {
    // OptimizeVolume with Jacobian smoothing steps
    Mesh meshj;
    LoadForOpt(meshj, file);
    MeshingParameters mpj;
    mpj.parallel_meshing = false;
    mpj.optimize3d = "cmdjmj";
    OptimizeVolume(mpj, meshj);
    WriteFile(name + "." + src + ".optvolj.vol", SaveString(meshj));
  }
  std::printf("%s.%s optimized: %d points, %d tets\n", name.c_str(), src.c_str(), int(mesh.GetNP()), int(mesh.GetNE()));
}

// MeshVolume on <base>.vol: <base>.vol3d.vol and the result code in
// <base>.vol3d.txt, then OptimizeVolume (serial) in <base>.vol3dopt.vol.
// Without Delaunay (advancing front only) the outputs are named
// <base>.nodel.*.
static void RunVolume(const std::string &base, bool delaunay = true) {
  Mesh mesh;
  {
    std::ifstream f(outdir + "/" + base + ".vol");
    mesh.Load(f);
  }
  const std::string out = delaunay ? base : base + ".nodel";
  MeshingParameters mp;
  mp.delaunay = delaunay;
  int res = MeshVolume(mp, mesh);
  WriteFile(out + ".vol3d.vol", SaveString(mesh));
  WriteFile(out + ".vol3d.txt", std::to_string(res) + "\n");
  mp.parallel_meshing = false;
  OptimizeVolume(mp, mesh);
  WriteFile(out + ".vol3dopt.vol", SaveString(mesh));
  // Jacobian smoothing of the result (non-tets have no integration points:
  // their points stay)
  mesh.ImproveMeshJacobian(mp);
  WriteFile(out + ".vol3djac.vol", SaveString(mesh));
  std::printf("%s volume: result %d, %d points, %d tets\n", out.c_str(), res, int(mesh.GetNP()), int(mesh.GetNE()));
}

// Two boxes [0,1]^3 and [1,2]x[0,1]^2 with n subdivisions per unit, sharing
// the face x = 1: face descriptor 1 is box 1's outside, 2 the shared face
// (domain 1 inside, 2 outside), 3 box 2's outside. Saved as <name>.md.vol.
static void RunTwoBoxes(const std::string &name, int n, double jitter) {
  std::vector<Point<3>> pts;
  std::map<std::array<long, 3>, int> index;
  auto pt = [&](int i, int j, int k) {
    std::array<long, 3> key{i, j, k};
    auto it = index.find(key);
    if (it != index.end()) return it->second;
    Point<3> p(double(i) / n, double(j) / n, double(k) / n);
    if (jitter > 0) {
      if (i % n) p(0) += jitter / n * rnd();
      if (j % n) p(1) += jitter / n * rnd();
      if (k % n) p(2) += jitter / n * rnd();
    }
    pts.push_back(p);
    index[key] = int(pts.size()) - 1;
    return int(pts.size()) - 1;
  };
  std::vector<std::pair<std::array<int, 3>, int>> trigs;
  for (int box = 0; box < 2; box++)
    for (int f = 0; f < 6; f++) {
      int axis = f / 2;
      bool high = f % 2;
      if (box == 1 && axis == 0 && !high) continue; // shared face, from box 0
      int fd = box == 0 ? ((axis == 0 && high) ? 2 : 1) : 3;
      for (int u = 0; u < n; u++)
        for (int v = 0; v < n; v++) {
          auto P = [&](int du, int dv) {
            int c3[3];
            int a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
            c3[axis] = high ? n : 0;
            c3[a1] = u + du;
            c3[a2] = v + dv;
            c3[0] += box * n;
            return pt(c3[0], c3[1], c3[2]);
          };
          int p00 = P(0, 0), p10 = P(1, 0), p11 = P(1, 1), p01 = P(0, 1);
          std::array<int, 3> t1, t2;
          if ((u + v) % 2 == 0) {
            t1 = {p00, p10, p11};
            t2 = {p00, p11, p01};
          } else {
            t1 = {p00, p10, p01};
            t2 = {p10, p11, p01};
          }
          if (!high) {
            std::swap(t1[1], t1[2]);
            std::swap(t2[1], t2[2]);
          }
          trigs.push_back({t1, fd});
          trigs.push_back({t2, fd});
        }
    }
  Mesh m;
  for (auto &p : pts) m.AddPoint(p);
  m.AddFaceDescriptor(FaceRegion(1, 1, 0, 0));
  m.AddFaceDescriptor(FaceRegion(2, 1, 2, 0));
  m.AddFaceDescriptor(FaceRegion(3, 2, 0, 0));
  for (auto &[t, fd] : trigs) {
    Element2d el(PointIndex::FromNr0(t[0]), PointIndex::FromNr0(t[1]), PointIndex::FromNr0(t[2]));
    el.SetIndex(FaceRegionIndex::FromNr1(fd));
    m.AddSurfaceElement(el);
  }
  WriteFile(name + ".md.vol", SaveString(m));
  RunVolume(name + ".md");
}

// The box surface of BoxSurface(1, 1, 1, n, 0) with quads instead of
// triangle pairs on the faces with axis in `quad_axes`; saved as
// <name>.quads.vol and run through MeshVolume (CloseOpenQuads). Upstream
// gives up on these ("mesh has still open quads") without adding elements.
static void RunQuadBox(const std::string &name, int n, std::vector<int> quad_axes) {
  SurfMesh tri = BoxSurface(1, 1, 1, n, 0);
  Mesh m;
  for (auto &p : tri.pts) m.AddPoint(p);
  m.AddFaceDescriptor(FaceRegion(1, 1, 0, 0));
  // BoxSurface emits two triangles per grid cell, face by face
  for (size_t t = 0; t < tri.trigs.size(); t += 2) {
    int axis = int(t / (2 * n * n)) / 2;
    auto &t1 = tri.trigs[t], &t2 = tri.trigs[t + 1];
    bool quad = std::find(quad_axes.begin(), quad_axes.end(), axis) != quad_axes.end();
    if (!quad) {
      for (auto *tt : {&t1, &t2}) {
        Element2d el(PointIndex::FromNr0((*tt)[0]), PointIndex::FromNr0((*tt)[1]), PointIndex::FromNr0((*tt)[2]));
        el.SetIndex(FaceRegionIndex::FromNr1(1));
        m.AddSurfaceElement(el);
      }
      continue;
    }
    // the cell's corners in the orientation of t1: a = t1's own corner,
    // b = t2's; t1 = (a, x, y) gives the quad (a, x, b, y)
    auto in = [](const std::array<int, 3> &t, int p) { return t[0] == p || t[1] == p || t[2] == p; };
    int ia = 0;
    while (in(t2, t1[ia])) ia++;
    int b = 0;
    for (int p : t2)
      if (!in(t1, p)) b = p;
    std::array<int, 4> q = {t1[ia], t1[(ia + 1) % 3], b, t1[(ia + 2) % 3]};
    Element2d el(QUAD);
    for (int k = 0; k < 4; k++) el[k] = PointIndex::FromNr0(q[k]);
    el.SetIndex(FaceRegionIndex::FromNr1(1));
    m.AddSurfaceElement(el);
  }
  WriteFile(name + ".quads.vol", SaveString(m));
  RunVolume(name + ".quads");
}

// <name>.out.vol made second order by hand (edge midpoints, inner ones
// shifted so that the elements are curved) in <name>.tet10.vol, then
// ImproveMeshJacobian without a mesh-size function in
// <name>.tet10.jacobian.vol.
static void RunTet10(const std::string &name) {
  Mesh mesh;
  {
    std::ifstream f(outdir + "/" + name + ".out.vol");
    mesh.Load(f);
  }
  std::map<std::pair<int, int>, PointIndex> mid;
  static const int edges[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
  int count = 0;
  std::vector<Element> els;
  for (ElementIndex ei : mesh.VolumeElements().Range()) {
    Element el(mesh[ei]);
    Element el10(TET10);
    for (int k = 0; k < 4; k++) el10[k] = el[k];
    for (int e = 0; e < 6; e++) {
      PointIndex a = el[edges[e][0]], b = el[edges[e][1]];
      auto key = std::make_pair(int(min2(a, b) - IndexBASE<PointIndex>()), int(max2(a, b) - IndexBASE<PointIndex>()));
      auto it = mid.find(key);
      if (it == mid.end()) {
        Point<3> pm = Center(mesh[a], mesh[b]);
        bool inner = mesh[a].Type() == INNERPOINT || mesh[b].Type() == INNERPOINT;
        if (inner) {
          count++;
          pm(0) += 0.001 * ((count * 7) % 5 - 2);
          pm(1) += 0.001 * ((count * 3) % 5 - 2);
          pm(2) += 0.001 * ((count * 11) % 5 - 2);
        }
        PointIndex pi = mesh.AddPoint(pm, 1, inner ? INNERPOINT : SURFACEPOINT);
        it = mid.emplace(key, pi).first;
      }
      el10[4 + e] = it->second;
    }
    el10.SetIndex(el.GetIndex());
    els.push_back(el10);
  }
  mesh.ClearVolumeElements();
  for (auto &el : els) mesh.AddVolumeElement(el);
  WriteFile(name + ".tet10.vol", SaveString(mesh));
  // reloaded, so that both sides start from the file's coordinates and
  // point types
  {
    std::ifstream f(outdir + "/" + name + ".tet10.vol");
    Mesh loaded;
    loaded.Load(f);
    MeshingParameters mp;
    loaded.ImproveMeshJacobian(mp);
    WriteFile(name + ".tet10.jacobian.vol", SaveString(loaded));
    std::printf("%s tet10: %d points, %d elements\n", name.c_str(), int(loaded.GetNP()), int(loaded.GetNE()));
  }
}

static void RunCase(const std::string &name, const SurfMesh &s) {
  // surface mesh, saved and reloaded so both sides start from the file
  {
    Mesh m;
    for (auto &p : s.pts) m.AddPoint(p);
    m.AddFaceDescriptor(FaceRegion(1, 1, 0, 0));
    for (auto &t : s.trigs) {
      Element2d el(PointIndex::FromNr0(t[0]), PointIndex::FromNr0(t[1]), PointIndex::FromNr0(t[2]));
      el.SetIndex(FaceRegionIndex::FromNr1(1));
      m.AddSurfaceElement(el);
    }
    WriteFile(name + ".vol", SaveString(m));
  }
  Mesh mesh;
  {
    std::ifstream f(outdir + "/" + name + ".vol");
    mesh.Load(f);
  }
  mesh.CalcLocalH(0.3);

  MeshingParameters mp;
  mp.giveuptol = 25;
  mp.sloppy = 5;
  Meshing3 meshing(tetrules);
  for (PointIndex pi : mesh.Points().Range()) meshing.AddPoint(mesh[pi], pi);
  for (auto sel : mesh.SurfaceElements()) meshing.AddBoundaryElement(sel);
  int res = meshing.GenerateMesh(mesh, mp);

  WriteFile(name + ".out.vol", SaveString(mesh));
  WriteFile(name + ".txt", std::to_string(res) + "\n");
  std::printf("%s: %d points, %d tets, result %d\n", name.c_str(), int(mesh.GetNP()), int(mesh.GetNE()), res);
  int del_open = RunDelaunay(name);
  if (res == 0) RunOpt(name, "out");
  if (del_open == 0) RunOpt(name, "del.out");
  RunVolume(name);
  RunVolume(name, false);
}

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[1];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  RunCase("cube1", BoxSurface(1, 1, 1, 1, 0));
  RunCase("cube2", BoxSurface(1, 1, 1, 2, 0));
  RunCase("cube4", BoxSurface(1, 1, 1, 4, 0));
  RunCase("cube6", BoxSurface(1, 1, 1, 6, 0));
  RunCase("box_flat", BoxSurface(3, 1, 0.5, 4, 0));
  RunCase("cube5_jitter", BoxSurface(1, 1, 1, 5, 0.2));
  RunCase("sphere1", Icosphere(1, 1, 0));
  RunCase("sphere2", Icosphere(2, 2, 0));
  RunCase("sphere2_jitter", Icosphere(1, 2, 0.03));
  RunTwoBoxes("twoboxes2", 2, 0);
  RunTwoBoxes("twoboxes4_jitter", 4, 0.2);
  RunQuadBox("cube2", 2, {2});
  RunQuadBox("cube3", 3, {0, 1, 2});
  RunTet10("cube4");
  RunTet10("sphere2_jitter");
  return 0;
}
