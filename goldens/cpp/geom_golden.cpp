// Golden-data generator for the generic geometry pipeline
// (crates/meshing/src/basegeom.rs).
//
// A box geometry (8 vertices, 12 straight edges, 6 planar faces, one solid)
// implements netgen's geometry interface; NetgenGeometry::GenerateMesh
// meshes it. The test geometry itself is a fixture (mirrored in
// crates/meshing/tests/geom_golden.rs), the pipeline is netgen's:
// <case>.edges.vol after the edge step, <case>.surf.vol after surface
// meshing and optimization, <case>.vol after volume meshing and
// optimization, <case>.txt the return code. Linked against netgen's object
// files, since most of the mesher is not exported from libnglib.

#include <mystdlib.h>
#include <meshing.hpp>
#include <meshing/boundarylayer.hpp>

#include <array>
#include <cstdio>
#include <fstream>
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

class TVertex : public GeometryVertex {
public:
  Point<3> p;
  explicit TVertex(Point<3> ap) : p(ap) {}
  Point<3> GetPoint() const override { return p; }
};

class TLine : public GeometryEdge {
public:
  Point<3> p0, p1;
  TLine(TVertex &a, TVertex &b) : GeometryEdge(a, b), p0(a.p), p1(b.p) {}
  double GetLength() const override { return Dist(p0, p1); }
  Point<3> GetCenter() const override { return Center(p0, p1); }
  Point<3> GetPoint(double t) const override { return p0 + t * (p1 - p0); }
  double CalcStep(double, double) const override { return 1.0; }
  void ProjectPoint(Point<3> &p, EdgePointGeomInfo *gi) const override {
    Vec<3> d = p1 - p0;
    double t = (p - p0) * d / d.Length2();
    t = std::clamp(t, 0.0, 1.0);
    p = p0 + t * d;
    if (gi) gi->dist = t;
  }
  Vec<3> GetTangent(double) const override { return p1 - p0; }
};

class TPlane : public GeometryFace {
public:
  Point<3> o;
  Vec<3> ex, ey, n;
  // a bump of this height in the normal direction, zero on the boundary
  double bump = 0, lu = 1, lv = 1;
  double Bump(double u, double v) const { return bump * 16 * u * (lu - u) * v * (lv - v) / (lu * lu * lv * lv); }
  std::vector<std::pair<int, bool>> loop; // edge number, reversed
  Box<3> box;

  Point<3> GetCenter() const override { return box.Center(); }
  size_t GetNBoundaries() const override { return 1; }
  Array<Segment> GetBoundary(const Mesh &mesh) const override {
    Array<Segment> segs;
    for (auto [e, rev] : loop) {
      std::vector<Segment> es;
      for (auto &seg : mesh.LineSegments())
        if (mesh.GetEdgeDescriptor(seg.GetIndex()).EdgeNr() == e + 1) es.push_back(seg);
      if (rev) {
        std::reverse(es.begin(), es.end());
        for (auto &s : es) {
          std::swap(s[0], s[1]);
          std::swap(s.EPGeomInfo(0), s.EPGeomInfo(1));
        }
      }
      for (auto &s : es) {
        for (int j = 0; j < 2; j++) {
          Vec<3> d = mesh[s[j]] - o;
          s.GeomInfo(j).trignum = nr + 1;
          s.GeomInfo(j).u = d * ex;
          s.GeomInfo(j).v = d * ey;
        }
        segs.Append(s);
      }
    }
    return segs;
  }
  PointGeomInfo Project(Point<3> &p) const override {
    PointGeomInfo gi;
    ProjectPointGI(p, gi);
    return gi;
  }
  bool ProjectPointGI(Point<3> &p, PointGeomInfo &gi) const override {
    Vec<3> d = p - o;
    gi.trignum = nr + 1;
    gi.u = d * ex;
    gi.v = d * ey;
    p = o + gi.u * ex + gi.v * ey + Bump(gi.u, gi.v) * n;
    return true;
  }
  Point<3> GetPoint(const PointGeomInfo &gi) const override {
    return o + gi.u * ex + gi.v * ey + Bump(gi.u, gi.v) * n;
  }
  void CalcEdgePointGI(const GeometryEdge &, double, EdgePointGeomInfo &) const override {}
  Box<3> GetBoundingBox() const override { return box; }
  double GetCurvature(const PointGeomInfo &) const override { return 0; }
  void RestrictH(Mesh &, const MeshingParameters &) const override {}
  Vec<3> GetNormal(const Point<3> &, const PointGeomInfo *) const override { return n; }
};

class TBox : public NetgenGeometry {
public:
  bool occ = false;
  // GEOM_OCC: surface elements saved with parameters, close surfaces filled
  // with prisms in MeshVolume
  Mesh::GEOM_TYPE GetGeomType() const override { return occ ? Mesh::GEOM_OCC : Mesh::NO_GEOM; }

  TBox(double x0, double y0, double z0, double x1, double y1, double z1, bool px = false, bool py = false,
       bool cs = false, double bump_top = 0)
      : occ(cs) {
    double xs[2] = {x0, x1}, ys[2] = {y0, y1}, zs[2] = {z0, z1};
    for (int k = 0; k < 2; k++)
      for (int j = 0; j < 2; j++)
        for (int i = 0; i < 2; i++) vertices.Append(make_unique<TVertex>(Point<3>(xs[i], ys[j], zs[k])));
    auto v = [&](int i, int j, int k) { return i + 2 * j + 4 * k; };
    std::vector<std::array<int, 2>> ev;
    for (int k = 0; k < 2; k++)
      for (int j = 0; j < 2; j++) ev.push_back({v(0, j, k), v(1, j, k)});
    for (int k = 0; k < 2; k++)
      for (int i = 0; i < 2; i++) ev.push_back({v(i, 0, k), v(i, 1, k)});
    for (int j = 0; j < 2; j++)
      for (int i = 0; i < 2; i++) ev.push_back({v(i, j, 0), v(i, j, 1)});
    for (auto &e : ev)
      edges.Append(make_unique<TLine>(static_cast<TVertex &>(*vertices[e[0]]), static_cast<TVertex &>(*vertices[e[1]])));
    std::vector<std::array<int, 4>> fc = {
        {v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(0, 1, 0)}, {v(1, 0, 0), v(1, 1, 0), v(1, 1, 1), v(1, 0, 1)},
        {v(0, 0, 0), v(1, 0, 0), v(1, 0, 1), v(0, 0, 1)}, {v(0, 1, 0), v(0, 1, 1), v(1, 1, 1), v(1, 1, 0)},
        {v(0, 0, 0), v(0, 1, 0), v(1, 1, 0), v(1, 0, 0)}, {v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)}};
    for (auto &c : fc) {
      auto f = make_unique<TPlane>();
      auto P = [&](int i) { return static_cast<TVertex &>(*vertices[c[i]]).p; };
      f->o = P(0);
      f->ex = P(1) - P(0);
      f->ex.Normalize();
      f->n = Cross(P(1) - P(0), P(3) - P(0));
      f->n.Normalize();
      f->ey = Cross(f->n, f->ex);
      f->box = Box<3>(P(0), P(2));
      f->lu = Dist(P(1), P(0));
      f->lv = Dist(P(3), P(0));
      if (faces.Size() == 5) f->bump = bump_top;
      for (int i = 0; i < 4; i++) {
        int a = c[i], b = c[(i + 1) % 4];
        for (int e = 0; e < int(ev.size()); e++) {
          if (ev[e][0] == a && ev[e][1] == b) f->loop.push_back({e, false});
          if (ev[e][0] == b && ev[e][1] == a) f->loop.push_back({e, true});
        }
      }
      for (auto [e, rev] : f->loop) f->edges.Append(edges[e].get());
      f->domin = 0;
      f->domout = -1;
      faces.Append(std::move(f));
    }
    solids.Append(make_unique<GeometrySolid>());
    bounding_box = Box<3>(Point<3>(x0, y0, z0), Point<3>(x1, y1, z1));
    // periodic: face 0 (x = x0) onto face 1, face 2 (y = y0) onto face 3
    if (px)
      faces[0]->identifications.Append({faces[0].get(), faces[1].get(), Transformation<3>(Vec<3>(x1 - x0, 0, 0)),
                                        Identifications::PERIODIC, "periodicx"});
    if (py)
      faces[2]->identifications.Append({faces[2].get(), faces[3].get(), Transformation<3>(Vec<3>(0, y1 - y0, 0)),
                                        Identifications::PERIODIC, "periodicy"});
    // close surfaces: face 4 (z = z0) and face 5
    if (cs)
      faces[4]->identifications.Append({faces[4].get(), faces[5].get(), Transformation<3>(Vec<3>(0, 0, z1 - z0)),
                                        Identifications::CLOSESURFACES, "closesurface"});
    ProcessIdentifications();
  }
};

// A planar rectangle [0,w] x [0,h] as a 2D geometry (dimension 2): four
// straight edges counter-clockwise, the face is the domain; its boundary
// are the segments with the domain on their left (or right, reversed).
class T2dFace : public GeometryFace {
public:
  Box<3> box;
  Point<3> GetCenter() const override { return box.Center(); }
  size_t GetNBoundaries() const override { return 1; }
  Array<Segment> GetBoundary(const Mesh &mesh) const override {
    Array<Segment> segs;
    for (auto seg : mesh.LineSegments()) {
      const auto &ed = mesh.GetEdgeDescriptor(seg.GetIndex());
      if (ed.SurfNr(0) == nr + 1) {
      } else if (ed.SurfNr(1) == nr + 1) {
        std::swap(seg[0], seg[1]);
        std::swap(seg.EPGeomInfo(0), seg.EPGeomInfo(1));
      } else
        continue;
      for (int j = 0; j < 2; j++) {
        seg.GeomInfo(j).trignum = nr + 1;
        seg.GeomInfo(j).u = mesh[seg[j]](0);
        seg.GeomInfo(j).v = mesh[seg[j]](1);
      }
      segs.Append(seg);
    }
    return segs;
  }
  PointGeomInfo Project(Point<3> &p) const override {
    PointGeomInfo gi;
    ProjectPointGI(p, gi);
    return gi;
  }
  bool ProjectPointGI(Point<3> &p, PointGeomInfo &gi) const override {
    p(2) = 0;
    gi.trignum = nr + 1;
    gi.u = p(0);
    gi.v = p(1);
    return true;
  }
  Point<3> GetPoint(const PointGeomInfo &gi) const override { return {gi.u, gi.v, 0}; }
  void CalcEdgePointGI(const GeometryEdge &, double, EdgePointGeomInfo &) const override {}
  Box<3> GetBoundingBox() const override { return box; }
  double GetCurvature(const PointGeomInfo &) const override { return 0; }
  void RestrictH(Mesh &, const MeshingParameters &) const override {}
  Vec<3> GetNormal(const Point<3> &, const PointGeomInfo *) const override { return {0, 0, 1}; }
};

class TRect2d : public NetgenGeometry {
public:
  TRect2d(double w, double h) {
    dimension = 2;
    Point<3> c[4] = {{0, 0, 0}, {w, 0, 0}, {w, h, 0}, {0, h, 0}};
    for (auto &p : c) vertices.Append(make_unique<TVertex>(p));
    for (int i = 0; i < 4; i++) {
      auto e = make_unique<TLine>(static_cast<TVertex &>(*vertices[i]), static_cast<TVertex &>(*vertices[(i + 1) % 4]));
      e->domin = 0;
      e->domout = -1;
      edges.Append(std::move(e));
    }
    auto f = make_unique<T2dFace>();
    f->box = Box<3>(c[0], c[2]);
    for (auto &e : edges) f->edges.Append(e.get());
    faces.Append(std::move(f));
    bounding_box = Box<3>(c[0], c[2]);
    ProcessIdentifications();
  }
};

static void Run2d(const std::string &name, double w, double h, double maxh,
                  std::vector<BoundaryLayerParameters> bls = std::vector<BoundaryLayerParameters>()) {
  auto geo = make_shared<TRect2d>(w, h);
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  mp.boundary_layers.SetSize(0);
  for (auto &b : bls) mp.boundary_layers.Append(b);
  int res = 0;
  try {
    res = geo->GenerateMesh(mesh, mp);
  } catch (const std::exception &e) {
    res = -1;
    std::printf("%s: error %s\n", name.c_str(), e.what());
  }
  WriteFile(name + ".vol", SaveString(*mesh));
  WriteFile(name + ".txt", std::to_string(res) + "\n");
  std::printf("%s: %d points, %d elements, result %d\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNSE()), res);
}

// A box with a bumped top face meshed through the pipeline, then curved
// to orders 2, 3 and 4: <name>.curved<order>.vol.
static void RunCurved(const std::string &name, double x1, double y1, double z1, double maxh, double bump,
                      bool quad = false, int bl_face = 0) {
  auto geo = make_shared<TBox>(0, 0, 0, x1, y1, z1, false, false, false, bump);
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  mp.quad = quad;
  int res = geo->GenerateMesh(mesh, mp);
  if (bl_face) {
    BoundaryLayerParameters blp;
    blp.thickness = 0.05;
    blp.domain = 1;
    blp.boundary = std::vector<int>{bl_face};
    GenerateBoundaryLayer(*mesh, blp);
  }
  WriteFile(name + ".vol", SaveString(*mesh));
  for (int order : {2, 3, 4}) {
    mesh->BuildCurvedElements(&geo->GetRefinement(), order);
    WriteFile(name + ".curved" + std::to_string(order) + ".vol", SaveString(*mesh));
    // the curved segments and surface elements evaluated
    std::ostringstream ev;
    char buf[64];
    auto put = [&](double v) {
      std::snprintf(buf, sizeof(buf), "%.17g ", v);
      ev << buf;
    };
    auto &ce = mesh->GetCurvedElements();
    for (int i = 0; i < int(mesh->GetNSeg()); i++)
      for (double xi : {0.2, 0.7}) {
        Point<3> x;
        Vec<3> d;
        ce.CalcSegmentTransformation(xi, SegmentIndex::FromNr0(i), x, d);
        for (int k = 0; k < 3; k++) put(x(k));
        for (int k = 0; k < 3; k++) put(d(k));
        ev << "\n";
      }
    for (int i = 0; i < int(mesh->GetNSE()); i++)
      for (auto xi : {Point<2>(0.2, 0.3), Point<2>(1.0 / 3, 1.0 / 3), Point<2>(0.6, 0.1)}) {
        Point<3> x;
        Mat<3, 2> d;
        ce.CalcSurfaceTransformation(xi, SurfaceElementIndex::FromNr0(i), x, d);
        for (int k = 0; k < 3; k++) put(x(k));
        for (int k = 0; k < 3; k++)
          for (int l = 0; l < 2; l++) put(d(k, l));
        ev << "\n";
      }
    for (int i = 0; i < int(mesh->GetNE()); i++)
      for (auto xi : {Point<3>(0.1, 0.2, 0.3), Point<3>(0.25, 0.25, 0.25), Point<3>(0.3, 0.1, 0.5)}) {
        Point<3> x;
        Mat<3, 3> d;
        ce.CalcElementTransformation(xi, ElementIndex::FromNr0(i), x, d);
        for (int k = 0; k < 3; k++) put(x(k));
        for (int k = 0; k < 3; k++)
          for (int l = 0; l < 3; l++) put(d(k, l));
        ev << "\n";
      }
    WriteFile(name + ".eval" + std::to_string(order) + ".txt", ev.str());
  }
  std::printf("%s: %d points, %d tets, result %d, curved\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNE()), res);
}

static void RunCase(const std::string &name, double x1, double y1, double z1, double maxh, double grading,
                    bool quad = false, bool px = false, bool py = false, bool cs = false) {
  auto geo = make_shared<TBox>(0, 0, 0, x1, y1, z1, px, py, cs);
  int res = 0;
  for (int stage : {MESHCONST_MESHEDGES, MESHCONST_OPTSURFACE, MESHCONST_OPTVOLUME}) {
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = maxh;
    mp.grading = grading;
    mp.perfstepsend = stage;
    mp.parallel_meshing = false;
    mp.quad = quad;
    res = geo->GenerateMesh(mesh, mp);
    std::string suffix = stage == MESHCONST_MESHEDGES ? ".edges.vol" : stage == MESHCONST_OPTSURFACE ? ".surf.vol" : ".vol";
    WriteFile(name + suffix, SaveString(*mesh));
    if (stage == MESHCONST_OPTVOLUME) {
      std::printf("%s: %d points, %d trigs, %d tets, result %d\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNSE()),
                  int(mesh->GetNE()), res);
      // uniform refinement (upstream refines tets only), then second order,
      // with midpoints on the geometry
      bool alltets = true;
      for (auto el : mesh->VolumeElements())
        if (el.GetType() != TET) alltets = false;
      if (alltets) {
        geo->GetRefinement().Refine(*mesh);
        WriteFile(name + ".ref.vol", SaveString(*mesh));
      }
      geo->GetRefinement().MakeSecondOrder(*mesh);
      WriteFile(name + ".so.vol", SaveString(*mesh));
    }
  }
  WriteFile(name + ".txt", std::to_string(res) + "\n");
}

// Boundary layers on <src>.vol (a golden of the pipeline above, loaded so
// that both sides start from the file): <name>.vol, or <name>.txt with the
// error message.
static void RunBL(const std::string &name, const std::string &src, BoundaryLayerParameters blp) {
  Mesh mesh;
  {
    std::ifstream f(outdir + "/" + src + ".vol");
    mesh.Load(f);
  }
  try {
    GenerateBoundaryLayer(mesh, blp);
    WriteFile(name + ".vol", SaveString(mesh));
    std::printf("%s: %d points, %d surface elements, %d volume elements\n", name.c_str(), int(mesh.GetNP()),
                int(mesh.GetNSE()), int(mesh.GetNE()));
  } catch (const std::exception &e) {
    WriteFile(name + ".txt", std::string(e.what()) + "\n");
    std::printf("%s: error %s\n", name.c_str(), e.what());
  }
}

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[1];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  RunCase("cube_h05", 1, 1, 1, 0.5, 0.3);
  RunCase("cube_h025", 1, 1, 1, 0.25, 0.3);
  RunCase("box_h03", 3, 1, 0.5, 0.3, 0.3);
  RunCase("box_graded", 2, 1, 1, 0.2, 0.5);
  RunCase("cube_quad", 1, 1, 1, 0.25, 0.3, true);
  RunCase("box_quad", 2, 1, 0.5, 0.2, 0.3, true);
  RunCase("cube_px", 1, 1, 1, 0.3, 0.3, false, true);
  RunCase("box_pxy", 2, 1, 0.7, 0.25, 0.4, false, true, true);
  RunCase("plate_cs", 1, 1, 0.1, 0.25, 0.3, false, false, false, true);
  RunCase("plate_cs_px", 2, 1, 0.2, 0.3, 0.3, false, true, false, true);

  {
    // one face, layer inside the existing domain (only volume elements)
    BoundaryLayerParameters blp;
    blp.thickness = 0.05;
    blp.domain = 1;
    blp.boundary = std::vector<int>{1};
    RunBL("bl_face1", "cube_h025", blp);
  }
  {
    // all faces, new material
    BoundaryLayerParameters blp;
    blp.thickness = 0.04;
    blp.domain = 1;
    blp.new_material = std::string("layer");
    RunBL("bl_all_mat", "cube_h025", blp);
  }
  {
    // two faces, two layers, new material
    BoundaryLayerParameters blp;
    blp.thickness = std::vector<double>{0.02, 0.03};
    blp.domain = 1;
    blp.boundary = std::vector<int>{1, 5};
    blp.new_material = std::string("layer");
    RunBL("bl_two_layers", "box_h03", blp);
  }
  {
    // bottom face, thick layer, limited
    BoundaryLayerParameters blp;
    blp.thickness = 0.2;
    blp.domain = 1;
    blp.boundary = std::vector<int>{5};
    blp.new_material = std::string("layer");
    blp.limit_growth_vectors = true;
    RunBL("bl_limited", "cube_h025", blp);
  }
  {
    // grown outside the domain, from one face
    BoundaryLayerParameters blp;
    blp.thickness = 0.05;
    blp.domain = 1;
    blp.boundary = std::vector<int>{2};
    blp.new_material = std::string("layer");
    blp.outside = true;
    RunBL("bl_outside", "cube_h025", blp);
  }
  // (grow_edges = false on a single face segfaults upstream, no case)

  RunCurved("cube_bump", 1, 1, 1, 0.35, 0.3);
  RunCurved("quad_bump", 1, 1, 1, 0.35, 0.3, true);
  RunCurved("bl_bump", 1, 1, 1, 0.35, 0.3, false, 6);

  // planar geometries, with 2D boundary layers
  Run2d("rect2d", 2, 1, 0.25);
  {
    BoundaryLayerParameters blp;
    blp.thickness = std::vector<double>{0.05, 0.05};
    blp.domain = 1;
    blp.boundary = std::vector<int>{1};
    blp.new_material = std::string("layer");
    Run2d("rect2d_bl", 2, 1, 0.25, {blp});
  }
  {
    BoundaryLayerParameters blp;
    blp.thickness = 0.04;
    blp.domain = 1;
    Run2d("rect2d_bl_all", 2, 1, 0.2, {blp});
  }
  {
    // layer endings projected onto the side faces
    BoundaryLayerParameters blp;
    blp.thickness = 0.05;
    blp.domain = 1;
    blp.boundary = std::vector<int>{6};
    blp.project_boundaries = std::vector<int>{1, 2, 3, 4};
    RunBL("bl_projected", "box_h03", blp);
  }
  return 0;
}
