// Golden-data generator for 2D spline geometries (crates/geom2d).
//
// Loads .in2d files with SplineGeometry2d::Load and meshes them with
// MeshFromSpline2D (through SplineGeometry2d::GenerateMesh): <case>.vol is
// the mesh, <case>.txt the error if meshing threw. Linked against netgen's
// object files, since most of the mesher is not exported from libnglib.

#include <mystdlib.h>
#include <meshing.hpp>
#include <geom2d/geometry2d.hpp>
#include <geom2d/csg2d.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

using namespace netgen;

static std::string indir, outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static void Run(const std::string &name, const std::string &file, double maxh, bool quad = false,
                int optsteps2d = 3, double grading = 0.3, bool delaunay2d = false) {
  auto geo = make_shared<SplineGeometry2d>();
  geo->Load(indir + "/" + file + ".in2d");
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.quad = quad;
  mp.optsteps2d = optsteps2d;
  mp.grading = grading;
  mp.delaunay2d = delaunay2d;
  try {
    geo->GenerateMesh(mesh, mp);
    std::ostringstream os;
    mesh->Save(os);
    WriteFile(name + ".vol", os.str());
    std::printf("%s: %d points, %d elements\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNSE()));
  } catch (const std::exception &e) {
    WriteFile(name + ".txt", std::string(e.what()) + "\n");
    std::printf("%s: error %s\n", name.c_str(), e.what());
  }
}

// refined, second order and curved meshes of a 2D geometry
static void RunHigher(const std::string &name, const std::string &file, double maxh) {
  auto geo = make_shared<SplineGeometry2d>();
  geo->Load(indir + "/" + file + ".in2d");
  auto make = [&]() {
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = maxh;
    geo->GenerateMesh(mesh, mp);
    return mesh;
  };
  auto save = [&](const std::string &suffix, Mesh &m) {
    std::ostringstream os;
    m.Save(os);
    WriteFile(name + suffix, os.str());
  };
  {
    auto mesh = make();
    geo->GetRefinement().Refine(*mesh);
    save(".ref.vol", *mesh);
  }
  {
    auto mesh = make();
    geo->GetRefinement().MakeSecondOrder(*mesh);
    save(".so.vol", *mesh);
  }
  auto mesh = make();
  for (int order : {2, 3}) {
    mesh->BuildCurvedElements(&geo->GetRefinement(), order);
    save(".curved" + std::to_string(order) + ".vol", *mesh);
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
    WriteFile(name + ".eval" + std::to_string(order) + ".txt", ev.str());
  }
  std::printf("%s: refined, second order, curved\n", name.c_str());
}

static void RunCsg(const std::string &name, CSG2d &csg, double maxh) {
  auto geo = csg.GenerateSplineGeometry();
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  try {
    geo->GenerateMesh(mesh, mp);
    std::ostringstream os;
    mesh->Save(os);
    WriteFile(name + ".vol", os.str());
    std::printf("%s: %d points, %d elements\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNSE()));
  } catch (const std::exception &e) {
    WriteFile(name + ".txt", std::string(e.what()) + "\n");
    std::printf("%s: error %s\n", name.c_str(), e.what());
  }
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <input directory> <output directory>\n", argv[0]);
    return 1;
  }
  indir = argv[1];
  outdir = argv[2];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  Run("square", "square", 1e10);
  Run("square_h01", "square", 0.1);
  Run("squarecircle", "squarecircle", 1e10);
  Run("squarehole", "squarehole", 1e10);
  Run("squarehole_quad", "squarehole", 1e10, true);
  Run("lense", "lense", 1e10);
  Run("arcs", "arcs", 1e10);
  Run("oldformat", "oldformat", 0.2);
  Run("newformat", "newformat", 1e10);
  Run("tensor", "tensor", 1e10);
  Run("periodic", "periodic", 1e10);
  Run("discrete", "discrete", 1e10);
  Run("square_noopt", "square", 0.2, false, 0);
  Run("square_graded", "square", 1e10, false, 3, 0.6);
  // Delaunay instead of the advancing front
  Run("square_del", "square", 1e10, false, 3, 0.3, true);
  Run("square_h01_del", "square", 0.1, false, 3, 0.3, true);
  Run("squarecircle_del", "squarecircle", 1e10, false, 3, 0.3, true);
  Run("squarehole_del", "squarehole", 1e10, false, 3, 0.3, true);
  Run("lense_del", "lense", 1e10, false, 3, 0.3, true);
  Run("arcs_del", "arcs", 1e10, false, 3, 0.3, true);
  Run("square_del_noopt", "square", 0.2, false, 0, 0.3, true);

  // refinement, second order, curving
  RunHigher("squarecircle_hi", "squarecircle", 1e10);
  RunHigher("arcs_hi", "arcs", 0.3);
  RunHigher("lense_hi", "lense", 0.3);

  // 2D constructive solid geometry
  {
    CSG2d g;
    g.Add(Rectangle({0, 0}, {1, 1}, "plate", "outer") - Circle({0.5, 0.5}, 0.25, "", "hole"));
    RunCsg("csg_rect_hole", g, 0.1);
  }
  {
    CSG2d g;
    g.Add(Rectangle({0, 0}, {1, 1}, "a", "ba") + Rectangle({0.5, 0.3}, {1.6, 0.7}, "", "bb"));
    RunCsg("csg_union_rects", g, 0.15);
  }
  {
    CSG2d g;
    g.Add(Rectangle({0, 0}, {1, 1}, "a", "r") * Circle({1, 0.5}, 0.6, "", "c"));
    RunCsg("csg_rect_times_circle", g, 0.1);
  }
  {
    CSG2d g;
    g.Add(Circle({0, 0}, 1, "left", "cl") + Circle({1.2, 0}, 0.8, "", "cr"));
    RunCsg("csg_union_circles", g, 0.15);
  }
  {
    CSG2d g;
    auto inner = Circle({0.5, 0.5}, 0.2, "inner", "interface");
    g.Add(Rectangle({0, 0}, {1, 1}, "outer", "wall") - inner);
    g.Add(inner);
    RunCsg("csg_two_domains", g, 0.1);
  }
  {
    CSG2d g;
    g.Add(Rectangle({0, 0}, {1, 1}, "left", "l"));
    g.Add(Rectangle({1, 0}, {2, 1}, "right", "r"));
    RunCsg("csg_touching", g, 0.2);
  }
  {
    CSG2d g;
    auto r = Rectangle({-0.5, -0.25}, {0.5, 0.25}, "bar", "b");
    r.RotateDeg(30).Move({1, 1});
    auto c = Circle({1, 1}, 0.15, "", "h");
    c.Maxh(0.02);
    g.Add(r - c);
    RunCsg("csg_rotated", g, 0.1);
  }
  return 0;
}
