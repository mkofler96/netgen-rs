// Golden-data generator for 2D spline geometries (crates/geom2d).
//
// Loads .in2d files with SplineGeometry2d::Load and meshes them with
// MeshFromSpline2D (through SplineGeometry2d::GenerateMesh): <case>.vol is
// the mesh, <case>.txt the error if meshing threw. Linked against netgen's
// object files, since most of the mesher is not exported from libnglib.

#include <mystdlib.h>
#include <meshing.hpp>
#include <geom2d/geometry2d.hpp>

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
  return 0;
}
