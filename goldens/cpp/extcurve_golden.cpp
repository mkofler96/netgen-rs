// Golden-data generator for ExtendCurving and CurvedElementQuality
// (crates/meshing extend_curving).
//
// Meshes CSG geometries coarsely, curves them (BuildCurvedElements) and
// writes <case>.curved.vol, <case>.quality.txt (CurvedElementQuality, the
// bounds of min det J_c / det J_s per element), then repairs them with
// Mesh::ExtendCurving and writes <case>.extended.vol and <case>.info.txt
// (the ExtendCurvingInfo and the quality afterwards). Linked against
// netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <meshing/extend_curving.hpp>
#include <meshing/boundarylayer.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

namespace netgen {
extern CSGeometry *ParseCSG(istream &istr, CSGeometry *instance);
}

using namespace netgen;

static std::string indir, outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static void put(std::ostringstream &os, double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g ", v);
  os << buf;
}

static std::string Quality(Mesh &mesh, int depth) {
  Array<double, ElementIndex> lower, upper;
  CurvedElementQuality(mesh, lower, upper, depth);
  std::ostringstream os;
  for (auto ei : mesh.VolumeElements().Range()) {
    put(os, lower[ei]);
    put(os, upper[ei]);
    os << "\n";
  }
  return os.str();
}

static void Run(const std::string &name, const std::string &file, double maxh, int order,
                const ExtendCurvingParameters &params, double layer = 0, int layerface = 1) {
  std::ifstream ist(indir + "/" + file + ".geo");
  auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
  geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  if (layer > 0) {
    // prisms along a face, into domain 1
    BoundaryLayerParameters blp;
    blp.thickness = layer;
    blp.domain = 1;
    blp.boundary = std::vector<int>{layerface};
    GenerateBoundaryLayer(*mesh, blp);
  }
  mesh->BuildCurvedElements(&geo->GetRefinement(), order);
  std::ostringstream vol;
  mesh->Save(vol);
  WriteFile(name + ".curved.vol", vol.str());
  WriteFile(name + ".quality.txt", Quality(*mesh, 6));

  auto info = mesh->ExtendCurving(params);
  std::ostringstream os;
  os << "nbad " << info.nbad << "\nncurved_before " << info.ncurved_before << "\nncurved_after "
     << info.ncurved_after << "\nnreleased " << info.nreleased << "\nnremaining " << info.nremaining
     << "\nnundecided " << info.nundecided << "\ngeometry_error ";
  put(os, info.geometry_error);
  os << "\ndepth_histogram";
  for (auto n : info.depth_histogram) os << " " << n;
  os << "\nnmoved " << info.nmoved << "\nmax_vertex_move ";
  put(os, info.max_vertex_move);
  os << "\ncauses";
  for (auto n : info.causes) os << " " << n;
  os << "\ncurved";
  for (auto ei : mesh->VolumeElements().Range()) os << " " << (*mesh)[ei].IsCurved();
  os << "\nsurfcurved";
  for (auto sei : mesh->SurfaceElements().Range()) os << " " << (*mesh)[sei].IsCurved();
  os << "\n" << Quality(*mesh, 3);
  WriteFile(name + ".info.txt", os.str());
  std::ostringstream vol2;
  mesh->Save(vol2);
  WriteFile(name + ".extended.vol", vol2.str());
  std::printf("%s: %d elements, %zu bad, %zu released, %zu remaining\n", name.c_str(), int(mesh->GetNE()),
              info.nbad, info.nreleased, info.nremaining);
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <geo directory> <output directory>\n", argv[0]);
    return 1;
  }
  indir = argv[1];
  outdir = argv[2];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  ExtendCurvingParameters def;
  ExtendCurvingParameters hard;
  hard.quality = 0.9;
  hard.eps = 0.6;
  ExtendCurvingParameters moved = hard;
  moved.move_vertices = true;
  ExtendCurvingParameters strict = hard;
  strict.straighten_tol = 0.05;
  strict.max_depth = 2;
  ExtendCurvingParameters noreduce = hard;
  noreduce.reduce = false;

  Run("sphere3", "sphere", 1e10, 3, hard);
  Run("sphere4", "sphere", 1e10, 4, def);
  Run("torus3", "torus", 4.0, 3, noreduce);
  Run("cylsphere3", "cylsphere", 1e10, 3, strict);
  Run("cubemsphere3", "cubemsphere", 1e10, 3, moved);
  Run("sphereincube4", "sphereincube", 1e10, 4, def);
  ExtendCurvingParameters prismpar = hard;
  prismpar.quality = 1.001;
  prismpar.eps = 0.9;
  prismpar.max_depth = 2;
  Run("spherelayer3", "sphereincube", 1e10, 3, prismpar, 0.08, 7);
  return 0;
}
