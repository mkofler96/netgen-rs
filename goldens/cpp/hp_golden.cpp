// Golden-data generator for hp refinement (crates/meshing hprefinement).
//
// Meshes 2D and CSG geometries with singular points, edges and faces, hp
// refines them (HPRefinement, fac1 0.125, orders set) and writes
// <case>.vol (before), <case>.hp.vol (after) and <case>.hp.txt: the hp
// elements (type, points, parameters, levels, index, coarse element) and
// the elements' hp element numbers and orders. Linked against netgen's
// object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <geometry2d.hpp>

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

static std::string SaveString(Mesh &mesh) {
  std::ostringstream os;
  mesh.Save(os);
  return os.str();
}

static void put(std::ostringstream &os, double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g ", v);
  os << buf;
}

static void Dump(const std::string &name, Mesh &mesh) {
  std::ostringstream os;
  auto &hp = *mesh.hpelements;
  os << hp.Size() << " hp elements\n";
  for (int i = 0; i < hp.Size(); i++) {
    auto &el = hp[i];
    os << int(el.type) << " np " << el.np << " idx " << int(el.index.Nr1()) << " coarse "
       << int(el.coarse_elnr.Nr0()) << " lev " << el.levelx << " " << el.levely << " " << el.levelz << ":";
    for (int j = 0; j < el.np; j++) os << " " << el.pnums[j].Nr1();
    os << " |";
    for (int j = 0; j < el.np; j++) {
      os << " ";
      for (int l = 0; l < 3; l++) put(os, el.param[j][l]);
    }
    os << "\n";
  }
  os << "volume\n";
  for (auto ei : mesh.VolumeElements().Range()) {
    int ox, oy, oz;
    mesh.GetOrder(ei, ox, oy, oz);
    os << mesh.GetHpElnr(ei) << " " << ox << " " << oy << " " << oz << "\n";
  }
  os << "surface\n";
  for (auto sei : mesh.SurfaceElements().Range()) {
    int ox, oy;
    mesh.GetOrder(sei, ox, oy);
    os << mesh.GetHpElnr(sei) << " " << ox << " " << oy << "\n";
  }
  os << "segments\n";
  for (auto si : mesh.LineSegments().Range()) os << mesh.GetHpElnr(si) << "\n";
  WriteFile(name + ".hp.txt", os.str());
}

static void Run2d(const std::string &name, const std::string &file, int levels, bool quad) {
  auto geo = make_shared<SplineGeometry2d>();
  geo->Load((indir + "/" + file + ".in2d").c_str());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.quad = quad;
  geo->GenerateMesh(mesh, mp);
  WriteFile(name + ".vol", SaveString(*mesh));
  HPRefinement(*mesh, const_cast<Refinement *>(&geo->GetRefinement()), levels);
  WriteFile(name + ".hp.vol", SaveString(*mesh));
  Dump(name, *mesh);
  std::printf("%s: %d points, %d elements\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNSE()));
}

static void RunCsg(const std::string &name, const std::string &file, double maxh, int levels) {
  std::ifstream ist(indir + "/" + file + ".geo");
  auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
  geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  WriteFile(name + ".vol", SaveString(*mesh));
  HPRefinement(*mesh, const_cast<Refinement *>(&geo->GetRefinement()), levels);
  WriteFile(name + ".hp.vol", SaveString(*mesh));
  Dump(name, *mesh);
  std::printf("%s: %d points, %d elements\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNE()));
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

  Run2d("lshape_hp", "lshape_hp", 2, false);
  Run2d("lshape_hp_quad", "lshape_hp", 2, true);
  RunCsg("lshape3d_hp", "lshape3d_hp", 0.5, 2);
  RunCsg("fichera_hp", "fichera_hp", 0.4, 1);
  RunCsg("cubeface_hp", "cubeface_hp", 0.5, 2);
  return 0;
}
