// Golden-data generator for bisection refinement (crates/meshing bisect).
//
// Meshes CSG and 2D geometries, marks the elements whose center has x
// below a bound and bisects them twice (Refinement::Bisect with
// usemarkedelements), writing <case>.vol, <case>.b1.vol, <case>.b2.vol
// and <case>.b{1,2}.txt (level_nv, parent elements, parent points). The
// 2D case also runs with refine_hp (orders in the .txt). Linked against
// netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <geometry2d.hpp>
#include <meshing/validate.hpp>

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

static void Mark(Mesh &mesh, double xmax) {
  for (auto ei : mesh.VolumeElements().Range()) {
    auto el = mesh.VolumeElement(ei);
    Point<3> c(0, 0, 0);
    for (int j = 0; j < el.GetNP(); j++) c = c + (1.0 / el.GetNP()) * Vec<3>(mesh[el[j]]);
    el.SetRefinementFlag(c(0) < xmax);
  }
  for (auto sei : mesh.SurfaceElements().Range()) {
    auto el = mesh.SurfaceElement(sei);
    Point<3> c(0, 0, 0);
    for (int j = 0; j < el.GetNP(); j++) c = c + (1.0 / el.GetNP()) * Vec<3>(mesh[el[j]]);
    el.SetRefinementFlag(c(0) < xmax);
  }
}

static void Dump(const std::string &name, Mesh &mesh) {
  std::ostringstream os;
  os << "level_nv";
  for (auto n : mesh.level_nv) os << " " << n;
  os << "\nparents " << mesh.mlparentelement.Size() << "\n";
  for (auto p : mesh.mlparentelement) os << int(p.Nr0()) << "\n";
  os << "surfparents " << mesh.mlparentsurfaceelement.Size() << "\n";
  for (auto p : mesh.mlparentsurfaceelement) os << int(p.Nr0()) << "\n";
  os << "between " << mesh.mlbetweennodes.Size() << "\n";
  for (auto pi : mesh.mlbetweennodes.Range())
    os << mesh.mlbetweennodes[pi][0].Nr1() << " " << mesh.mlbetweennodes[pi][1].Nr1() << "\n";
  os << "orders\n";
  for (auto ei : mesh.VolumeElements().Range()) {
    int ox, oy, oz;
    mesh.GetOrder(ei, ox, oy, oz);
    os << ox << " " << oy << " " << oz << "\n";
  }
  for (auto sei : mesh.SurfaceElements().Range()) {
    int ox, oy;
    mesh.GetOrder(sei, ox, oy);
    os << ox << " " << oy << "\n";
  }
  WriteFile(name, os.str());
}

// GetPureBadness and Validate after a bisection: <name>.validate.txt.
static void DumpValidate(const std::string &name, Mesh &mesh) {
  if (mesh.GetNE() == 0) return;
  std::ostringstream os;
  char buf[64];
  auto put = [&](double v) {
    std::snprintf(buf, sizeof(buf), "%.17g ", v);
    os << buf;
  };
  TBitArray<PointIndex> isnew(mesh.GetNP());
  isnew.Clear();
  for (auto pi : mesh.Points().Range())
    if (mesh.mlbetweennodes.Range().Contains(pi) && mesh.mlbetweennodes[pi][0].IsValid()) isnew.SetBit(pi);
  Array<double, PointIndex> pure;
  GetPureBadness(mesh, pure, isnew);
  for (auto v : pure) put(v);
  os << "\n";
  for (auto [mw, local] : {std::pair{1.2, false}, std::pair{1.2, true}, std::pair{-1.0, false}}) {
    Array<ElementIndex> bad;
    Array<double, ElementIndex> qloss;
    double w = Validate(mesh, bad, pure, mw, local, &qloss);
    put(w);
    os << bad.Size() << ":";
    for (auto e : bad) os << " " << e.Nr0();
    os << "\n";
    if (mw > 0) {
      for (auto v : qloss) put(v);
      os << "\n";
    }
  }
  WriteFile(name, os.str());
}

static void Bisect2(const std::string &name, Mesh &mesh, const Refinement &ref, double xmax1, double xmax2,
                    bool hp) {
  WriteFile(name + ".vol", SaveString(mesh));
  BisectionOptions opt;
  opt.usemarkedelements = 1;
  opt.refine_hp = hp;
  Mark(mesh, xmax1);
  ref.Bisect(mesh, opt);
  WriteFile(name + ".b1.vol", SaveString(mesh));
  Dump(name + ".b1.txt", mesh);
  DumpValidate(name + ".validate.txt", mesh);
  Mark(mesh, xmax2);
  ref.Bisect(mesh, opt);
  WriteFile(name + ".b2.vol", SaveString(mesh));
  Dump(name + ".b2.txt", mesh);
  std::printf("%s: %d points, %d elements, %d surface elements\n", name.c_str(), int(mesh.GetNP()),
              int(mesh.GetNE()), int(mesh.GetNSE()));
}

static void RunCsg(const std::string &name, double maxh, double xmax1, double xmax2) {
  std::ifstream ist(indir + "/" + name + ".geo");
  auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
  geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  Bisect2(name, *mesh, geo->GetRefinement(), xmax1, xmax2, false);
}

static void Run2d(const std::string &name, const std::string &file, double maxh, bool hp) {
  auto geo = make_shared<SplineGeometry2d>();
  geo->Load((indir + "/" + file + ".in2d").c_str());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  geo->GenerateMesh(mesh, mp);
  Bisect2(name, *mesh, geo->GetRefinement(), 0.5, 0.25, hp);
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

  RunCsg("sphere", 1e10, 0.0, -0.5);
  RunCsg("periodcube", 0.5, 0.5, 0.3);
  RunCsg("closelayer", 0.5, 0.5, 0.3);
  Run2d("squarehole", "squarehole", 0.2, false);
  Run2d("squarehole_hp", "squarehole", 0.2, true);
  return 0;
}
