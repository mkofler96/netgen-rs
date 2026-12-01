// Golden-data generator for the batch STL doctor functions (crates/stl
// doctor.rs): MarkDirtyTrigs, SmoothDirtyTrigs, MarkTopErrorTrigs,
// MarkRevertedTrigs, CalcTrigBadness and GeomSmoothRevertedTrigs on the
// loaded STL files, with the default doctor parameters and with aggressive
// ones that mark many triangles. Writes <case>.doctor.txt.

#include <mystdlib.h>
#include <meshing.hpp>
#include <stlgeom/stlgeom.hpp>

namespace netgen {
extern STLParameters stlparam;
}

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

using namespace netgen;

static std::string indir, outdir;

static std::string G(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

static void Marked(std::ostream &os, const char *what, STLGeometry &geo) {
  int cnt = 0;
  for (int i = 1; i <= geo.GetNT(); i++) cnt += geo.IsMarkedTrig(i) != 0;
  os << what << " " << cnt << "\n";
  for (int i = 1; i <= geo.GetNT(); i++)
    if (geo.IsMarkedTrig(i)) os << i << " ";
  os << "\n";
}

static void Normals(std::ostream &os, STLGeometry &geo) {
  os << "normals\n";
  for (int i = 1; i <= geo.GetNT(); i++) {
    auto n = geo.GetTriangle(i).Normal();
    os << G(n(0)) << " " << G(n(1)) << " " << G(n(2)) << "\n";
  }
}

static void Points(std::ostream &os, STLGeometry &geo) {
  os << "points\n";
  for (int i = 1; i <= geo.GetNP(); i++) {
    auto p = geo.GetPoint(i);
    os << G(p(0)) << " " << G(p(1)) << " " << G(p(2)) << "\n";
  }
}

static void Run(const std::string &name, const std::string &file, double dirtytrigfact, double smoothangle) {
  std::ifstream ist(indir + "/" + file + ".stl");
  auto geo = shared_ptr<STLGeometry>(STLTopology::Load(ist));
  stldoctor.dirtytrigfact = dirtytrigfact;
  stldoctor.smoothangle = smoothangle;
  std::ostringstream os;
  geo->MarkTopErrorTrigs();
  Marked(os, "toperror", *geo);
  geo->MarkDirtyTrigs(stlparam);
  Marked(os, "dirty", *geo);
  geo->SmoothDirtyTrigs(stlparam);
  Marked(os, "smoothed", *geo);
  Normals(os, *geo);
  geo->MarkRevertedTrigs(stlparam);
  Marked(os, "reverted", *geo);
  os << "badness\n";
  for (int i = 1; i <= geo->GetNT(); i++) os << G(geo->CalcTrigBadness(i)) << "\n";
  geo->GeomSmoothRevertedTrigs(stlparam);
  Marked(os, "geomsmoothed", *geo);
  Points(os, *geo);
  std::ofstream f(outdir + "/" + name + ".doctor.txt", std::ios::binary);
  f << os.str();
}

int main(int argc, char **argv) {
  if (argc < 3) return 1;
  indir = argv[1];
  outdir = argv[2];
  for (const char *file : {"cube", "cylinder", "part1", "hinge"}) {
    Run(std::string(file) + "_default", file, 0.001, 90);
    Run(std::string(file) + "_strong", file, 0.5, 10);
  }
  return 0;
}
