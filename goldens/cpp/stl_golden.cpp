// Golden-data generator for STL geometries (crates/stl).
//
// Loads .stl files with STLTopology::Load and meshes them with
// STLGeometry::GenerateMesh up to each stage: <case>.edges.vol after the
// edge analysis (STLMeshing), <case>.surf.vol after surface meshing,
// <case>.optsurf.vol after surface optimization, <case>.vol the volume
// mesh. <case>.topo.txt dumps the loaded topology. Linked against netgen's
// object files, since most of the mesher is not exported from libnglib.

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

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static shared_ptr<STLGeometry> LoadSTL(const std::string &file) {
  std::ifstream ist(indir + "/" + file + ".stl");
  return shared_ptr<STLGeometry>(STLTopology::Load(ist));
}

static void DumpTopology(const std::string &name, STLGeometry &geo) {
  std::ostringstream os;
  char buf[256];
  os << "points " << geo.GetNP() << "\n";
  for (int i = 1; i <= geo.GetNP(); i++) {
    auto p = geo.GetPoint(i);
    std::snprintf(buf, sizeof(buf), "%.17g %.17g %.17g\n", p(0), p(1), p(2));
    os << buf;
  }
  os << "triangles " << geo.GetNT() << "\n";
  for (int i = 1; i <= geo.GetNT(); i++) {
    auto &t = geo.GetTriangle(i);
    std::snprintf(buf, sizeof(buf), "%d %d %d  nb %d %d %d  e %d %d %d  n %.17g %.17g %.17g\n", int(t[0]),
                  int(t[1]), int(t[2]), t.NBTrigNum(1), t.NBTrigNum(2), t.NBTrigNum(3), t.EdgeNum(1), t.EdgeNum(2),
                  t.EdgeNum(3), t.Normal()(0), t.Normal()(1), t.Normal()(2));
    os << buf;
  }
  os << "topedges " << geo.GetNTE() << "\n";
  for (int i = 1; i <= geo.GetNTE(); i++) {
    auto &e = geo.GetTopEdge(i);
    std::snprintf(buf, sizeof(buf), "%d %d  t %d %d  cos %.17g\n", int(e[0]), int(e[1]), e.TrigNum(1),
                  e.TrigNum(2), e.CosAngle());
    os << buf;
  }
  os << "neighbours\n";
  for (int i = 1; i <= geo.GetNT(); i++) {
    for (int j = 1; j <= geo.NONeighbourTrigs(i); j++) os << int(geo.NeighbourTrig(i, j)) << " ";
    os << "\n";
  }
  os << "trigsperpoint\n";
  for (int i = 1; i <= geo.GetNP(); i++) {
    for (int j = 1; j <= geo.NOTrigsPerPoint(i); j++) os << geo.TrigPerPoint(i, j) << " ";
    os << "\n";
  }
  WriteFile(name + ".topo.txt", os.str());
}

static void Run(const std::string &name, const std::string &file, double maxh, bool curvature = false) {
  // the surface curvature and edge angle restrictions (off by default)
  stlparam.resthsurfcurvenable = curvature;
  stlparam.resthedgeangleenable = curvature;
  if (!curvature) DumpTopology(name, *LoadSTL(file));
  struct Stage {
    int end;
    const char *suffix;
  };
  for (auto st : {Stage{MESHCONST_MESHEDGES, ".edges.vol"}, Stage{MESHCONST_MESHSURFACE, ".surf.vol"},
                  Stage{MESHCONST_OPTSURFACE, ".optsurf.vol"}, Stage{MESHCONST_OPTVOLUME, ".vol"}}) {
    auto geo = LoadSTL(file);
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = maxh;
    mp.perfstepsend = st.end;
    mp.parallel_meshing = false;
    geo->GenerateMesh(mesh, mp);
    std::ostringstream os;
    mesh->Save(os);
    WriteFile(name + st.suffix, os.str());
    std::printf("%s%s: %d points, %d segments, %d surface elements, %d volume elements\n", name.c_str(), st.suffix,
                int(mesh->GetNP()), int(mesh->GetNSeg()), int(mesh->GetNSE()), int(mesh->GetNE()));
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

  Run("cube", "cube", 0.3);
  Run("cylinder", "cylinder", 0.2);
  Run("part1", "part1", 1e10);
  Run("hinge", "hinge", 1e10);
  Run("part1_curv", "part1", 1e10, true);
  Run("hinge_curv", "hinge", 1e10, true);
  return 0;
}
