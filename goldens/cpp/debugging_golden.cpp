// Golden-data generator for the debugging helpers (debugging.cpp).
//
// Loads the cube mesh of the field line goldens, removes some volume
// elements so that open elements appear, and writes the results of
// GetOpenElements (all, domain 1, quads only), FilterMesh and CheckMesh.
// Linked against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <meshing/debugging.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

using namespace netgen;

static std::string outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static std::string SaveString(Mesh &mesh) {
  std::ostringstream os;
  mesh.Save(os);
  return os.str();
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <cube.vol> <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[2];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  Mesh mesh;
  {
    std::ifstream f(argv[1]);
    mesh.Load(f);
  }
  std::ostringstream os;
  try {
    CheckMesh(mesh, MESHCONST_OPTVOLUME);
    os << "check ok\n";
  } catch (Exception &e) {
    os << "check error\n";
  }
  for (int i = 0; i < int(mesh.GetNE()); i += 7) mesh[ElementIndex::FromNr0(i)].Delete();
  mesh.Compress();
  WriteFile("holes.vol", SaveString(mesh));
  {
    auto m = GetOpenElements(mesh);
    WriteFile("open.vol", SaveString(*m));
    auto m1 = GetOpenElements(mesh, 1);
    WriteFile("open1.vol", SaveString(*m1));
    auto mq = GetOpenElements(mesh, 0, true);
    WriteFile("openquads.vol", SaveString(*mq));
  }
  {
    Array<PointIndex> pts;
    pts.Append(PointIndex::FromNr0(3));
    pts.Append(PointIndex::FromNr0(17));
    Array<SurfaceElementIndex> sels;
    sels.Append(SurfaceElementIndex::FromNr0(5));
    Array<ElementIndex> els;
    els.Append(ElementIndex::FromNr0(40));
    auto m = FilterMesh(mesh, pts, sels, els);
    WriteFile("filtered.vol", SaveString(*m));
  }
  // a flipped element
  {
    auto el = mesh[ElementIndex::FromNr0(2)];
    PointIndex h = el[0]; el[0] = el[1]; el[1] = h;
    try {
      CheckMesh(mesh, MESHCONST_OPTVOLUME);
      os << "check ok\n";
    } catch (Exception &e) {
      os << "check error\n";
    }
  }
  WriteFile("check.txt", os.str());
  return 0;
}
