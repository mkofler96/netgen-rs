// Golden-data generator for the mapped surface geometry (crates/meshing
// surfacegeom).
//
// Builds structured meshes of two polynomial surfaces with
// SurfaceGeometry::GenerateStructuredMesh (triangles, flipped triangles,
// quads, boundary layers, point elements, singular points and sides) and
// writes <case>.vol, then <case>.refined.vol (Refine), <case>.second.vol
// (MakeSecondOrder) and <case>.curved.vol (BuildCurvedElements order 3),
// and project.txt: ProjectPointGI and GetNormal at a few points. Linked
// against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>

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

static void put(std::ostringstream &os, double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g ", v);
  os << buf;
}

static Vec<3> Bump(Point<2> p) {
  double u = p[0], v = p[1];
  return Vec<3>(u, v, 0.3 * u * u - 0.2 * u * v + 0.1 * v * v * v);
}

static Vec<3> Shell(Point<2> p) {
  double u = p[0], v = p[1];
  return Vec<3>(2 * u - 0.5 * v * v, v + 0.25 * u * u * v, 0.4 * (u - 0.5) * (v - 0.5) + 0.2 * u * u * u);
}

struct Case {
  std::string name;
  int surf;
  bool quads;
  int nx, ny;
  bool flip;
  bool bbb, hp, layers, layer_quad;
};

static void Run(const Case &c) {
  auto geo = make_shared<SurfaceGeometry>(c.surf == 0 ? Bump : Shell);
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  Array<Point<3>> bbbpts, hppoints;
  Array<string> bbbnames, hpbnd;
  Array<float> hpptsfac, hpbndfac;
  if (c.bbb) {
    auto f = c.surf == 0 ? Bump : Shell;
    bbbpts.Append(Point<3>(f(Point<2>(0, 0))));
    bbbnames.Append("corner");
    bbbpts.Append(Point<3>(f(Point<2>(1, 1))));
    bbbnames.Append("far");
  }
  if (c.hp) {
    auto f = c.surf == 0 ? Bump : Shell;
    hppoints.Append(Point<3>(f(Point<2>(1, 0))));
    hpptsfac.Append(0.25f);
    hpbnd.Append("left");
    hpbndfac.Append(0.5f);
    hpbnd.Append("top");
    hpbndfac.Append(0.125f);
  }
  Array<double> layers[4];
  if (c.layers) {
    layers[0] = Array<double>({0.01, 0.02});
    layers[1] = Array<double>({0.05});
    layers[3] = Array<double>({0.015, 0.03, 0.05});
  }
  geo->GenerateStructuredMesh(mesh, c.quads, c.nx, c.ny, c.flip, bbbpts, bbbnames, hppoints, hpptsfac, hpbnd,
                              hpbndfac, layers, c.layer_quad);
  WriteFile(c.name + ".vol", SaveString(*mesh));
  {
    auto m = make_shared<Mesh>();
    std::istringstream is(SaveString(*mesh));
    m->Load(is);
    m->SetGeometry(geo);
    geo->GetRefinement().Refine(*m);
    WriteFile(c.name + ".refined.vol", SaveString(*m));
  }
  {
    auto m = make_shared<Mesh>();
    std::istringstream is(SaveString(*mesh));
    m->Load(is);
    m->SetGeometry(geo);
    geo->GetRefinement().MakeSecondOrder(*m);
    WriteFile(c.name + ".second.vol", SaveString(*m));
  }
  mesh->BuildCurvedElements(&geo->GetRefinement(), 3);
  WriteFile(c.name + ".curved.vol", SaveString(*mesh));
  std::printf("%s: %d points, %d surface elements\n", c.name.c_str(), int(mesh->GetNP()), int(mesh->GetNSE()));
}

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[1];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  Run({"bump_trig", 0, false, 4, 3, false, false, false, false, false});
  Run({"bump_flip", 0, false, 5, 4, true, true, true, false, false});
  Run({"shell_quad", 1, true, 4, 5, false, true, false, false, false});
  Run({"shell_layers", 1, false, 6, 6, false, false, false, true, false});
  Run({"shell_layerquads", 1, false, 7, 6, true, true, true, true, true});

  std::ostringstream os;
  for (int surf = 0; surf < 2; surf++) {
    SurfaceGeometry geo(surf == 0 ? Bump : Shell);
    double pts[][5] = {{0.3, 0.4, 0.2, 0.5, 0.5}, {1.1, 0.5, 0.4, 0.9, 0.5},
                       {0.7, -0.2, 0.1, 0.5, 0.5}, {0.2, 0.9, -0.3, 0.1, 0.8}};
    for (auto &q : pts) {
      Point<3> p(q[0], q[1], q[2]);
      PointGeomInfo gi;
      gi.u = q[3];
      gi.v = q[4];
      bool ok = true;
      try {
        geo.ProjectPointGI(1, p, gi);
      } catch (Exception &) {
        ok = false;
      }
      os << ok << " ";
      for (int k = 0; k < 3; k++) put(os, p(k));
      put(os, gi.u);
      put(os, gi.v);
      Vec<3> n = geo.GetNormal(1, p, &gi);
      for (int k = 0; k < 3; k++) put(os, n(k));
      os << "\n";
    }
  }
  WriteFile("project.txt", os.str());
  return 0;
}
