// Golden-data generator for point location (GetElementOfPoint,
// GetSurfaceElementOfPoint) and field lines (fieldlines.cpp).
//
// Meshes a CSG cube, a CSG sphere curved to second order and 2D
// geometries with triangles and quads, writes them as <case>.vol, loads
// them back (the computations run on the loaded meshes, as the Rust side
// does) and writes <case>.locate.txt (the elements and local coordinates
// of a grid of points) and <case>.lines.txt (field lines for several
// Runge-Kutta types and directions). Linked against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <geometry2d.hpp>
#include <meshing/fieldlines.hpp>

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

// the physical point of local coordinates in a straight element
static Point<3> Physical(const Mesh &mesh, int elnr, const double *lami) {
  if (mesh.GetDimension() == 3) {
    auto el = mesh[ElementIndex::FromNr0(elnr)];
    Vec<3> x = lami[0] * Vec<3>(mesh[el[0]]) + lami[1] * Vec<3>(mesh[el[1]]) + lami[2] * Vec<3>(mesh[el[2]]) +
               (1 - lami[0] - lami[1] - lami[2]) * Vec<3>(mesh[el[3]]);
    return Point<3>(x);
  }
  auto el = mesh[SurfaceElementIndex::FromNr0(elnr)];
  Point<3> p1 = mesh[el[0]], p2 = mesh[el[1]];
  if (el.GetType() == QUAD) {
    Point<3> p3 = mesh[el[2]], p4 = mesh[el[3]];
    double x = lami[0], y = lami[1];
    return Point<3>((1 - x) * (1 - y) * Vec<3>(p1) + x * (1 - y) * Vec<3>(p2) + x * y * Vec<3>(p3) +
                    (1 - x) * y * Vec<3>(p4));
  }
  Point<3> p3 = mesh[el[2]];
  return p1 + lami[0] * (p2 - p1) + lami[1] * (p3 - p1);
}

static std::string Locate(Mesh &mesh) {
  std::ostringstream os;
  Point<3> pmin, pmax;
  mesh.GetBox(pmin, pmax);
  int n = 6;
  for (int i = 0; i <= n; i++)
    for (int j = 0; j <= n; j++)
      for (int k = 0; k <= (mesh.GetDimension() == 3 ? n : 0); k++) {
        Point<3> p;
        for (int c = 0; c < 3; c++) {
          int ic = c == 0 ? i : (c == 1 ? j : k);
          p(c) = pmin(c) - 0.05 * (pmax(c) - pmin(c)) + 1.1 * (pmax(c) - pmin(c)) * ic / n;
        }
        if (mesh.GetDimension() == 2) p(2) = 0;
        double lami[3] = {0, 0, 0};
        if (mesh.GetDimension() == 3) {
          auto ei = mesh.GetElementOfPoint(p, lami, true);
          os << "v " << (ei.IsValid() ? ei.Nr0() : -1);
          if (ei.IsValid())
            for (int c = 0; c < 3; c++) { os << " "; put(os, lami[c]); }
          os << "\n";
        }
        double slami[3] = {0, 0, 0};
        auto sei = mesh.GetSurfaceElementOfPoint(p, slami, true);
        os << "s " << (sei.IsValid() ? sei.Nr0() : -1);
        if (sei.IsValid())
          for (int c = 0; c < 3; c++) { os << " "; put(os, slami[c]); }
        os << "\n";
      }
  return os.str();
}

static std::string Lines(Mesh &mesh) {
  std::ostringstream os;
  std::function<bool(int, const double *, Vec<3> &)> func = [&](int elnr, const double *lami, Vec<3> &v) {
    Point<3> x = Physical(mesh, elnr, lami);
    if (mesh.GetDimension() == 3)
      v = Vec<3>(-x(1) + 0.2, x(0) + 0.1 * x(2), 0.3 + 0.1 * x(2));
    else
      v = Vec<3>(-x(1) + 0.3, x(0) - 0.2, 0);
    return elnr % 5 != 0;
  };
  Point<3> pmin, pmax;
  mesh.GetBox(pmin, pmax);
  Array<Point<3>> starts;
  for (int i = 1; i <= 3; i++)
    for (int j = 1; j <= 3; j++) {
      Point<3> p = pmin + Vec<3>(0.25 * i * (pmax(0) - pmin(0)), 0.25 * j * (pmax(1) - pmin(1)),
                                 0.37 * (pmax(2) - pmin(2)));
      starts.Append(p);
    }
  starts.Append(pmax + Vec<3>(1, 1, 1));
  struct Opt {
    int rk, dir, maxpoints;
    double rel_length, crit;
    int numlines;
  };
  Opt opts[] = {{0, 0, -1, -1, -1, 100}, {1, 1, 40, 0.8, -1, 100}, {2, -1, -1, 0.3, -1, 5},
                {3, 0, 60, -1, 0.15, 100}, {3, 1, -1, 1.5, -1, 3}};
  for (auto &o : opts) {
    FieldLineCalc calc(mesh, func, o.rel_length, o.maxpoints, -1, -1, o.rk, o.dir);
    if (o.crit > 0) calc.SetCriticalValue(o.crit);
    calc.GenerateFieldLines(starts, o.numlines);
    os << "lines rk " << o.rk << " dir " << o.dir << ": " << calc.GetPStart().Size() << " thickness ";
    put(os, calc.GetThickness());
    os << "\n";
    for (int i = 0; i < calc.GetPStart().Size(); i++) {
      for (int c = 0; c < 3; c++) put(os, calc.GetPStart()[i](c));
      for (int c = 0; c < 3; c++) put(os, calc.GetPEnd()[i](c));
      put(os, calc.GetValues()[i]);
      os << "\n";
    }
  }
  return os.str();
}

static void Process(const std::string &name, Mesh &mesh0) {
  std::ostringstream vol;
  mesh0.Save(vol);
  WriteFile(name + ".vol", vol.str());
  Mesh mesh;
  std::istringstream is(vol.str());
  mesh.Load(is);
  WriteFile(name + ".locate.txt", Locate(mesh));
  WriteFile(name + ".lines.txt", Lines(mesh));
  std::printf("%s: %d elements\n", name.c_str(), int(mesh.GetNE() + mesh.GetNSE()));
}

static shared_ptr<Mesh> Csg(const std::string &file, double maxh) {
  std::ifstream ist(indir + "/" + file + ".geo");
  auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
  geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  return mesh;
}

static shared_ptr<Mesh> Geo2d(const std::string &file, bool quad, double maxh) {
  auto geo = make_shared<SplineGeometry2d>();
  geo->Load((indir + "/../../../../geom2d/tests/data/in2d/" + file + ".in2d").c_str());
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.quad = quad;
  mp.maxh = maxh;
  geo->GenerateMesh(mesh, mp);
  return mesh;
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <csg geo directory> <output directory>\n", argv[0]);
    return 1;
  }
  indir = argv[1];
  outdir = argv[2];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  Process("cube", *Csg("cube", 0.4));
  {
    auto mesh = Csg("sphere", 1e10);
    mesh->BuildCurvedElements(&mesh->GetGeometry()->GetRefinement(), 2);
    Process("sphere2", *mesh);
  }
  Process("squarehole", *Geo2d("squarehole", false, 0.3));
  Process("square_quad", *Geo2d("square", true, 0.25));
  return 0;
}
