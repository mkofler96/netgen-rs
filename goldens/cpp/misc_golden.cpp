// Golden-data generator for small leftovers: gzip compressed .vol files
// (gzstream), the quadratic polynomials (polynomial.cpp), LinearOptimize
// (linopt.cpp) and the CSG spline tube (csg/spline3d.cpp). Linked against
// netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <linalg.hpp>
#include <opti.hpp>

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

static void put(std::ostringstream &os, double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g ", v);
  os << buf;
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <cube.vol> <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[2];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  {
    Mesh mesh;
    mesh.Load(filesystem::path(argv[1]));
    mesh.Save(filesystem::path(outdir + "/cube.vol.gz"));
  }

  std::ostringstream pol;
  double cs[][6] = {{1, -2, 0.5, -1, 0.3, -2}, {0.2, 1, 1, 0.5, -0.7, 0.25}, {-1, 0.4, -0.3, -2, 0.1, -0.5},
                    {0, 3, -1, -1, 0, 1}};
  for (auto &c : cs) {
    QuadraticPolynomial2V q(c[0], c[1], c[2], c[3], c[4], c[5]);
    put(pol, q.Value(0.3, 0.6));
    put(pol, q.MaxUnitSquare());
    put(pol, q.MaxUnitTriangle());
    QuadraticPolynomial2V s;
    s.Square(LinearPolynomial2V(c[0], c[1], c[2]));
    s.Add(0.5, q);
    put(pol, s.Value(0.7, 0.1));
    put(pol, s.MaxUnitSquare());
    put(pol, s.MaxUnitTriangle());
    QuadraticPolynomial1V q1(c[0], c[1], c[3]);
    put(pol, q1.Value(0.4));
    put(pol, q1.MaxUnitInterval());
    pol << "\n";
  }
  WriteFile("polynomial.txt", pol.str());

  std::ostringstream lo;
  {
    DenseMatrix a(6, 3);
    double av[6][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {-1, 0, 0}, {0, -1, 0}, {-1, -1, -1}};
    double bv[6] = {1, 1, 1, 0.2, 0.3, -0.5};
    Vector b(6), c(3), x(3);
    for (int i = 0; i < 6; i++) {
      for (int j = 0; j < 3; j++) a(i, j) = av[i][j];
      b(i) = bv[i];
    }
    double cv[][3] = {{1, 1, 1}, {-1, 2, 0.5}, {0, -1, 0}, {0.3, 0.2, -1}};
    for (auto &cc : cv) {
      for (int j = 0; j < 3; j++) c(j) = cc[j];
      LinearOptimize(a, b, c, x);
      for (int j = 0; j < 3; j++) put(lo, x(j));
      lo << "\n";
    }
  }
  WriteFile("linopt.txt", lo.str());

  std::ostringstream st;
  {
    spline3d curve;
    curve.AddSegment(Point<3>(1, 0, 0), Point<3>(1, 1, 0.2), Point<3>(0, 1, 0.4));
    curve.AddSegment(Point<3>(0, 1, 0.4), Point<3>(-1, 1, 0.2), Point<3>(-1, 0, 0));
    curve.AddSegment(Point<3>(-1, 0, 0), Point<3>(-1, -1, -0.1), Point<3>(0, -1, 0));
    curve.AddSegment(Point<3>(0, -1, 0), Point<3>(1, -1, 0.1), Point<3>(1, 0, 0));
    splinetube tube(curve, 0.3);
    Point<3> pts[] = {Point<3>(1.2, 0.1, 0.05), Point<3>(-0.4, 0.95, 0.5), Point<3>(0.1, -1.3, 0.2),
                      Point<3>(0.7, 0.7, -0.1)};
    for (auto p : pts) {
      Point<3> q = p;
      double t = curve.ProjectToSpline(q);
      put(st, t);
      for (int k = 0; k < 3; k++) put(st, q(k));
      Point<3> e;
      curve.Evaluate(t + 0.3, e);
      Vec<3> tg;
      curve.EvaluateTangent(t + 0.3, tg);
      for (int k = 0; k < 3; k++) put(st, e(k));
      for (int k = 0; k < 3; k++) put(st, tg(k));
      put(st, tube.CalcFunctionValue(p));
      Vec<3> g;
      tube.CalcGradient(p, g);
      for (int k = 0; k < 3; k++) put(st, g(k));
      Point<3> pp = p;
      tube.Project(pp);
      for (int k = 0; k < 3; k++) put(st, pp(k));
      st << tube.BoxInSolid(BoxSphere<3>(p - Vec<3>(0.05, 0.05, 0.05), p + Vec<3>(0.05, 0.05, 0.05))) << " ";
      st << "\n";
    }
    Point<3> sp = tube.GetSurfacePoint();
    for (int k = 0; k < 3; k++) put(st, sp(k));
    st << "\n";
    Point<3> a = Point<3>(1.3, 0, 0), b = Point<3>(1.25, 0.15, 0.1);
    tube.Project(a);
    tube.Project(b);
    tube.DefineTangentialPlane(a, b);
    Point<2> p2;
    int zone;
    tube.ToPlane(b, p2, 0.1, zone);
    put(st, p2(0));
    put(st, p2(1));
    st << zone << " ";
    Point<3> back;
    tube.FromPlane(Point<2>(0.5, -0.3), back, 0.1);
    for (int k = 0; k < 3; k++) put(st, back(k));
    st << "\n";
  }
  WriteFile("splinetube.txt", st.str());
  return 0;
}
