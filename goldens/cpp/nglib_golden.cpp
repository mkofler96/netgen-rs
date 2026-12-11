// Golden-data generator for the nglib interface (crates/nglib).
//
// Drives nglib.cpp's functions the way an nglib user does:
//  - cube: a surface mesh of a cube added point by point, volume meshed
//    with a restricted mesh size (cube.vol), queried (cube.txt), refined
//    (cube.refined.vol) and made second order (cube.refined.second.vol);
//  - stl: cylinder.stl loaded, its edges, surface and volume meshed
//    (stl.edges.vol, stl.surf.vol, stl.vol), made second order with the
//    STL geometry (stl.second.vol);
//  - stladd: a cube added triangle by triangle with its edges
//    (stladd.vol);
//  - 2d: squarehole.in2d meshed (2d.vol, queried in 2d.txt), refined
//    (2d.refined.vol), made second order (2d.second.vol);
//  - merge: cube.vol loaded and stl.vol merged into it (merge.vol, the
//    status in merge.txt).
// Linked against netgen's object files (nglib.cpp included).

#include <mystdlib.h>
#include <meshing.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

namespace nglib {
#include <nglib.h>
}

using namespace netgen;
using namespace nglib;

static std::string indir, outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static Mesh &M(Ng_Mesh *m) { return *(Mesh *)(void *)m; }

static void Save(const std::string &name, Ng_Mesh *m) {
  std::ostringstream os;
  M(m).Save(os);
  WriteFile(name, os.str());
  std::printf("%s: %d points, %d segments, %d surface elements, %d volume elements\n", name.c_str(),
              int(M(m).GetNP()), int(M(m).GetNSeg()), int(M(m).GetNSE()), int(M(m).GetNE()));
}

static const double cube_pts[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                      {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
// outward oriented
static const int cube_trigs[12][3] = {{1, 3, 2}, {1, 4, 3}, {5, 6, 7}, {5, 7, 8}, {1, 2, 6}, {1, 6, 5},
                                      {2, 3, 7}, {2, 7, 6}, {3, 4, 8}, {3, 8, 7}, {4, 1, 5}, {4, 5, 8}};

static void put(std::ostringstream &os, double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g ", v);
  os << buf;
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

  Ng_Init();

  // cube
  {
    Ng_Mesh *m = Ng_NewMesh();
    for (auto &p : cube_pts) {
      double x[3] = {p[0], p[1], p[2]};
      Ng_AddPoint(m, x);
    }
    for (auto &t : cube_trigs) {
      int pi[3] = {t[0], t[1], t[2]};
      Ng_AddSurfaceElement(m, NG_TRIG, pi);
    }
    Ng_Meshing_Parameters mp;
    mp.maxh = 0.4;
    double pmin[3] = {0, 0, 0}, pmax[3] = {0.5, 0.5, 0.5};
    Ng_RestrictMeshSizeBox(m, pmin, pmax, 0.2);
    double p[3] = {1, 1, 1};
    Ng_RestrictMeshSizePoint(m, p, 0.15);
    Ng_GenerateVolumeMesh(m, &mp);
    Save("cube.vol", m);
    std::ostringstream os;
    os << Ng_GetNP(m) << " " << Ng_GetNSE(m) << " " << Ng_GetNE(m) << "\n";
    for (int i = 1; i <= Ng_GetNP(m); i++) {
      double x[3];
      Ng_GetPoint(m, i, x);
      for (double v : x) put(os, v);
      os << "\n";
    }
    for (int i = 1; i <= Ng_GetNSE(m); i++) {
      int pi[NG_SURFACE_ELEMENT_MAXPOINTS];
      int et = Ng_GetSurfaceElement(m, i, pi);
      os << et << ":";
      for (int j = 0; j < 3; j++) os << " " << pi[j];
      os << "\n";
    }
    for (int i = 1; i <= Ng_GetNE(m); i++) {
      int pi[NG_VOLUME_ELEMENT_MAXPOINTS];
      int et = Ng_GetVolumeElement(m, i, pi);
      os << et << ":";
      for (int j = 0; j < 4; j++) os << " " << pi[j];
      os << "\n";
    }
    WriteFile("cube.txt", os.str());
    Ng_Uniform_Refinement(m);
    Save("cube.refined.vol", m);
    Ng_Generate_SecondOrder(m);
    Save("cube.refined.second.vol", m);
    Ng_DeleteMesh(m);
  }

  // stl
  {
    Ng_STL_Geometry *geo = Ng_STL_LoadGeometry((indir + "/cylinder.stl").c_str(), 0);
    int res = Ng_STL_InitSTLGeometry(geo);
    std::printf("stl init: %d\n", res);
    Ng_Mesh *m = Ng_NewMesh();
    Ng_Meshing_Parameters mp;
    mp.maxh = 0.2;
    Ng_STL_MakeEdges(geo, m, &mp);
    Save("stl.edges.vol", m);
    Ng_STL_GenerateSurfaceMesh(geo, m, &mp);
    Save("stl.surf.vol", m);
    Ng_GenerateVolumeMesh(m, &mp);
    Save("stl.vol", m);
    Ng_Generate_SecondOrder(m);
    Save("stl.second.vol", m);
  }

  // stladd
  {
    Ng_STL_Geometry *geo = Ng_STL_NewGeometry();
    for (auto &t : cube_trigs) {
      double p1[3], p2[3], p3[3];
      for (int k = 0; k < 3; k++) {
        p1[k] = cube_pts[t[0] - 1][k];
        p2[k] = cube_pts[t[1] - 1][k];
        p3[k] = cube_pts[t[2] - 1][k];
      }
      Ng_STL_AddTriangle(geo, p1, p2, p3, nullptr);
    }
    const int edges[12][2] = {{1, 2}, {2, 3}, {3, 4}, {4, 1}, {5, 6}, {6, 7},
                              {7, 8}, {8, 5}, {1, 5}, {2, 6}, {3, 7}, {4, 8}};
    for (auto &e : edges) {
      double p1[3], p2[3];
      for (int k = 0; k < 3; k++) {
        p1[k] = cube_pts[e[0] - 1][k];
        p2[k] = cube_pts[e[1] - 1][k];
      }
      Ng_STL_AddEdge(geo, p1, p2);
    }
    int res = Ng_STL_InitSTLGeometry(geo);
    std::printf("stladd init: %d\n", res);
    Ng_Mesh *m = Ng_NewMesh();
    Ng_Meshing_Parameters mp;
    mp.maxh = 0.35;
    Ng_STL_MakeEdges(geo, m, &mp);
    Ng_STL_GenerateSurfaceMesh(geo, m, &mp);
    Ng_GenerateVolumeMesh(m, &mp);
    Save("stladd.vol", m);
  }

  // 2d
  {
    Ng_Geometry_2D *geo = Ng_LoadGeometry_2D((indir + "/squarehole.in2d").c_str());
    Ng_Meshing_Parameters mp;
    mp.maxh = 0.1;
    Ng_Mesh *m;
    Ng_GenerateMesh_2D(geo, &m, &mp);
    Save("2d.vol", m);
    std::ostringstream os;
    os << Ng_GetNP_2D(m) << " " << Ng_GetNE_2D(m) << " " << Ng_GetNSeg_2D(m) << "\n";
    for (int i = 1; i <= Ng_GetNP_2D(m); i++) {
      double x[2];
      Ng_GetPoint_2D(m, i, x);
      put(os, x[0]);
      put(os, x[1]);
      os << "\n";
    }
    for (int i = 1; i <= Ng_GetNE_2D(m); i++) {
      int pi[NG_SURFACE_ELEMENT_MAXPOINTS], mat;
      int et = Ng_GetElement_2D(m, i, pi, &mat);
      os << et << " " << mat << ":";
      for (int j = 0; j < 3; j++) os << " " << pi[j];
      os << "\n";
    }
    for (int i = 1; i <= Ng_GetNSeg_2D(m); i++) {
      int pi[2], mat;
      Ng_GetSegment_2D(m, i, pi, &mat);
      os << mat << ": " << pi[0] << " " << pi[1] << "\n";
    }
    WriteFile("2d.txt", os.str());
    Ng_2D_Uniform_Refinement(geo, m);
    Save("2d.refined.vol", m);
    Ng_2D_Generate_SecondOrder(geo, m);
    Save("2d.second.vol", m);
  }

  // merge
  {
    Ng_Mesh *m = Ng_LoadMesh((outdir + "/cube.vol").c_str());
    int res = Ng_MergeMesh(m, (outdir + "/stl.vol").c_str());
    Save("merge.vol", m);
    WriteFile("merge.txt", std::to_string(res) + "\n");
  }
  return 0;
}
