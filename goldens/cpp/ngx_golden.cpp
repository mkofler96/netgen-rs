// Golden-data generator for the NGSolve mesh interface (crates/nglib ngx):
// Ngx_Mesh (nginterface_v2.cpp) and the Ng_* functions of nginterface.cpp.
//
// Dumps elements of every dimension, nodes, face edges, element
// transformations with Jacobians and Hessians, point location, orders,
// clusters and the 1-based Ng_* queries for a curved CSG sphere, a 2D quad
// mesh, a periodic cube, a bisected sphere with the hierarchy tables, and
// an hp-refined L-shape. Linked against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <geometry2d.hpp>
#include <nginterface.h>
#define HAVE_NETGEN_SOURCES
#include <nginterface_v2.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

namespace netgen {
extern CSGeometry *ParseCSG(istream &istr, CSGeometry *instance);
extern shared_ptr<Mesh> mesh;
}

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

template <int DIM> static void DumpElements(std::ostringstream &os, Ngx_Mesh &m) {
  int n = m.GetNElements(DIM);
  os << "elements" << DIM << " " << n << "\n";
  for (int i = 0; i < n; i++) {
    auto el = m.GetElement<DIM>(i);
    os << int(el.GetType()) << " " << el.index << " " << el.mat << " " << m.GetElementIndex<DIM>(i) << " p";
    for (size_t j = 0; j < el.points.Size(); j++) os << " " << el.points[j];
    os << " v";
    for (size_t j = 0; j < el.vertices.Size(); j++) os << " " << el.vertices[j];
    os << " e";
    for (auto e : el.edges) os << " " << e;
    os << " f";
    for (auto f : el.faces) os << " " << f;
    os << " fa";
    for (size_t j = 0; j < el.facets.Size(); j++) os << " " << el.facets[j];
    // the newest vertex of unrefined elements is left uninitialized upstream
    os << " c " << el.is_curved << "\n";
  }
}

static void Dump(const std::string &name, Ngx_Mesh &m, bool hier) {
  std::ostringstream os;
  int dim = m.GetDimension();
  os << "dim " << dim << " levels " << m.GetNLevels() << " nvl";
  for (int l = 0; l <= m.GetNLevels(); l++) os << " " << m.GetNVLevel(l);
  os << " nodes";
  for (int nt = 0; nt < 4; nt++) os << " " << m.GetNNodes(nt);
  os << " np " << m.GetNP() << " curve " << m.GetCurveOrder() << "\n";
  DumpElements<0>(os, m);
  DumpElements<1>(os, m);
  DumpElements<2>(os, m);
  if (dim == 3) DumpElements<3>(os, m);
  for (int cd = 0; cd < 3; cd++) os << "mat" << cd << " " << m.GetMaterialCD<0>(0) << "|";
  os << m.GetMaterialCD<1>(0) << "|" << m.GetMaterialCD<2>(0) << "|" << m.GetMaterialCD<3>(0) << "\n";
  os << "vertexnodes\n";
  for (int v = 0; v < m.GetNNodes(0); v++) {
    auto node = m.GetNode<0>(v);
    for (size_t j = 0; j < node.elements.Size(); j++) os << node.elements[j] << " ";
    os << "|";
    for (size_t j = 0; j < node.bnd_elements.Size(); j++) os << " " << node.bnd_elements[j];
    int par[2];
    m.GetParentNodes(v, par);
    os << " par " << par[0] << " " << par[1] << "\n";
  }
  os << "edgenodes\n";
  for (int e = 0; e < m.GetNNodes(1); e++) {
    auto node = m.GetNode<1>(e);
    os << node.vertices[0] << " " << node.vertices[1];
    if (hier) {
      auto [info, nrs] = m.GetParentEdges(e);
      os << " pa " << info << " " << nrs[0] << " " << nrs[1] << " " << nrs[2];
    }
    os << "\n";
  }
  os << "facenodes\n";
  for (int f = 0; f < m.GetNNodes(2); f++) {
    auto node = m.GetNode<2>(f);
    for (size_t j = 0; j < node.vertices.Size(); j++) os << node.vertices[j] << " ";
    os << "s " << node.surface_el << " fe";
    auto fe = m.GetFaceEdges(f);
    for (size_t j = 0; j < fe.Size(); j++) os << " " << fe[j];
    if (hier) {
      auto [info, nrs] = m.GetParentFaces(f);
      os << " pa " << info << " " << nrs[0] << " " << nrs[1] << " " << nrs[2] << " " << nrs[3];
    }
    os << "\n";
  }
  os << "parents";
  int nel = dim == 3 ? m.GetNElements(3) : m.GetNElements(2);
  for (int i = 0; i < nel; i++) os << " " << m.GetParentElement(i);
  os << "\nsparents";
  for (int i = 0; i < m.GetNElements(2); i++) os << " " << m.GetParentSElement(i);
  os << "\ntrafo\n";
  double xi3[][3] = {{0.2, 0.3, 0.1}, {0.25, 0.25, 0.25}, {0.6, 0.1, 0.2}};
  if (dim == 3)
    for (int i = 0; i < m.GetNElements(3); i += 3)
      for (auto &xi : xi3) {
        double x[3], dx[9], ddx[27];
        m.ElementTransformation<3, 3>(i, xi, x, dx);
        m.MultiElementHesse<3, 3, double>(i, 1, xi, 3, ddx, 27);
        for (auto v : x) put(os, v);
        for (auto v : dx) put(os, v);
        for (auto v : ddx) put(os, v);
        os << "\n";
      }
  double xi2[][2] = {{0.2, 0.3}, {0.5, 0.25}};
  for (int i = 0; i < m.GetNElements(2); i += 2)
    for (auto &xi : xi2) {
      double x[3], dx[6], ddx[12];
      if (dim == 3) {
        m.ElementTransformation<2, 3>(i, xi, x, dx);
        m.MultiElementHesse<2, 3, double>(i, 1, xi, 2, ddx, 12);
        for (int k = 0; k < 3; k++) put(os, x[k]);
        for (int k = 0; k < 6; k++) put(os, dx[k]);
        for (int k = 0; k < 12; k++) put(os, ddx[k]);
      } else {
        m.ElementTransformation<2, 2>(i, xi, x, dx);
        m.MultiElementHesse<2, 2, double>(i, 1, xi, 2, ddx, 8);
        for (int k = 0; k < 2; k++) put(os, x[k]);
        for (int k = 0; k < 4; k++) put(os, dx[k]);
        for (int k = 0; k < 8; k++) put(os, ddx[k]);
      }
      os << "\n";
    }
  for (int i = 0; i < m.GetNElements(1); i += 2) {
    double xi[1] = {0.3}, x[3], dx[3];
    if (dim == 3) {
      m.ElementTransformation<1, 3>(i, xi, x, dx);
      for (int k = 0; k < 3; k++) put(os, x[k]);
      for (int k = 0; k < 3; k++) put(os, dx[k]);
    } else {
      m.ElementTransformation<1, 2>(i, xi, x, dx);
      for (int k = 0; k < 2; k++) put(os, x[k]);
      for (int k = 0; k < 2; k++) put(os, dx[k]);
    }
    os << "\n";
  }
  os << "multi\n";
  {
    double mxi3[9] = {0.2, 0.3, 0.1, 0.25, 0.25, 0.25, 0.6, 0.1, 0.2};
    double mxi2[4] = {0.2, 0.3, 0.5, 0.25};
    double mxi1[2] = {0.3, 0.8};
    if (dim == 3)
      for (int i = 0; i < m.GetNElements(3); i += 5) {
        double x[9], dx[27];
        m.MultiElementTransformation<3, 3>(i, 3, mxi3, 3, x, 3, dx, 9);
        for (auto v : x) put(os, v);
        for (auto v : dx) put(os, v);
        os << "\n";
      }
    for (int i = 0; i < m.GetNElements(2); i += 3) {
      double x[6], dx[12];
      if (dim == 3) {
        m.MultiElementTransformation<2, 3>(i, 2, mxi2, 2, x, 3, dx, 6);
        for (auto v : x) put(os, v);
        for (auto v : dx) put(os, v);
      } else {
        m.MultiElementTransformation<2, 2>(i, 2, mxi2, 2, x, 2, dx, 4);
        for (int k = 0; k < 4; k++) put(os, x[k]);
        for (int k = 0; k < 8; k++) put(os, dx[k]);
      }
      os << "\n";
    }
    for (int i = 0; i < m.GetNElements(1); i += 3) {
      double x[6], dx[6];
      if (dim == 3) {
        m.MultiElementTransformation<1, 3>(i, 2, mxi1, 1, x, 3, dx, 3);
        for (auto v : x) put(os, v);
        for (auto v : dx) put(os, v);
      } else {
        m.MultiElementTransformation<1, 2>(i, 2, mxi1, 1, x, 2, dx, 2);
        for (int k = 0; k < 4; k++) put(os, x[k]);
        for (int k = 0; k < 4; k++) put(os, dx[k]);
      }
      os << "\n";
    }
  }
  os << "find\n";
  {
    Point<3> pmin, pmax;
    m.GetMesh()->GetBox(pmin, pmax);
    for (int i = 0; i <= 4; i++) {
      double t = 0.1 + 0.2 * i;
      double p[3] = {pmin(0) + t * (pmax(0) - pmin(0)), pmin(1) + (1 - t) * (pmax(1) - pmin(1)),
                     pmin(2) + 0.5 * (pmax(2) - pmin(2))};
      double lami[3] = {0, 0, 0};
      int e = dim == 3 ? m.FindElementOfPoint<3>(p, lami, true, nullptr, 0, 1e-4)
                       : m.FindElementOfPoint<2>(p, lami, true, nullptr, 0, 1e-4);
      os << e;
      for (int k = 0; k < dim; k++) { os << " "; put(os, lami[k]); }
      double l1[3] = {0, 0, 0};
      int e1 = m.FindElementOfPoint<1>(p, l1, false, nullptr, 0, 1e-4);
      os << " | " << e1 << "\n";
    }
  }
  os << "ng\n";
  os << Ng_GetNE() << " " << Ng_GetNSE() << "\n";
  for (int i = 1; i <= Ng_GetNE(); i++) {
    int epi[20], np;
    auto t = Ng_GetElement(i, epi, &np);
    os << int(t);
    for (int j = 0; j < np; j++) os << " " << epi[j];
    os << " idx " << Ng_GetElementIndex(i) << " cv " << Ng_IsElementCurved(i) << " ed";
    int ed[12], ori[12];
    int ned = Ng_GetElement_Edges(i, ed, ori);
    for (int j = 0; j < ned; j++) os << " " << ed[j] << ":" << ori[j];
    os << " fa";
    int fa[6], fo[6];
    int nfa = Ng_GetElement_Faces(i, fa, fo);
    for (int j = 0; j < nfa; j++) os << " " << fa[j] << ":" << fo[j];
    os << " o " << m.GetElementOrder(i);
    if (dim == 3 && i < Ng_GetNE()) {
      os << " cl";
      int nodes[200];
      int nn = Ng_GetClosureNodes(3, i, 15, nodes);
      for (int j = 0; j < nn; j++) os << " " << nodes[2 * j] << ":" << nodes[2 * j + 1];
    }
    int pa[2];
    Ng_GetParentNodes(i, pa);
    os << " pn " << pa[0] << " " << pa[1];
    os << "\n";
  }
  for (int i = 1; i <= Ng_GetNSE(); i++) {
    int epi[20], np;
    auto t = Ng_GetSurfaceElement(i, epi, &np);
    os << int(t);
    for (int j = 0; j < np; j++) os << " " << epi[j];
    int in, out;
    Ng_GetSurfaceElementNeighbouringDomains(i, in, out);
    os << " idx " << Ng_GetSurfaceElementIndex(i) << " dom " << in << " " << out << " sn "
       << m.GetSurfaceElementSurfaceNumber(i) << " fd " << m.GetSurfaceElementFDNumber(i);
    int fo = 0;  // left unset in 2D
    os << " face " << Ng_GetSurfaceElement_Face(i, &fo) << ":" << fo;
    if (dim == 2) os << " seg " << Ng_GetSegmentIndex(i);
    os << "\n";
  }
  os << "vse";
  for (int v = 1; v <= std::min(Ng_GetNV(), 30); v++) {
    int els[200];
    int n = Ng_GetVertex_SurfaceElements(v, els);
    os << " " << v << ":";
    for (int j = 0; j < n; j++) os << " " << els[j];
  }
  os << "\nclusters";
  for (int v = 1; v <= std::min(Ng_GetNV(), 20); v++) os << " " << m.GetClusterRepVertex(v);
  os << "\nident " << m.GetNIdentifications();
  for (int id = 0; id < m.GetNIdentifications(); id++) {
    os << " t " << m.GetIdentificationType(id) << " pv";
    auto pv = m.GetPeriodicVertices(id);
    size_t npv = pv.Size();
    auto *pd = pv.Release();
    for (size_t j = 0; j < npv; j++) os << " " << pd[j][0] << "-" << pd[j][1];
    delete[] pd;
    int ne = Ng_GetNPeriodicEdges(id + 1);
    std::vector<int> pe(2 * ne);
    Ng_GetPeriodicEdges(id + 1, pe.data());
    os << " pe";
    for (int j = 0; j < ne; j++) os << " " << pe[2 * j] << "-" << pe[2 * j + 1];
  }
  os << "\n";
  if (Ng_GetNSE() >= 2) {
    Ng_SetSurfaceElementOrders(1, 3, 2);
    Ng_SetSurfaceElementOrder(2, 4);
    int ox, oy;
    os << "sorder " << Ng_GetSurfaceElementOrder(1) << " " << m.GetSurfaceElementOrder(2);
    for (int i : {1, 2}) {
      Ng_GetSurfaceElementOrders(i, &ox, &oy);
      os << " " << ox << " " << oy;
    }
    os << "\n";
  }
  WriteFile(name + ".ngx.txt", os.str());
  std::printf("%s: %d elements\n", name.c_str(), Ng_GetNE());
}

static shared_ptr<Mesh> Csg(const std::string &file, double maxh) {
  std::ifstream ist(file);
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

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <repo crates directory> <output directory>\n", argv[0]);
    return 1;
  }
  std::string crates = argv[1];
  outdir = argv[2];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  {
    netgen::mesh = Csg(crates + "/csg/tests/data/geo/sphere.geo", 1e10);
    Ngx_Mesh m(netgen::mesh);
    m.UpdateTopology();
    m.Curve(3);
    Dump("sphere_curved", m, false);
  }
  {
    auto geo = make_shared<SplineGeometry2d>();
    geo->Load((crates + "/geom2d/tests/data/in2d/square.in2d").c_str());
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.quad = true;
    mp.maxh = 0.25;
    geo->GenerateMesh(mesh, mp);
    netgen::mesh = mesh;
    Ngx_Mesh m(mesh);
    m.UpdateTopology();
    m.Curve(2);
    Dump("square_quad", m, false);
  }
  {
    netgen::mesh = Csg(crates + "/nglib/tests/data/bisect/periodcube.geo", 0.5);
    Ngx_Mesh m(netgen::mesh);
    m.UpdateTopology();
    Dump("periodcube", m, false);
  }
  {
    netgen::mesh = Csg(crates + "/csg/tests/data/geo/sphere.geo", 1e10);
    Ngx_Mesh m(netgen::mesh);
    m.EnableTable("parentedges", true);
    m.EnableTable("parentfaces", true);
    m.UpdateTopology();
    for (int i = 0; i < m.GetNElements(3); i++) {
      auto el = m.GetElement<3>(i);
      double c = 0;
      for (size_t j = 0; j < el.vertices.Size(); j++) c += m.GetPoint(el.vertices[j])[0];
      m.SetRefinementFlag<3>(i, c < 0);
    }
    for (int i = 0; i < m.GetNElements(2); i++) {
      auto el = m.GetElement<2>(i);
      double c = 0;
      for (size_t j = 0; j < el.vertices.Size(); j++) c += m.GetPoint(el.vertices[j])[0];
      m.SetRefinementFlag<2>(i, c < 0);
    }
    m.Refine(NG_REFINE_H, false);
    Dump("sphere_refined", m, true);
  }
  {
    netgen::mesh = Csg(crates + "/nglib/tests/data/hp/lshape3d_hp.geo", 0.5);
    Ngx_Mesh m(netgen::mesh);
    m.UpdateTopology();
    m.HPRefinement(1, 0.125, true, false);
    std::ostringstream os;
    for (int i = 0; i < m.GetNElements(3); i++)
      os << m.GetHPElementLevel(i, 1) << m.GetHPElementLevel(i, 2) << m.GetHPElementLevel(i, 3) << " ";
    os << "\n";
    WriteFile("lshape3d_hp.levels.txt", os.str());
    Dump("lshape3d_hp", m, false);
  }
  return 0;
}
