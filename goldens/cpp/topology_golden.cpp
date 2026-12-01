// Golden-data generator for the MeshTopology tables (crates/mesh
// meshtopology).
//
// Dumps every table and query of MeshTopology (element edges and faces
// with orientations, surface element faces, segment edges, surface to
// volume elements, face edges, vertex tables, parent edges and faces) for
// loaded meshes (tets, a 2D quad mesh, a prism layer mesh written here) and
// for bisected CSG and 2D meshes with the refinement hierarchy tables
// switched on. Linked against netgen's object files.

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

static void Dump(const std::string &name, Mesh &mesh, bool parents) {
  auto &top = mesh.GetTopology();
  std::ostringstream os;
  os << "edges " << top.GetNEdges() << "\n";
  for (auto e : Range(top.GetNEdges())) {
    auto v = top.GetEdgeVertices(EdgeIndex::FromNr0(e));
    os << v[0].Nr1() << " " << v[1].Nr1();
    auto s = top.GetSegmentOfEdge(EdgeIndex::FromNr0(e));
    os << " seg " << (s.IsValid() ? int(s.Nr0()) : -1);
    os << " ve " << top.GetVerticesEdge(v[0], v[1]).Nr0();
    if (parents) {
      auto [info, nrs] = top.GetParentEdges(EdgeIndex::FromNr0(e));
      os << " pa " << info;
      for (auto n : nrs) os << " " << n.Nr0();
    }
    os << "\n";
  }
  os << "faces " << top.GetNFaces() << "\n";
  for (auto f : Range(top.GetNFaces())) {
    FaceIndex fi = FaceIndex::FromNr0(f);
    for (auto v : top.GetFaceVertices(fi)) os << v.Nr1() << " ";
    auto s = top.GetFace2SurfaceElement(fi);
    os << "surfel " << (s.IsValid() ? int(s.Nr0()) : -1) << " fe";
    Array<int> fe;
    top.GetFaceEdges(f + 1, fe, false);
    for (auto e : fe) os << " " << e;
    os << " feo";
    top.GetFaceEdges(f + 1, fe, true);
    for (auto e : fe) os << " " << e;
    if (parents) {
      auto [info, nrs] = top.GetParentFaces(fi);
      os << " pa " << info;
      for (auto n : nrs) os << " " << n.Nr0();
    }
    os << "\n";
  }
  os << "elements " << mesh.GetNE() << "\n";
  for (auto ei : mesh.VolumeElements().Range()) {
    for (auto e : top.GetEdges(ei)) os << e.Nr0() << " ";
    os << "|";
    for (auto f : top.GetFaces(ei)) os << " " << f.Nr0();
    os << " | eo";
    int ned = MeshTopology::GetNEdges(mesh[ei].GetType());
    for (int k = 0; k < ned; k++) os << " " << top.GetElementEdgeOrientation(ei.Nr1(), k);
    os << " fo";
    int nfa = MeshTopology::GetNFaces(mesh[ei].GetType());
    for (int k = 0; k < nfa; k++) os << " " << top.GetElementFaceOrientation(ei.Nr1(), k);
    if (mesh[ei].GetType() == TET) {
      os << " fs";
      Array<int> fs;
      top.GetElementFaces(ei.Nr1(), fs, true);
      for (auto f : fs) os << " " << f;
    }
    os << "\n";
  }
  os << "surfaceelements " << mesh.GetNSE() << "\n";
  for (auto sei : mesh.SurfaceElements().Range()) {
    for (auto e : top.GetEdges(sei)) os << e.Nr0() << " ";
    os << "| " << top.GetFace(sei).Nr0() << " fo " << top.GetSurfaceElementFaceOrientation2(sei.Nr1()) << " eo";
    int ned = MeshTopology::GetNEdges(mesh[sei].GetType());
    for (int k = 0; k < ned; k++) os << " " << top.GetSurfaceElementEdgeOrientation(sei.Nr1(), k);
    if (mesh.GetDimension() == 3) {
      auto s2v = top.GetSurface2VolumeElement(sei);
      os << " vol " << (s2v[0].IsValid() ? int(s2v[0].Nr0()) : -1) << " "
         << (s2v[1].IsValid() ? int(s2v[1].Nr0()) : -1);
    }
    os << "\n";
  }
  os << "segments " << mesh.GetNSeg() << "\n";
  for (auto si : mesh.LineSegments().Range()) {
    os << top.GetEdge(si).Nr0() << " " << top.GetSegmentEdgeOrientation(si.Nr1()) << " vol";
    Array<ElementIndex> vels;
    top.GetSegmentVolumeElements(si.Nr1(), vels);
    for (auto e : vels) os << " " << e.Nr0();
    os << " surf";
    Array<SurfaceElementIndex> sels;
    top.GetSegmentSurfaceElements(si.Nr1(), sels);
    for (auto e : sels) os << " " << e.Nr0();
    os << "\n";
  }
  os << "vertices " << mesh.GetNP() << "\n";
  for (auto pi : mesh.Points().Range()) {
    for (auto e : top.GetVertexElements(pi)) os << e.Nr0() << " ";
    os << "|";
    for (auto e : top.GetVertexSurfaceElements(pi)) os << " " << e.Nr0();
    os << " |";
    for (auto e : top.GetVertexSegments(pi)) os << " " << e.Nr0();
    os << " |";
    for (auto e : top.GetVertexPointElements(pi)) os << " " << e.Nr0();
    os << "\n";
  }
  WriteFile(name + ".topology.txt", os.str());
}

static void Loaded(const std::string &name, const std::string &file) {
  Mesh mesh;
  mesh.Load(filesystem::path(file));
  Dump(name, mesh, false);
}

static void Hierarchy(const std::string &name, Mesh &mesh, const Refinement &ref, double xmax) {
  mesh.UpdateTopology();
  BisectionOptions opt;
  opt.usemarkedelements = 1;
  Mark(mesh, xmax);
  ref.Bisect(mesh, opt);
  mesh.UpdateTopology();
  auto &top = const_cast<MeshTopology &>(mesh.GetTopology());
  top.SetBuildParentEdges(true);
  top.SetBuildParentFaces(true);
  mesh.SetNextMajorTimeStamp();
  mesh.UpdateTopology();
  Dump(name, mesh, true);
  std::printf("%s: %d points, %d elements\n", name.c_str(), int(mesh.GetNP()), int(mesh.GetNE() + mesh.GetNSE()));
}

int main(int argc, char **argv) {
  if (argc != 4) {
    std::fprintf(stderr, "usage: %s <repo crates directory> <csg geo dir> <output directory>\n", argv[0]);
    return 1;
  }
  std::string crates = argv[1], geodir = argv[2];
  outdir = argv[3];
  static std::ostringstream sink;
  ngcore::testout = &sink;

  Loaded("cube", crates + "/meshing/tests/data/fieldlines/cube.vol");
  Loaded("square_quad", crates + "/meshing/tests/data/fieldlines/square_quad.vol");
  {
    std::ifstream ist(geodir + "/closelayer.geo");
    auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
    geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = 0.5;
    mp.parallel_meshing = false;
    geo->GenerateMesh(mesh, mp);
    WriteFile("closelayer.vol", SaveString(*mesh));
    Loaded("closelayer", outdir + "/closelayer.vol");
  }
  {
    std::ifstream ist(geodir + "/sphere.geo");
    auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
    geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = 1e10;
    mp.parallel_meshing = false;
    geo->GenerateMesh(mesh, mp);
    Hierarchy("sphere_bisect", *mesh, geo->GetRefinement(), 0.0);
  }
  {
    auto geo = make_shared<SplineGeometry2d>();
    geo->Load((crates + "/geom2d/tests/data/in2d/squarehole.in2d").c_str());
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = 0.2;
    geo->GenerateMesh(mesh, mp);
    Hierarchy("squarehole_bisect", *mesh, geo->GetRefinement(), 0.5);
  }
  return 0;
}
