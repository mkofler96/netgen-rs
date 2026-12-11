// Golden-data generator for the mesh-wide analysis and editing functions of
// meshclass.cpp (crates/meshing meshops.rs): AverageH, Pure*Mesh,
// CalcTotalBad, CalcMinMaxAngle, CheckVolumeMesh, ElementError, Split2Tets,
// SurfaceMeshOrientation, SplitIntoParts, GetSubMesh,
// IdentifyPeriodicBoundaries, ConsistentIdentificationOrdering and
// GetRegionIncidence, ValidateSecondOrder, on a hand-built hex/pyramid grid with two domains, a
// prism layer mesh and a tet mesh.

#include <mystdlib.h>
#include <meshing.hpp>

#include <cstdio>
#include <map>
#include <set>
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

static std::string G(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

static PointIndex P(int i, int j, int k) { return PointIndex(IndexBASE<PointIndex>() + i + 3 * j + 9 * k); }

static void BuildGrid(Mesh &mesh) {
  mesh.SetDimension(3);
  for (int k = 0; k <= 2; k++)
    for (int j = 0; j <= 2; j++)
      for (int i = 0; i <= 2; i++)
        mesh.AddPoint(Point<3>(i + 0.05 * ((j + 2 * k) % 3), j + 0.04 * (k % 2), k + 0.02 * (j % 2)));
  PointIndex center = mesh.AddPoint(Point<3>(1.5, 1.5, 1.5));
  static const int hexfaces[6][4] = {{0, 1, 2, 3}, {4, 7, 6, 5}, {0, 4, 5, 1},
                                     {1, 5, 6, 2}, {2, 6, 7, 3}, {3, 7, 4, 0}};
  for (int ck = 0; ck < 2; ck++)
    for (int cj = 0; cj < 2; cj++)
      for (int ci = 0; ci < 2; ci++) {
        PointIndex q[8] = {P(ci, cj, ck),         P(ci + 1, cj, ck),         P(ci + 1, cj + 1, ck),
                           P(ci, cj + 1, ck),     P(ci, cj, ck + 1),         P(ci + 1, cj, ck + 1),
                           P(ci + 1, cj + 1, ck + 1), P(ci, cj + 1, ck + 1)};
        if (ci == 1 && cj == 1 && ck == 1) {
          for (int f = 0; f < 6; f++) {
            Element el(PYRAMID);
            for (int l = 0; l < 4; l++) el[l] = q[hexfaces[f][l]];
            el[4] = center;
            el.SetIndex(VolumeRegionIndex::FromNr1(ck + 1));
            mesh.AddVolumeElement(el);
          }
        } else {
          Element el(HEX);
          for (int l = 0; l < 8; l++) el[l] = q[l];
          el.SetIndex(VolumeRegionIndex::FromNr1(ck + 1));
          mesh.AddVolumeElement(el);
        }
      }
  const char *names[7] = {"left", "right", "front", "back", "bottom", "top", "interface"};
  int domin[7] = {1, 1, 1, 1, 1, 2, 1}, domout[7] = {0, 0, 0, 0, 0, 0, 2};
  for (int f = 0; f < 7; f++) {
    FaceDescriptor fd(f + 1, domin[f], domout[f], 0);
    mesh.AddFaceDescriptor(fd);
    mesh.SetBCName(f, names[f]);
  }
  auto quad = [&](PointIndex a, PointIndex b, PointIndex c, PointIndex d, int fd) {
    Element2d el(QUAD);
    el[0] = a;
    el[1] = b;
    el[2] = c;
    el[3] = d;
    el.SetIndex(FaceRegionIndex::FromNr1(fd));
    mesh.AddSurfaceElement(el);
  };
  for (int s = 0; s < 2; s++)
    for (int t = 0; t < 2; t++) {
      quad(P(0, s, t), P(0, s, t + 1), P(0, s + 1, t + 1), P(0, s + 1, t), 1);
      quad(P(2, s, t), P(2, s + 1, t), P(2, s + 1, t + 1), P(2, s, t + 1), 2);
      quad(P(s, 0, t), P(s + 1, 0, t), P(s + 1, 0, t + 1), P(s, 0, t + 1), 3);
      quad(P(s, 2, t), P(s, 2, t + 1), P(s + 1, 2, t + 1), P(s + 1, 2, t), 4);
      quad(P(s, t, 0), P(s, t + 1, 0), P(s + 1, t + 1, 0), P(s + 1, t, 0), 5);
      quad(P(s, t, 2), P(s + 1, t, 2), P(s + 1, t + 1, 2), P(s, t + 1, 2), 6);
      quad(P(s, t, 1), P(s + 1, t, 1), P(s + 1, t + 1, 1), P(s, t + 1, 1), 7);
    }
  mesh.SetMaterial(1, "lower");
  mesh.SetMaterial(2, "upper");
}

static void Incidence(std::ostream &os, Mesh &mesh) {
  mesh.UpdateTopology();
  auto inc = mesh.GetRegionIncidence();
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      if (i != j) {
        os << "incidence " << i << " " << j << "\n";
        for (auto row : inc[i][j]) {
          for (int r : row) os << r << " ";
          os << "\n";
        }
      }
}

static void Quality(std::ostream &os, Mesh &mesh) {
  MeshingParameters mp;
  os << "puretet " << mesh.PureTetMesh() << " puretrig " << mesh.PureTrigMesh(0) << " " << mesh.PureTrigMesh(5) << "\n";
  os << "averageh " << G(mesh.AverageH(0)) << " " << G(mesh.AverageH(5)) << "\n";
  if (!mesh.GetNE()) return;
  os << "totalbad " << G(mesh.CalcTotalBad(mp)) << "\n";
  for (int mpow : {2, 3}) {
    mp.opterrpow = mpow;
    os << "totalbad" << mpow << " " << G(mesh.CalcTotalBad(mp)) << "\n";
  }
  mp.opterrpow = 1;
  double ret[4];
  mesh.CalcSurfacesOfNode();  // LegalTet needs its hash tables
  mesh.CalcMinMaxAngle(150, ret);
  os << "minmaxangle " << G(ret[0]) << " " << G(ret[1]) << " " << G(ret[2]) << " " << G(ret[3]) << "\nbad";
  for (ElementIndex ei : mesh.VolumeElements().Range())
    if (mesh.VolumeElement(ei).Flags().badel) os << " " << ei;
  mesh.CheckVolumeMesh();
  os << "\nnegative";
  for (ElementIndex ei : mesh.VolumeElements().Range())
    if (mesh.VolumeElement(ei).Flags().badel) os << " " << ei;
  os << "\nelementerror";
  if (mesh.PureTetMesh())
    for (int i = 1; i <= min(int(mesh.GetNE()), 5); i++) os << " " << G(mesh.ElementError(i, mp));
  os << "\n";
}

static void Grid() {
  {
    Mesh mesh;
    BuildGrid(mesh);
    WriteFile("grid.vol", SaveString(mesh));
    std::ostringstream os;
    Quality(os, mesh);
    Incidence(os, mesh);
    WriteFile("grid.txt", os.str());
  }
  {
    Mesh mesh;
    BuildGrid(mesh);
    mesh.Split2Tets();
    WriteFile("grid_tets.vol", SaveString(mesh));
    std::ostringstream os;
    Quality(os, mesh);
    WriteFile("grid_tets.txt", os.str());
    for (SurfaceElementIndex sei : mesh.SurfaceElements().Range())
      if (sei.Nr0() % 3 == 1) swap(mesh[sei][1], mesh[sei][2]);
    mesh.SurfaceMeshOrientation();
    WriteFile("grid_orient.vol", SaveString(mesh));
  }
  {
    Mesh mesh;
    BuildGrid(mesh);
    mesh.SplitIntoParts();
    WriteFile("grid_parts.vol", SaveString(mesh));
  }
  {
    Mesh mesh;
    BuildGrid(mesh);
    WriteFile("grid_sub.vol", SaveString(*mesh.GetSubMesh("upper", "bottom|left")));
    WriteFile("grid_sub2.vol", SaveString(*mesh.GetSubMesh("lower", "")));
  }
  {
    Mesh mesh;
    BuildGrid(mesh);
    Transformation<3> trans(Vec<3>(2, 0, 0));
    int nr = mesh.IdentifyPeriodicBoundaries("periodic", "left", trans, -1);
    std::ostringstream os;
    os << "nr " << nr << "\n";
    WriteFile("grid_periodic.txt", os.str());
    WriteFile("grid_periodic.vol", SaveString(mesh));
    mesh.ConsistentIdentificationOrdering();
    WriteFile("grid_ordered.vol", SaveString(mesh));
  }
  {
    // periodic in x, close surfaces in z: points get renumbered
    Mesh mesh;
    BuildGrid(mesh);
    auto &id = mesh.GetIdentifications();
    int nrp = id.GetNr("px"), nrc = id.GetNr("cz");
    id.SetType(nrp, Identifications::PERIODIC);
    id.SetType(nrc, Identifications::CLOSESURFACES);
    for (int s = 0; s <= 2; s++)
      for (int t = 0; t <= 2; t++) {
        id.Add(P(2, s, t), P(0, s, t), nrp);
        id.Add(P(t, s, 2), P(t, s, 0), nrc);
      }
    mesh.ConsistentIdentificationOrdering();
    WriteFile("grid_ordered2.vol", SaveString(mesh));
  }
}

static void Loaded(const std::string &name, const std::string &file) {
  Mesh mesh;
  mesh.Load(filesystem::path(file));
  std::ostringstream os;
  Quality(os, mesh);
  Incidence(os, mesh);
  if (!mesh.PureTetMesh()) {
    mesh.Split2Tets();
    WriteFile(name + "_tets.vol", SaveString(mesh));
    Quality(os, mesh);
  }
  WriteFile(name + ".txt", os.str());
}

// second order by hand: midpoints numbered in order of first use, boundary
// midpoints pushed out so that elements invert, then ValidateSecondOrder
static void SecondOrder(const std::string &file) {
  Mesh mesh;
  mesh.Load(filesystem::path(file));
  std::map<std::pair<int, int>, PointIndex> mids;
  auto mid = [&](PointIndex a, PointIndex b) {
    std::pair<int, int> key(min(a.Nr0(), b.Nr0()), max(a.Nr0(), b.Nr0()));
    auto it = mids.find(key);
    if (it != mids.end()) return it->second;
    Point<3> c = Center(mesh[a], mesh[b]);
    PointIndex pi = mesh.AddPoint(c);
    mids[key] = pi;
    return pi;
  };
  static const int tetedges[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
  for (ElementIndex ei : mesh.VolumeElements().Range()) {
    Element el(mesh.VolumeElement(ei));
    Element nel(TET10);
    for (int j = 0; j < 4; j++) nel[j] = el[j];
    for (int j = 0; j < 6; j++) nel[4 + j] = mid(el[tetedges[j][0]], el[tetedges[j][1]]);
    nel.SetIndex(el.GetIndex());
    mesh.SetVolumeElement(ei, nel);
  }
  static const int trigedges[3][2] = {{1, 2}, {0, 2}, {0, 1}};
  size_t nbound = 0;
  std::set<int> boundmid;
  for (SurfaceElementIndex sei : mesh.SurfaceElements().Range()) {
    Element2d el(mesh[sei]);
    Element2d nel(TRIG6);
    for (int j = 0; j < 3; j++) nel[j] = el[j];
    for (int j = 0; j < 3; j++) {
      nel[3 + j] = mid(el[trigedges[j][0]], el[trigedges[j][1]]);
      boundmid.insert(nel[3 + j].Nr0());
    }
    nel.SetIndex(el.GetIndex());
    mesh.SetSurfaceElement(sei, nel);
  }
  for (int pi : boundmid)
    if (pi % 3 == 0) {
      nbound++;
      mesh[PointIndex::FromNr0(pi)](0) += 0.4;
      mesh[PointIndex::FromNr0(pi)](1) -= 0.25;
    }
  mesh.ComputeNVertices();
  std::ostringstream os;
  int wrong = 0;
  for (ElementIndex ei : mesh.VolumeElements().Range())
    if (mesh.VolumeElement(ei).CalcJacobianBadness(mesh.Points()) > 1e10) wrong++;
  os << "moved " << nbound << " wrong " << wrong << "\n";
  const_cast<Refinement &>(mesh.GetGeometry()->GetRefinement()).ValidateSecondOrder(mesh);
  wrong = 0;
  os << "bad";
  for (ElementIndex ei : mesh.VolumeElements().Range()) {
    if (mesh.VolumeElement(ei).Flags().badel) os << " " << ei;
    if (mesh.VolumeElement(ei).CalcJacobianBadness(mesh.Points()) > 1e10) wrong++;
  }
  os << "\nwrong " << wrong << "\n";
  WriteFile("cube_second.txt", os.str());
  WriteFile("cube_second.vol", SaveString(mesh));
}

int main(int argc, char **argv) {
  if (argc < 3) return 1;
  std::string crates = argv[1];
  outdir = argv[2];
  Grid();
  Loaded("cube", crates + "/meshing/tests/data/fieldlines/cube.vol");
  Loaded("closelayer", crates + "/nglib/tests/data/topology/closelayer.vol");
  SecondOrder(crates + "/meshing/tests/data/fieldlines/cube.vol");
  return 0;
}
