// Golden-data generator for the interactive STL doctor functions (crates/stl
// doctor_edit.rs): selecting edges, lines and clusters and setting their
// status, undo, the nearest defined edge, batch status changes, the edge
// data, edges and AVL edge files, external edges (by selection, from edges,
// from lines and geometry lines, in the vicinity), the vicinity, moving the
// selected point, neighbour angles, and the marked triangles file.
//
// Usage: stldoctor_edit_golden <stl dir> <out dir>
// It works in <out dir>, since upstream reads and writes edges.ng and
// markedtrigs.ng in the working directory; per file it leaves
// <file>.edit.txt (the log), <file>.edgedata, <file>.edges.ng,
// <file>.markedtrigs.ng and <file>.avl (an input it generates).

#include <mystdlib.h>
#include <meshing.hpp>
#include <stlgeom/stlgeom.hpp>

namespace netgen {
extern STLParameters stlparam;
}

#include <unistd.h>

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace netgen;

static std::string indir;

static std::string G(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

static void St(std::ostream &os, const std::string &label, STLGeometry &geo) {
  os << label << " conf " << geo.EdgeDataList().GetNConfEdges() << "\n";
  for (int i = 1; i <= geo.GetNTE(); i++) os << geo.GetTopEdge(i).GetStatus();
  os << "\n";
}

static void Ext(std::ostream &os, const std::string &label, STLGeometry &geo) {
  os << label << " ext " << geo.NOExternalEdges() << "\n";
  for (int i = 1; i <= geo.NOExternalEdges(); i++)
    os << geo.GetExternalEdge(i)[0] << " " << geo.GetExternalEdge(i)[1] << " ";
  os << "\n";
}

static void Sel(std::ostream &os, const std::string &label, STLGeometry &geo) {
  auto &sel = geo.SelectedMultiEdge();
  os << label << " sel " << sel.Size() << "\n";
  for (size_t i = 0; i < sel.Size(); i++) os << sel[i][0] << " " << sel[i][1] << " ";
  os << "\n";
}

static void Edges(std::ostream &os, const std::string &label, STLGeometry &geo) {
  os << label << " edges " << geo.GetNE() << "\n";
  for (int i = 1; i <= geo.GetNE(); i++) {
    STLEdge e = geo.GetEdge(i);
    os << e.PNum(1) << " " << e.PNum(2) << " " << e.LeftTrig() << " " << e.RightTrig() << "\n";
  }
}

static void Lines(std::ostream &os, STLGeometry &geo) {
  os << "lines " << geo.GetNLines() << "\n";
  for (int i = 1; i <= geo.GetNLines(); i++) {
    STLLine *l = geo.GetLine(i);
    os << l->NP() << ":";
    for (int j = 1; j <= l->NP(); j++) os << " " << l->PNum(j);
    os << "\n";
  }
}

static void Vic(std::ostream &os, const std::string &label, STLGeometry &geo) {
  os << label << " vicinity";
  for (int i = 1; i <= geo.GetNT(); i++)
    if (geo.Vicinity(i)) os << " " << i;
  os << "\n";
}

// the edge branch of VisualSceneSTLMeshing::MouseDblClick
static void SelectEdge(STLGeometry &geo, int trig, int node) {
  geo.SetSelectTrig(trig);
  geo.SetNodeOfSelTrig(node);
  auto &t = geo.GetTriangle(trig);
  IVec<2> ep(t.PNumMod(node), t.PNumMod(node + 1));
  if (stldoctor.selectmode == 1) geo.BuildSelectedEdge(ep);
  if (stldoctor.selectmode == 3)
    geo.BuildSelectedMultiEdge(ep);
  else if (stldoctor.selectmode == 4)
    geo.BuildSelectedCluster(ep);
  switch (stldoctor.edgeselectmode) {
  case 1: geo.STLDoctorUndefinedEdge(); break;
  case 2: geo.STLDoctorConfirmEdge(); break;
  case 3: geo.STLDoctorCandidateEdge(); break;
  case 4: geo.STLDoctorExcludeEdge(); break;
  default: break;
  }
}

static void WriteAvl(const std::string &name, STLGeometry &geo) {
  auto &t1 = geo.GetTriangle(1);
  auto &t2 = geo.GetTriangle(geo.GetNT());
  std::vector<Point<3>> pts;
  for (int j = 1; j <= 3; j++) pts.push_back(geo.GetPoint(t1.PNum(j)));
  for (int j = 1; j <= 3; j++) pts.push_back(geo.GetPoint(t2.PNum(j)));
  pts.push_back(geo.GetBoundingBox().PMax() + Vec<3>(0.5, 0.5, 0.5));
  std::ofstream f(name, std::ios::binary);
  f << "AVL EDGE FILE\nRECORDS=1\nUNITS=9\nEDGE NODE NUMBERS\n 1 2 3 -1 4 5 -6 7 1\nUNITS=7\n";
  for (int dir = 1; dir <= 3; dir++) {
    f << "EDGE POINT COORD IN DIR " << dir << "\n";
    for (auto &p : pts) {
      char buf[64];
      // zero padded, except the last direction: there the stream skips the
      // first field's leading blank and every field is read one character
      // late (upstream quirk)
      std::snprintf(buf, sizeof(buf), dir < 3 ? "%012.9f" : "%12.9f", p(dir - 1) / 1000);
      f << buf;
    }
    f << "\n";
  }
}

static void Run(const std::string &file) {
  std::ifstream ist(indir + "/" + file + ".stl");
  auto geo = shared_ptr<STLGeometry>(STLTopology::Load(ist));
  stldoctor.selectmode = 0;
  stldoctor.edgeselectmode = 0;
  stldoctor.showvicinity = 0;
  stldoctor.vicinity = 0;
  stldoctor.dirtytrigfact = 0.001;
  geo->SetSelectTrig(0);
  geo->SetNodeOfSelTrig(1);
  std::ostringstream os;
  int nt = geo->GetNT();
  int T[5] = {1, nt / 3 + 1, nt / 2 + 1, (2 * nt) / 3 + 1, nt};

  geo->STLDoctorBuildEdges(stlparam);
  St(os, "build", *geo);
  Edges(os, "build", *geo);

  // single edges
  stldoctor.selectmode = 1;
  int modes[5] = {2, 3, 4, 1, 2};
  for (int k = 0; k < 5; k++) {
    stldoctor.edgeselectmode = modes[k];
    SelectEdge(*geo, T[k], k % 3 + 1);
    St(os, "select " + std::to_string(k), *geo);
    Sel(os, "select " + std::to_string(k), *geo);
  }
  geo->UndoEdgeChange();
  St(os, "undo", *geo);
  geo->UndoEdgeChange();
  St(os, "undo again", *geo);
  geo->SetSelectTrig(T[1]);
  geo->SetNodeOfSelTrig(2);
  geo->STLDoctorConfirmEdge();
  St(os, "confirm", *geo);
  geo->STLDoctorExcludeEdge();
  St(os, "exclude", *geo);
  geo->STLDoctorCandidateEdge();
  St(os, "candidate", *geo);
  geo->SetNodeOfSelTrig(3);
  geo->STLDoctorUndefinedEdge();
  St(os, "undefined", *geo);
  geo->SetNodeOfSelTrig(0);
  geo->STLDoctorConfirmEdge();
  St(os, "node 0", *geo);
  geo->SetSelectTrig(nt + 1);
  geo->SetNodeOfSelTrig(1);
  geo->STLDoctorConfirmEdge();
  St(os, "invalid trig", *geo);
  geo->UndoEdgeChange();
  St(os, "undo", *geo);

  // nearest defined edge
  for (int k = 0; k < 5; k++)
    for (int node = 1; node <= 3; node++) {
      geo->SetSelectTrig(T[k]);
      geo->SetNodeOfSelTrig(node);
      IVec<2> e = geo->GetNearestSelectedDefinedEdge();
      os << "nearest " << T[k] << " " << node << " " << e[0] << " " << e[1] << "\n";
    }

  // lines
  stldoctor.selectmode = 3;
  stldoctor.edgeselectmode = 0;
  for (int k = 0; k < 5; k++)
    for (int node = 1; node <= 3; node++) {
      SelectEdge(*geo, T[k], node);
      Sel(os, "line " + std::to_string(T[k]) + " " + std::to_string(node), *geo);
    }
  stldoctor.edgeselectmode = 4;
  SelectEdge(*geo, T[2], 1);
  St(os, "line exclude", *geo);
  Sel(os, "line exclude", *geo);
  geo->UndoEdgeChange();
  St(os, "undo", *geo);
  stldoctor.edgeselectmode = 3;
  SelectEdge(*geo, T[4], 2);
  St(os, "line candidate", *geo);

  // clusters
  stldoctor.selectmode = 4;
  stldoctor.edgeselectmode = 0;
  for (int k = 0; k < 5; k++)
    for (int node = 1; node <= 3; node++) {
      SelectEdge(*geo, T[k], node);
      Sel(os, "cluster " + std::to_string(T[k]) + " " + std::to_string(node), *geo);
    }
  stldoctor.edgeselectmode = 3;
  SelectEdge(*geo, T[3], 1);
  St(os, "cluster candidate", *geo);
  Sel(os, "cluster candidate", *geo);
  stldoctor.edgeselectmode = 1;
  SelectEdge(*geo, T[0], 3);
  St(os, "cluster undefined", *geo);
  Sel(os, "cluster undefined", *geo);

  // batch changes
  geo->STLDoctorConfirmCandidateEdges();
  St(os, "confirm candidates", *geo);
  geo->STLDoctorConfirmedToCandidateEdges();
  St(os, "confirmed to candidates", *geo);
  geo->STLDoctorEraseCandidateEdges();
  St(os, "erase candidates", *geo);
  geo->UndoEdgeChange();
  St(os, "undo", *geo);
  geo->STLDoctorDirtyEdgesToCandidates();
  St(os, "dirty to candidates", *geo);
  geo->STLDoctorLongLinesToCandidates();
  St(os, "long lines to candidates", *geo);
  geo->STLDoctorSetAllUndefinedEdges();
  St(os, "all undefined", *geo);
  geo->UndoEdgeChange();
  St(os, "undo", *geo);

  // edge data
  geo->STLDoctorConfirmCandidateEdges();
  St(os, "confirm candidates", *geo);
  geo->SaveEdgeData(file + ".edgedata");
  geo->STLDoctorSetAllUndefinedEdges();
  geo->LoadEdgeData(file + ".edgedata");
  St(os, "load edge data", *geo);
  geo->UndoEdgeChange();
  St(os, "undo", *geo);
  geo->LoadEdgeData(file + ".edgedata");
  St(os, "load edge data", *geo);

  // edges file
  geo->ExportEdges();
  geo->STLDoctorSetAllUndefinedEdges();
  geo->ImportEdges();
  St(os, "import edges", *geo);
  std::rename("edges.ng", (file + ".edges.ng").c_str());
  {
    auto &t = geo->GetTriangle(T[2]);
    Array<Point<3>> eps;
    eps.Append(geo->GetPoint(t.PNum(1)));
    eps.Append(geo->GetPoint(t.PNum(2)));
    eps.Append(geo->GetPoint(t.PNum(3)));
    eps.Append(geo->GetPoint(t.PNum(1)));
    geo->AddEdges(eps);
    St(os, "add edges", *geo);
    eps.Append(geo->GetBoundingBox().PMax() + Vec<3>(1, 1, 1));
    eps.Append(geo->GetPoint(t.PNum(2)));
    geo->STLDoctorSetAllUndefinedEdges();
    geo->AddEdges(eps);
    St(os, "add edges missing point", *geo);
  }

  // AVL file
  WriteAvl(file + ".avl", *geo);
  geo->STLDoctorSetAllUndefinedEdges();
  geo->ImportExternalEdges((file + ".avl").c_str());
  St(os, "import avl", *geo);
  geo->UndoEdgeChange();
  St(os, "undo", *geo);
  geo->LoadEdgeData(file + ".edgedata");
  St(os, "load edge data", *geo);

  // edges and lines from the statuses
  geo->STLDoctorBuildEdges(stlparam);
  St(os, "rebuild", *geo);
  Edges(os, "rebuild", *geo);
  geo->LinkEdges(stlparam);
  Lines(os, *geo);

  // external edges
  geo->BuildExternalEdgesFromEdges();
  Ext(os, "from edges", *geo);
  geo->SetSelectTrig(T[2]);
  geo->SetNodeOfSelTrig(1);
  for (int node = 1; node <= 3; node++) {
    geo->SetNodeOfSelTrig(node);
    geo->DeleteExternalEdgeAtSelected();
    Ext(os, "delete at selected", *geo);
  }
  geo->AddExternalEdgeAtSelected();
  Ext(os, "add at selected", *geo);
  geo->AddExternalEdgeAtSelected();
  Ext(os, "add at selected again", *geo);
  geo->UndoExternalEdges();
  Ext(os, "undo", *geo);
  geo->UndoExternalEdges();
  Ext(os, "undo again", *geo);
  if (geo->NOExternalEdges()) {
    IVec<2> e = geo->GetExternalEdge(1);
    geo->AddExternalEdge(e[0], e[1]);
    Ext(os, "add duplicate", *geo);
    geo->DeleteExternalEdge(e[1], e[0]);
    Ext(os, "delete reversed", *geo);
    os << "is external " << geo->IsExternalEdge(e[0], e[1]) << " " << geo->IsExternalEdge(e[1], e[0]) << " "
       << geo->IsExternalEdge(1, 1) << "\n";
  }
  geo->DeleteExternalEdge(1, 1);
  Ext(os, "delete missing", *geo);
  geo->StoreExternalEdges();
  geo->DeleteDirtyExternalEdges();
  Ext(os, "delete dirty", *geo);
  geo->RestoreExternalEdges();
  Ext(os, "restore", *geo);
  while (geo->NOExternalEdges()) {
    IVec<2> e = geo->GetExternalEdge(geo->NOExternalEdges());
    geo->DeleteExternalEdge(e[0], e[1]);
  }
  geo->AddClosedLinesToExternalEdges();
  Ext(os, "closed lines", *geo);
  stldoctor.dirtytrigfact = 0.3;
  geo->AddLongLinesToExternalEdges();
  Ext(os, "long lines", *geo);
  stldoctor.dirtytrigfact = 0.001;
  geo->AddAllNotSingleLinesToExternalEdges();
  Ext(os, "not single lines", *geo);
  geo->DeleteDirtyExternalEdges();
  Ext(os, "delete dirty", *geo);
  while (geo->NOExternalEdges()) {
    IVec<2> e = geo->GetExternalEdge(1);
    geo->DeleteExternalEdge(e[0], e[1]);
  }
  for (int k = 0; k < 5; k++)
    for (int node = 1; node <= 3; node++) {
      geo->SetSelectTrig(T[k]);
      geo->SetNodeOfSelTrig(node);
      geo->AddExternalEdgesFromGeomLine();
      Ext(os, "geom line " + std::to_string(T[k]) + " " + std::to_string(node), *geo);
    }
  geo->BuildExternalEdgesFromEdges();

  // vicinity
  stldoctor.showvicinity = 1;
  stldoctor.vicinity = 2;
  geo->CalcVicinity(T[2]);
  Vic(os, "calc", *geo);
  geo->DeleteExternalEdgeInVicinity();
  Ext(os, "delete in vicinity", *geo);
  {
    Array<int> vic;
    geo->GetVicinity(T[3], 3, vic);
    os << "get vicinity";
    for (size_t i = 0; i < vic.Size(); i++) os << " " << vic[i];
    os << "\n";
  }
  stldoctor.vicinity = 0;
  geo->CalcVicinity(T[0]);
  Vic(os, "calc 0", *geo);
  stldoctor.vicinity = 1;
  geo->CalcVicinity(nt + 1);
  Vic(os, "calc invalid", *geo);
  stldoctor.showvicinity = 0;
  geo->CalcVicinity(T[4]);
  Vic(os, "calc hidden", *geo);
  geo->DeleteExternalEdgeInVicinity();
  Ext(os, "delete in hidden vicinity", *geo);
  geo->UseExternalEdges();
  Edges(os, "use external", *geo);

  // neighbour angles
  for (int k = 0; k < 5; k++) {
    int st = T[k];
    for (int i = 1; i <= geo->NONeighbourTrigs(st); i++) {
      int nb = geo->NeighbourTrig(st, i);
      os << "angle " << st << " " << nb << " " << G(180. / M_PI * geo->GetAngle(st, nb)) << " "
         << G(180. / M_PI * geo->GetGeomAngle(st, nb)) << "\n";
    }
  }

  // move points
  for (int k = 0; k < 5; k++) {
    geo->SetSelectTrig(T[k]);
    geo->SetNodeOfSelTrig(k % 3 + 1);
    geo->MoveSelectedPointToMiddle();
    geo->MoveSelectedPointToMiddle();
    int p = geo->GetTriangle(T[k]).PNum(k % 3 + 1);
    Point<3> pp = geo->GetPoint(p);
    os << "moved " << p << " " << G(pp(0)) << " " << G(pp(1)) << " " << G(pp(2)) << "\n";
  }
  geo->SetSelectTrig(0);
  geo->MoveSelectedPointToMiddle();

  // marked triangles
  geo->InitMarkedTrigs();
  for (int i = 1; i <= nt; i++) geo->SetMarkedTrig(i, i % 5 == 0 ? 1 : (i % 7 == 0 ? 2 : 0));
  {
    auto &t = geo->GetTriangle(T[4]);
    geo->AddMarkedSeg(geo->GetPoint(t.PNum(1)), geo->GetPoint(t.PNum(2)));
    geo->AddMarkedSeg(t.center, geo->GetPoint(t.PNum(3)));
  }
  geo->SaveMarkedTrigs();
  geo->InitMarkedTrigs();
  geo->LoadMarkedTrigs();
  std::rename("markedtrigs.ng", (file + ".markedtrigs.ng").c_str());
  os << "marked";
  for (int i = 1; i <= nt; i++)
    if (geo->IsMarkedTrig(i)) os << " " << i << ":" << geo->IsMarkedTrig(i);
  os << "\nsegs " << geo->GetNMarkedSegs() << "\n";
  for (int i = 1; i <= geo->GetNMarkedSegs(); i++) {
    Point<3> a, b;
    geo->GetMarkedSeg(i, a, b);
    os << G(a(0)) << " " << G(a(1)) << " " << G(a(2)) << " " << G(b(0)) << " " << G(b(1)) << " " << G(b(2)) << "\n";
  }

  std::ofstream f(file + ".edit.txt", std::ios::binary);
  f << os.str();
}

int main(int argc, char **argv) {
  if (argc < 3) return 1;
  char buf[PATH_MAX];
  if (!realpath(argv[1], buf)) return 1;
  indir = buf;
  if (chdir(argv[2]) != 0) return 1;
  for (const char *file : {"cube", "cylinder", "part1", "hinge"}) Run(file);
  return 0;
}
