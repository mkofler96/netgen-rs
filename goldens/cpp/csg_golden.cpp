// Golden-data generator for CSG geometries (crates/csg).
//
// Parses .geo files with ParseCSG (and FindIdenticSurfaces, like netgen's
// loader) and meshes them with CSGeometry::GenerateMesh up to each stage:
// <case>.points.vol after the special points, <case>.edges.vol after the
// edges, <case>.surf.vol after the surfaces, <case>.vol the volume mesh.
// <case>.specpoints.txt lists the analysed special points. <case>.txt holds
// the error if meshing threw. Linked against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>
#include <meshing/bcfunctions.hpp>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

namespace netgen {
extern CSGeometry *ParseCSG(istream &istr, CSGeometry *instance);
extern DLL_HEADER Array<SpecialPoint> global_specpoints;
}  // namespace netgen

using namespace netgen;

static std::string indir, outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static shared_ptr<CSGeometry> LoadGeo(const std::string &file) {
  std::ifstream ist(indir + "/" + file + ".geo");
  auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
  geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());
  return geo;
}

static void Run(const std::string &name, const std::string &file, double maxh) {
  struct Stage {
    int end;
    const char *suffix;
  };
  for (auto st : {Stage{MESHCONST_ANALYSE, ".points.vol"}, Stage{MESHCONST_MESHEDGES, ".edges.vol"},
                  Stage{MESHCONST_OPTSURFACE, ".surf.vol"}, Stage{MESHCONST_OPTVOLUME, ".vol"}}) {
    auto geo = LoadGeo(file);
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = maxh;
    mp.perfstepsend = st.end;
    mp.parallel_meshing = false;
    try {
      geo->GenerateMesh(mesh, mp);
      std::ostringstream os;
      mesh->Save(os);
      WriteFile(name + st.suffix, os.str());
      std::printf("%s%s: %d points, %d segments, %d surface elements, %d volume elements\n", name.c_str(), st.suffix,
                  int(mesh->GetNP()), int(mesh->GetNSeg()), int(mesh->GetNSE()), int(mesh->GetNE()));
    } catch (const std::exception &e) {
      WriteFile(name + st.suffix + ".txt", std::string(e.what()) + "\n");
      std::printf("%s%s: error %s\n", name.c_str(), st.suffix, e.what());
    }
    if (st.end == MESHCONST_ANALYSE) {
      std::ostringstream os;
      char buf[512];
      for (auto &sp : global_specpoints) {
        std::snprintf(buf, sizeof(buf), "%.17g %.17g %.17g  v %.17g %.17g %.17g  l %d u %d s %d %d o %d %d\n",
                      sp.p(0), sp.p(1), sp.p(2), sp.v(0), sp.v(1), sp.v(2), sp.layer, int(sp.unconditional), sp.s1,
                      sp.s2, sp.s1_orig, sp.s2_orig);
        os << buf;
      }
      WriteFile(name + ".specpoints.txt", os.str());
    }
  }
}

// The volume mesh refined (<case>.refined.vol, if refine), made second
// order (<case>.second.vol) and curved to order 3 (<case>.curved3.vol with
// the evaluations in <case>.eval3.txt), each from a fresh mesh.
static void RunRefine(const std::string &name, double maxh, bool refine) {
  auto mesh_of = [&](shared_ptr<CSGeometry> &geo) {
    geo = LoadGeo(name);
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = maxh;
    mp.parallel_meshing = false;
    geo->GenerateMesh(mesh, mp);
    return mesh;
  };
  auto save = [&](const std::string &suffix, Mesh &mesh) {
    std::ostringstream os;
    mesh.Save(os);
    WriteFile(name + suffix, os.str());
  };
  shared_ptr<CSGeometry> geo;
  if (refine) {
    auto mesh = mesh_of(geo);
    geo->GetRefinement().Refine(*mesh);
    save(".refined.vol", *mesh);
  }
  {
    auto mesh = mesh_of(geo);
    geo->GetRefinement().MakeSecondOrder(*mesh);
    save(".second.vol", *mesh);
  }
  for (bool rational : {false, true}) {
  auto mesh = mesh_of(geo);
  mesh->BuildCurvedElements(&geo->GetRefinement(), rational ? 2 : 3, rational);
  std::string tag = rational ? "rational" : "curved3";
  std::string etag = rational ? ".evalr.txt" : ".eval3.txt";
  save("." + tag + ".vol", *mesh);
  std::ostringstream ev;
  char buf[64];
  auto put = [&](double v) {
    std::snprintf(buf, sizeof(buf), "%.17g ", v);
    ev << buf;
  };
  auto &ce = mesh->GetCurvedElements();
  for (int i = 0; i < int(mesh->GetNSeg()); i++)
    for (double xi : {0.2, 0.7}) {
      Point<3> x;
      Vec<3> d;
      ce.CalcSegmentTransformation(xi, SegmentIndex::FromNr0(i), x, d);
      for (int k = 0; k < 3; k++) put(x(k));
      for (int k = 0; k < 3; k++) put(d(k));
      ev << "\n";
    }
  for (int i = 0; i < int(mesh->GetNSE()); i++)
    for (auto xi : {Point<2>(0.2, 0.3), Point<2>(1.0 / 3, 1.0 / 3), Point<2>(0.6, 0.1)}) {
      Point<3> x;
      Mat<3, 2> d;
      ce.CalcSurfaceTransformation(xi, SurfaceElementIndex::FromNr0(i), x, d);
      for (int k = 0; k < 3; k++) put(x(k));
      for (int k = 0; k < 3; k++)
        for (int l = 0; l < 2; l++) put(d(k, l));
      ev << "\n";
    }
  for (int i = 0; i < int(mesh->GetNE()); i++)
    for (auto xi : {Point<3>(0.1, 0.2, 0.3), Point<3>(0.25, 0.25, 0.25), Point<3>(0.3, 0.1, 0.5)}) {
      Point<3> x;
      Mat<3, 3> d;
      ce.CalcElementTransformation(xi, ElementIndex::FromNr0(i), x, d);
      for (int k = 0; k < 3; k++) put(x(k));
      for (int k = 0; k < 3; k++)
        for (int l = 0; l < 3; l++) put(d(k, l));
      ev << "\n";
    }
  WriteFile(name + etag, ev.str());
  }
  std::printf("%s: refined/second/curved\n", name.c_str());
}

// The triangle approximation (CalcTriangleApproximation(0.01, 8)) of each
// top level object: points, normals and triangles in <case>.triapprox.txt.
static void RunTriApprox(const std::string &name) {
  auto geo = LoadGeo(name);
  geo->CalcTriangleApproximation(0.01, 8);
  std::ostringstream os;
  char buf[512];
  for (int i = 0; i < geo->GetNTopLevelObjects(); i++) {
    const TriangleApproximation *ta = geo->GetTriApprox(i);
    os << "object " << i << " " << ta->GetNP() << " " << ta->GetNT() << "\n";
    for (int k = 0; k < ta->GetNP(); k++) {
      auto p = ta->GetPoint(k);
      auto n = ta->GetNormal(k);
      std::snprintf(buf, sizeof(buf), "%.17g %.17g %.17g  %.17g %.17g %.17g\n", p(0), p(1), p(2), n(0), n(1), n(2));
      os << buf;
    }
    for (int k = 0; k < ta->GetNT(); k++) {
      auto &t = ta->GetTriangle(k);
      os << t.SurfaceIndex() << ": " << t[0] << " " << t[1] << " " << t[2] << "\n";
    }
  }
  WriteFile(name + ".triapprox.txt", os.str());
}

// A spline surface patch on the plane z = 0 inside a cube, added the way
// the Python binding's AddSplineSurface does, meshed: <name>.vol.
static void RunSplineSurface(const std::string &name, bool spline3) {
  std::istringstream ist("algebraic3d\nsolid cube = orthobrick (-1, -1, -1; 1, 1, 1);\ntlo cube;\n");
  auto geo = shared_ptr<CSGeometry>(ParseCSG(ist, nullptr));
  auto base = make_shared<Plane>(Point<3>(0, 0, 0), Vec<3>(0, 0, 1));
  auto cuts = make_shared<Array<shared_ptr<OneSurfacePrimitive>>>();
  auto surf = make_shared<SplineSurface>(base, cuts);
  double pts[5][3] = {{-0.5, -0.5, 0}, {-0.5, 0.5, 0}, {0.5, 0.5, 0}, {0.5, -0.5, 0}, {0.8, 0, 0.1}};
  for (auto &p : pts) surf->AppendPoint(Point<3>(p[0], p[1], p[2]));
  std::string bc[4] = {"left", "top", "right", "bottom"};
  surf->AppendSegment(make_shared<LineSeg<3>>(surf->GetPoint(0), surf->GetPoint(1)), bc[0], -1);
  surf->AppendSegment(make_shared<LineSeg<3>>(surf->GetPoint(1), surf->GetPoint(2)), bc[1], 0.2);
  if (spline3)
    surf->AppendSegment(make_shared<SplineSeg3<3>>(surf->GetPoint(2), surf->GetPoint(4), surf->GetPoint(3)), bc[2], -1);
  else
    surf->AppendSegment(make_shared<LineSeg<3>>(surf->GetPoint(2), surf->GetPoint(3)), bc[2], -1);
  surf->AppendSegment(make_shared<LineSeg<3>>(surf->GetPoint(3), surf->GetPoint(0)), bc[3], -1);
  // CSGeometry.AddSplineSurface of the Python binding
  auto cuttings = surf->CreateCuttingSurfaces();
  geo->AddSurfaces(surf.get());
  Solid *sol = new Solid(surf.get());
  for (auto cut : *cuttings) {
    geo->AddSurfaces(cut.get());
    sol = new Solid(Solid::SECTION, sol, new Solid(cut.get()));
  }
  int tlonr = geo->SetTopLevelObject(sol, surf.get());
  geo->GetTopLevelObject(tlonr)->SetBCProp(surf->GetBase()->GetBCProperty());
  geo->GetTopLevelObject(tlonr)->SetBCName(surf->GetBase()->GetBCName());
  geo->GetTopLevelObject(tlonr)->SetMaxH(surf->GetBase()->GetMaxH());
  for (auto spline : surf->GetSplines()) geo->AddUserPoint(spline->GetPoint(0));
  geo->AddSplineSurface(surf);
  geo->FindIdenticSurfaces(1e-8 * geo->MaxSize());

  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = 0.5;
  mp.parallel_meshing = false;
  try {
    geo->GenerateMesh(mesh, mp);
    std::ostringstream os;
    mesh->Save(os);
    WriteFile(name + ".vol", os.str());
    std::printf("%s: %d points, %d elements\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNE()));
  } catch (const std::exception &e) {
    WriteFile(name + ".vol.txt", std::string(e.what()) + "\n");
    std::printf("%s: error %s\n", name.c_str(), e.what());
  }
}

// Generalized cylinder over a B-spline cross section and the 2D curves,
// evaluated at sample points: gencyl.txt.
static void RunGenCyl() {
  std::ostringstream os;
  char buf[256];
  auto put = [&](double v) {
    std::snprintf(buf, sizeof(buf), "%.17g ", v);
    os << buf;
  };
  BSplineCurve2d bs;
  double cp[8][2] = {{1, 0}, {0.8, 0.6}, {0, 1}, {-0.7, 0.7}, {-1.2, 0}, {-0.7, -0.7}, {0, -1}, {0.7, -0.8}};
  for (auto &c : cp) bs.AddPoint(Point<2>(c[0], c[1]));
  GeneralizedCylinder gc(bs, Point<3>(0.1, 0.2, 0.3), Vec<3>(1, 0, 0), Vec<3>(0, 0.6, 0.8));
  double pts[6][3] = {{0.5, 0.1, 0.2}, {1.5, -0.3, 0.7}, {-0.4, 0.9, -0.2}, {0, 0, 0}, {-1.3, 0.2, 1}, {0.3, -1.1, 0.4}};
  put(gc.HesseNorm()); put(gc.MaxCurvature()); os << "\n";
  auto sp = gc.GetSurfacePoint();
  put(sp(0)); put(sp(1)); put(sp(2)); os << "\n";
  for (auto &q : pts) {
    Point<3> p(q[0], q[1], q[2]);
    put(gc.CalcFunctionValue(p));
    Vec<3> g;
    gc.CalcGradient(p, g);
    for (int i = 0; i < 3; i++) put(g(i));
    Mat<3> h;
    gc.CalcHesse(p, h);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) put(h(i, j));
    Point<3> pp = p;
    gc.Project(pp);
    for (int i = 0; i < 3; i++) put(pp(i));
    put(gc.MaxCurvatureLoc(p, 0.5));
    BoxSphere<3> box(p - Vec<3>(0.1, 0.1, 0.1), p + Vec<3>(0.1, 0.1, 0.1));
    os << gc.BoxInSolid(box) << " ";
    gc.Reduce(box);
    Point<2> p2(q[0], q[1]);
    put(bs.ProjectParam(p2));
    gc.UnReduce();
    put(bs.ProjectParam(p2));
    os << "\n";
  }
  CircleCurve2d circ(Point<2>(0.5, -0.5), 2);
  QuadraticCurve2d quad;
  std::istringstream qs("1 2 0.5 0.1 -0.2 -1");
  quad.Read(qs);
  for (auto &q : pts) {
    Point<2> p(q[0], q[1]);
    Vec<2> n;
    Point<2> pc = p;
    circ.Project(pc);
    circ.NormalVector(p, n);
    put(pc(0)); put(pc(1)); put(n(0)); put(n(1));
    Point<2> pq = p;
    quad.Project(pq);
    quad.NormalVector(p, n);
    put(pq(0)); put(pq(1)); put(n(0)); put(n(1));
    os << "\n";
  }
  WriteFile("gencyl.txt", os.str());
}

// The volume mesh Z-refined (ZRefinement, as the Python binding calls it):
// <case>.zref.vol.
static void RunZRefine(const std::string &name, double maxh) {
  auto geo = LoadGeo(name);
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  ZRefinementOptions opt;
  opt.minref = 5;
  ZRefinement(*mesh, geo.get(), opt);
  std::ostringstream os;
  mesh->Save(os);
  WriteFile(name + ".zref.vol", os.str());
  std::printf("%s zref: %d points, %d elements\n", name.c_str(), int(mesh->GetNP()), int(mesh->GetNE()));
}

// The anisotropic clusters of a meshed (and with zref Z-refined) geometry:
// <case>.clusters.txt.
static void RunClusters(const std::string &name, double maxh, bool zref) {
  auto geo = LoadGeo(name);
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  if (zref) {
    ZRefinementOptions opt;
    ZRefinement(*mesh, geo.get(), opt);
  }
  mesh->UpdateTopology();
  auto &top = mesh->GetTopology();
  auto &cl = mesh->GetClusters();
  std::ostringstream os;
  int nv = mesh->GetNV(), ned = top.GetNEdges(), nfa = top.GetNFaces(), ne = mesh->GetNE();
  os << nv << " " << ned << " " << nfa << " " << ne << "\n";
  for (int i = 1; i <= nv; i++) os << cl.GetVertexRepresentant(i) << (i % 20 ? " " : "\n");
  os << "\n";
  for (int i = 1; i <= ned; i++) os << cl.GetEdgeRepresentant(i) << (i % 20 ? " " : "\n");
  os << "\n";
  for (int i = 1; i <= nfa; i++) os << cl.GetFaceRepresentant(i) << (i % 20 ? " " : "\n");
  os << "\n";
  for (int i = 1; i <= ne; i++) os << cl.GetElementRepresentant(i) << (i % 20 ? " " : "\n");
  os << "\n";
  WriteFile(name + (zref ? ".zref" : "") + ".clusters.txt", os.str());
}

// The volume mesh's surface points smoothed by the Jacobian badness of
// their volume elements (MeshOptimize2d::ImproveVolumeMesh, no callers
// upstream): <case>.improvevol.vol.
static void RunImproveVolume(const std::string &name, double maxh) {
  auto geo = LoadGeo(name);
  auto mesh = make_shared<Mesh>();
  mesh->SetGeometry(geo);
  MeshingParameters mp;
  mp.maxh = maxh;
  mp.parallel_meshing = false;
  geo->GenerateMesh(mesh, mp);
  MeshOptimize2d opt(*mesh);
  opt.ImproveVolumeMesh();
  std::ostringstream os;
  mesh->Save(os);
  WriteFile(name + ".improvevol.vol", os.str());
}

// specials.cpp: the cube mesh cut off around the sphere's surface mesh
// (CutOffAndCombine, cutoff.vol) and the sphere mesh mapped radially
// (HelmholtzMesh with ri 0.5, ra 0.8, rinf 2, helmholtz.vol).
static void RunSpecials() {
  auto mesh_of = [&](const std::string &name, double maxh, int end) {
    auto geo = LoadGeo(name);
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = maxh;
    mp.perfstepsend = end;
    mp.parallel_meshing = false;
    geo->GenerateMesh(mesh, mp);
    return mesh;
  };
  auto save = [&](const std::string &file, Mesh &mesh) {
    std::ostringstream os;
    mesh.Save(os);
    WriteFile(file, os.str());
  };
  auto cube = mesh_of("cube", 0.3, MESHCONST_OPTVOLUME);
  auto sphere = mesh_of("sphere", 0.3, MESHCONST_OPTSURFACE);
  CutOffAndCombine(*cube, *sphere);
  save("cutoff.vol", *cube);
  auto sv = mesh_of("sphere", 1e10, MESHCONST_OPTVOLUME);
  // HelmholtzMesh reads the radii from the console
  std::istringstream radii("0.5 0.8 2");
  auto *old = std::cin.rdbuf(radii.rdbuf());
  std::ostringstream sink;
  auto *oldout = std::cout.rdbuf(sink.rdbuf());
  HelmholtzMesh(*sv);
  std::cin.rdbuf(old);
  std::cout.rdbuf(oldout);
  save("helmholtz.vol", *sv);
}

// Boundary numbers from face colours (bcfunctions.cpp) on <name>'s surface
// mesh, automatically and with a profile: <name>.bccolours.txt.
static void RunBcColours(const std::string &name) {
  std::ostringstream os;
  for (bool profile : {false, true}) {
    auto geo = LoadGeo(name);
    auto mesh = make_shared<Mesh>();
    mesh->SetGeometry(geo);
    MeshingParameters mp;
    mp.maxh = 0.3;
    mp.perfstepsend = MESHCONST_OPTSURFACE;
    mp.parallel_meshing = false;
    geo->GenerateMesh(mesh, mp);
    for (auto i : mesh->FaceDescriptors().Range()) {
      int k = i.Nr0();
      if (k % 4 != 3)
        mesh->GetFaceDescriptor(i).SetSurfColour(Vec<4>((k % 3) * 0.5, k % 2, 0, 1));
    }
    if (profile) {
      std::string f = outdir + "/bc.ocf";
      std::ofstream(f) << "# test\nboundary_colours 2\n5 1 0 0\n7 0 0 1\n";
      AutoColourBcProps(*mesh, f.c_str());
      std::remove(f.c_str());
    } else
      AutoColourBcProps(*mesh, nullptr);
    for (auto i : mesh->FaceDescriptors().Range()) os << mesh->GetFaceDescriptor(i).BCProperty() << " ";
    os << "\n";
  }
  WriteFile(name + ".bccolours.txt", os.str());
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
  Run("sphere", "sphere", 1e10);
  Run("cylinder", "cylinder", 1e10);
  Run("cone", "cone", 1e10);
  Run("torus", "torus", 1e10);
  Run("ellipsoid", "ellipsoid", 1e10);
  Run("cubemcyl", "cubemcyl", 1e10);
  Run("sphereincube", "sphereincube", 1e10);
  Run("cubemsphere", "cubemsphere", 1e10);
  Run("twocubes", "twocubes", 1e10);
  Run("boxcyl", "boxcyl", 1e10);
  Run("matrix", "matrix", 1e10);
  Run("lshape3d", "lshape3d", 1e10);
  Run("ortho", "ortho", 1e10);
  Run("period", "period", 1e10);
  Run("shaft", "shaft", 1e10);
  Run("cubeandspheres", "cubeandspheres", 1e10);
  Run("trafo", "trafo", 1e10);
  Run("ellipticcone", "ellipticcone", 1e10);
  Run("ellipticcyl", "ellipticcyl", 1e10);
  Run("fichera", "fichera", 1e10);
  Run("manyholes", "manyholes", 1e10);
  Run("sculpture", "sculpture", 1e10);
  Run("revolution", "revolution", 1e10);
  Run("extrusion", "extrusion", 1e10);
  Run("polytet", "polytet", 1e10);
  Run("polypyramid", "polypyramid", 0.4);
  Run("boundarycondition", "boundarycondition", 1e10);
  Run("circle_on_cube", "circle_on_cube", 1e10);
  Run("cubeandring", "cubeandring", 1e10);
  Run("cylsphere", "cylsphere", 1e10);
  Run("twobricks", "twobricks", 1e10);
  Run("twocyl", "twocyl", 1e10);
  Run("closelayer", "closelayer", 0.3);
  Run("closelayertlo", "closelayertlo", 0.3);
  Run("closeshell", "closeshell", 0.4);
  for (auto n : {"cube", "sphere", "cylinder", "cone", "torus", "ellipsoid", "boxcyl", "ellipticcone", "ellipticcyl",
                 "revolution", "extrusion", "twocubes", "cubemsphere"})
    RunTriApprox(n);
  RunGenCyl();
  RunSpecials();
  RunBcColours("closelayer");
  RunBcColours("period");
  RunImproveVolume("sphere", 1e10);
  RunImproveVolume("cylinder", 1e10);
  RunClusters("cube", 0.3, false);
  RunClusters("closelayer", 0.3, false);
  RunClusters("zreflevels", 0.4, true);
  RunZRefine("zreflevels", 0.4);
  RunZRefine("zrefslices", 0.4);
  RunSplineSurface("splinesurf_lines", false);
  RunSplineSurface("splinesurf_spline", true);
  RunRefine("sphere", 1e10, true);
  RunRefine("cylinder", 1e10, true);
  return 0;
}
