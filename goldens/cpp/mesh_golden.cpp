// Golden-data generator for the netgen-mesh port.
//
// Built against the real netgen sources (see goldens/build.sh). For every case
// it writes three files into the output directory:
//
//   <case>.vol         input: a mesh built through the C++ API and saved with
//                      Mesh::Save, or a hand-written file in an older format
//   <case>.dump        the state of a fresh Mesh after Mesh::Load(<case>.vol)
//   <case>.resave.vol  Mesh::Save of that loaded mesh
//
// The Rust test (crates/mesh/tests/golden.rs) loads <case>.vol, prints the same
// dump and requires both the dump and its own .vol output to be identical.
// Doubles in the dump are the 16 hex digits of their IEEE-754 bits; names are
// written as <length>:<bytes>.

#include <mystdlib.h>
// the dump reads Identifications' tables directly; their accessors are not
// exported from libnglib
#define private public
#include <meshing.hpp>
#undef private

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

using namespace netgen;

static uint64_t state = 0x2545f4914f6cdd1dULL;
static uint64_t next_u64() {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return state;
}
static double rnd() { return double(next_u64() >> 11) / double(1ULL << 53) * 2.0 - 1.0; }
static int rndint(int n) { return int((next_u64() >> 33) % uint64_t(n)); }
static bool chance(int percent) { return rndint(100) < percent; }

// coordinates and parameters: plain random, exact binary fractions (ties in
// decimal rounding), huge, tiny, signed zero
static double rcoord() {
  switch (rndint(8)) {
  case 0: return rndint(2048) / 64.0 - 16.0;
  case 1: return rnd() * 1e12;
  case 2: return rnd() * 1e-9;
  case 3: return rndint(3) == 0 ? -0.0 : 0.0;
  case 4: return 1.234375 * (rndint(2) ? 1 : -1) * std::ldexp(1.0, rndint(40) - 20);
  default: return rnd() * 10;
  }
}

static const char *names[] = {"inlet", "outlet", "wall", "default", "", "steel alloy", "air", "x_1", "copper"};
static std::string rname() { return names[rndint(9)]; }
static const char *tokens[] = {"left", "right", "top", "bottom", "default", "a_b", "cyl"};
static std::string rtoken() { return tokens[rndint(7)]; }

// ---- dump --------------------------------------------------------------

struct Out {
  std::ostringstream s;
  Out &d(double x) {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    char buf[24];
    std::snprintf(buf, sizeof buf, " %016llx", (unsigned long long)u);
    s << buf;
    return *this;
  }
  Out &i(long long x) {
    s << " " << x;
    return *this;
  }
  Out &n(const std::string &x) {
    s << " " << x.size() << ":" << x;
    return *this;
  }
  Out &w(const char *x) {
    s << x;
    return *this;
  }
  Out &nl() {
    s << "\n";
    return *this;
  }
};

static void Dump(const Mesh &mesh, Out &o) {
  o.w("dimension").i(mesh.GetDimension()).w(" geomtype").i(int(mesh.geomtype)).nl();

  o.w("points").i(mesh.GetNP()).nl();
  for (PointIndex pi : mesh.Points().Range()) {
    const MeshPoint &p = mesh[pi];
    o.w("p").d(p(0)).d(p(1)).d(p(2)).i(p.GetLayer()).i(int(p.Type())).d(p.Singularity()).nl();
  }

  o.w("facedescriptors").i(mesh.GetNFD()).nl();
  for (int k = 1; k <= mesh.GetNFD(); k++) {
    const FaceRegion &fd = mesh.GetFaceDescriptor(FaceRegionIndex::FromNr1(k));
    auto c = fd.SurfColour();
    o.w("fd").i(fd.SurfNr()).i(fd.DomainIn()).i(fd.DomainOut()).i(fd.TLOSurface()).i(fd.BCProperty());
    o.d(c[0]).d(c[1]).d(c[2]).d(c[3]).i(fd.HasName()).n(fd.GetName());
    o.d(fd.DomainInSingular()).d(fd.DomainOutSingular());
    o.i(const_cast<FaceRegion &>(fd).FirstElement().Nr0()).nl();
  }

  o.w("surfaceelements").i(mesh.GetNSE()).nl();
  for (auto el : mesh.SurfaceElements()) {
    auto &h = el.Header();
    o.w("se").i(int(el.GetType())).i(el.GetNP());
    for (int j = 0; j < el.GetNP(); j++) o.i(el[j].Nr1());
    o.i(el.GetIndex().Nr1()).i(h.is_curved).i(h.refflag).i(h.flags.visible).i(h.flags.deleted);
    o.i(h.flags.badel).i(h.flags.strongrefflag).i(h.newest_vertex).i(h.next.Nr0());
    for (int j = 1; j <= el.GetNP(); j++) o.i(el.GeomInfoPi(j).trignum).d(el.GeomInfoPi(j).u).d(el.GeomInfoPi(j).v);
    o.nl();
  }

  o.w("volumeelements").i(mesh.GetNE()).nl();
  for (auto el : mesh.VolumeElements()) {
    auto &h = el.Header();
    o.w("ve").i(int(el.GetType())).i(el.GetNP());
    for (int j = 0; j < el.GetNP(); j++) o.i(el[j].Nr1());
    o.i(el.GetIndex().Nr1()).i(h.is_curved).i(h.refflag).i(h.newest_vertex);
    o.i(h.flags.marked).i(h.flags.badel).i(h.flags.reverse).i(h.flags.illegal).i(h.flags.illegal_valid);
    o.i(h.flags.strongrefflag).i(h.flags.deleted).i(h.flags.fixed).nl();
  }

  o.w("segments").i(mesh.GetNSeg()).nl();
  for (auto &seg : mesh.LineSegments()) {
    o.w("seg").i(seg[0].Nr1()).i(seg[1].Nr1()).i(seg[2].Nr1()).i(seg.GetIndex().Nr1());
    for (int j = 0; j < 2; j++) {
      auto &g = seg.EPGeomInfo(j);
      o.i(g.gi.trignum).d(g.gi.u).d(g.gi.v).d(g.dist);
    }
    o.nl();
  }

  o.w("pointelements").i(mesh.pointelements.Size()).nl();
  for (auto &pel : mesh.pointelements) o.w("pe").i(pel.pnum.Nr1()).i(pel.index.Nr1()).n(pel.name).nl();

  o.w("edgedescriptors").i(mesh.GetNED()).nl();
  for (auto &ed : mesh.EdgeDescriptors()) {
    o.w("ed").i(ed.EdgeNr()).i(ed.SurfNr(0)).i(ed.SurfNr(1)).d(ed.SingEdgeLeft()).d(ed.SingEdgeRight());
    o.i(ed.TLOSurface()).i(ed.DomainIn()).i(ed.DomainOut()).i(ed.GetIndex().Nr1()).i(ed.HasName()).n(ed.GetName());
    o.nl();
  }

  o.w("volumeregions").i(mesh.Regions<3>().Size()).nl();
  for (auto &r : mesh.Regions<3>()) o.w("vr").i(r.HasName()).n(r.GetName()).nl();
  o.w("vertexregions").i(mesh.Regions<0>().Size()).nl();
  for (auto &r : mesh.Regions<0>()) o.w("pr").i(r.HasName()).n(r.GetName()).nl();

  auto &ident = mesh.GetIdentifications();
  int maxnr = ident.GetMaxNr();
  o.w("identifications").i(maxnr).nl();
  // both tables in slot order
  for (auto [pr, val] : ident.identifiedpoints) o.w("ip").i(pr[0].Nr1()).i(pr[1].Nr1()).i(val).nl();
  for (auto [key, val] : ident.identifiedpoints_nr) {
    auto [pts, nr] = key;
    o.w("ipn").i(pts[0].Nr1()).i(pts[1].Nr1()).i(nr).i(val).nl();
  }
  for (int i = 1; i <= maxnr + 1; i++) o.w("it").i(i).i(int(ident.GetType(i))).n(ident.GetName(i)).nl();
}

// ---- cases -------------------------------------------------------------

static std::string outdir;

static void WriteFile(const std::string &name, const std::string &text) {
  std::ofstream f(outdir + "/" + name, std::ios::binary);
  f << text;
}

static int ncases = 0;

static void RunCase(const std::string &name, const std::string &text) {
  WriteFile(name + ".vol", text);
  Mesh m;
  std::istringstream is(text);
  m.Load(is);
  Out o;
  Dump(m, o);
  WriteFile(name + ".dump", o.s.str());
  std::ostringstream os;
  m.Save(os);
  WriteFile(name + ".resave.vol", os.str());
  ncases++;
}

static PointIndex rpoint(int np) { return PointIndex::FromNr0(rndint(np)); }

// k distinct points out of np
static void distinct_points(int np, int k, PointIndex *out) {
  for (int j = 0; j < k; j++) {
    bool again = true;
    while (again) {
      out[j] = rpoint(np);
      again = false;
      for (int i = 0; i < j; i++)
        if (out[i] == out[j]) again = true;
    }
  }
}

static std::string RandomMesh(int dim, Mesh::GEOM_TYPE gt) {
  Mesh m;
  m.SetDimension(dim);
  m.geomtype = gt;

  int np = 20 + rndint(40);
  for (int k = 0; k < np; k++) {
    Point<3> p(rcoord(), rcoord(), dim == 3 ? rcoord() : 0.0);
    PointIndex pi = m.AddPoint(p, 1 + rndint(2), POINTTYPE(1 + rndint(4)));
    if (chance(15)) m[pi].Singularity(chance(60) ? 1.0 + rndint(4) * 0.5 : 0.25);
  }

  if (dim == 2 && chance(50))
    for (int k = rndint(3); k >= 0; k--) m.SetMaterial(1 + rndint(4), rname());

  int nfd = 1 + rndint(6);
  for (int k = 0; k < nfd; k++) {
    FaceRegion fd(rndint(6), rndint(4), rndint(4), rndint(3) - 1);
    fd.SetBCProperty(1 + rndint(5));
    if (chance(40)) fd.SetSurfColour(Vec<4>(0.5 + 0.5 * rnd(), 0.5 + 0.5 * rnd(), rndint(9) / 8.0, chance(50) ? 1.0 : 0.5 + 0.5 * rnd()));
    if (chance(50)) fd.SetBCName(rname());
    if (chance(15)) fd.SetDomainInSingular(chance(50) ? 0.5 : 1.25);
    if (chance(15)) fd.SetDomainOutSingular(rnd());
    m.AddFaceDescriptor(fd);
  }
  nfd = m.GetNFD();

  ELEMENT_TYPE stypes[] = {TRIG, QUAD, TRIG6, QUAD8, QUAD6, TRIG, TRIG};
  for (int k = rndint(30); k > 0; k--) {
    Element2d el(stypes[rndint(7)]);
    PointIndex pts[8];
    distinct_points(np, el.GetNP(), pts);
    for (int j = 0; j < el.GetNP(); j++) {
      el[j] = pts[j];
      el.GeomInfoPi(j + 1).trignum = rndint(100) - 5;
      el.GeomInfoPi(j + 1).u = rcoord();
      el.GeomInfoPi(j + 1).v = rcoord();
    }
    el.SetIndex(FaceRegionIndex::FromNr1(1 + rndint(nfd)));
    m.AddSurfaceElement(el);
  }

  if (dim == 3) {
    ELEMENT_TYPE vtypes[] = {TET, PYRAMID, PRISM, HEX7, HEX, TET10, PRISM12, PYRAMID13, PRISM15, HEX20, TET, TET};
    for (int k = rndint(25); k > 0; k--) {
      Element el(vtypes[rndint(12)]);
      PointIndex pts[20];
      distinct_points(np, el.GetNP(), pts);
      for (int j = 0; j < el.GetNP(); j++) el[j] = pts[j];
      el.SetIndex(VolumeRegionIndex::FromNr1(rndint(4)));
      m.AddVolumeElement(el);
    }
  }

  int ned = rndint(5);
  for (int k = 0; k < ned; k++) {
    EdgeRegion ed(rndint(10) - 1, rndint(6) - 1, rndint(6) - 1, rndint(4) - 1, rndint(4) - 1, rndint(3) - 1);
    if (chance(25)) ed.SetSingEdgeLeft(chance(50) ? 1.0 : rnd());
    if (chance(25)) ed.SetSingEdgeRight(rnd());
    if (chance(60)) ed.SetName(chance(5) ? std::string("two words") : rtoken());
    m.AddEdgeDescriptor(ed);
  }

  for (int k = rndint(20); k > 0; k--) {
    Segment s;
    PointIndex pts[3];
    distinct_points(np, 3, pts);
    s[0] = pts[0];
    s[1] = pts[1];
    if (chance(20)) s[2] = pts[2];
    s.SetIndex(EdgeRegionIndex::FromNr1(rndint(ned + 2)));
    for (int j = 0; j < 2; j++) {
      s.GeomInfo(j).trignum = rndint(50) - 1;
      s.EPGeomInfo(j).dist = rcoord();
    }
    m.AddSegment(s);
  }

  for (int k = chance(40) ? rndint(4) : 0; k > 0; k--)
    m.pointelements.Append(Element0d(rpoint(np), VertexRegionIndex::FromNr1(rndint(3))));

  if (chance(50)) {
    auto &ident = m.GetIdentifications();
    for (int k = 1 + rndint(12); k > 0; k--) {
      PointIndex pts[2];
      distinct_points(np, 2, pts);
      int nr = 1 + rndint(4);
      ident.Add(pts[0], pts[1], nr);
      if (chance(30)) ident.SetType(nr, Identifications::ID_TYPE(1 + rndint(5)));
      if (chance(30)) ident.SetName(nr, rtoken());
    }
  }

  if (dim == 3 && chance(50))
    for (int k = rndint(3); k >= 0; k--) m.SetMaterial(1 + rndint(5), rname());
  if (dim == 3 && chance(30))
    for (int k = rndint(3); k >= 0; k--) m.SetCD3Name(1 + rndint(4), rname());
  if (dim == 2 && chance(40))
    for (int k = rndint(3); k >= 0; k--) m.SetBCName(rndint(4), rname());
  if (dim == 2 && chance(40))
    for (int k = rndint(3); k >= 0; k--) m.SetCD2Name(1 + rndint(4), rname());

  std::ostringstream os;
  m.Save(os);
  return os.str();
}

// ---- hand-written files in older formats ----

static const char *legacy_occ_gi2 = R"(mesh3d
dimension
3
geomtype
12

# surfnr    bcnr   domin  domout      np      p1      p2      p3
surfaceelementsuv
3
 1 1 1 0 3 1 2 3 0.5 0.25 0.125 1e-3 -0.75 2.5
 2 2 1 0 3 1 2 4 0 0 1 1 0.5 0.5
 1 1 1 0 4 1 3 4 5 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8

volumeelements
2
1 4 1 2 3 4
0 5 1 2 3 4 5

edgesegmentsgi2
3
  1 1 1 2 0 0 1 2 3 0.0 3 1.0
  2 1 2 3 0 0 2 0 4 0.5 4 0.75
  1 1 3 1 5 6 1 0 3 0.25 3 0.5

points
5
0 0 0
1 0 0
0 1 0
0 0 1
1 1 1

#   Surfnr     Red     Green     Blue
face_colours
2
1 1.0 0.0 0.0
2 0.0 0.0 1.0
face_transparencies
2
1 0.5
2 0.25
endmesh
)";

static const char *legacy_csg_eds = R"(mesh3d
dimension
3
geomtype
10

# surfnr	domin	domout	tlosurf	bcprop
facedescriptors
3
1 1 0 1 1
2 1 0 2 2
1 1 0 1 1

surfaceelements
2
 2 1 1 0 3 1 2 3
 3 2 1 0 3 1 3 4

volumeelements
1
1 4 1 2 3 4

edgesegmentsgi2
2
  1 1 1 2 0 0 1 2 5 0.0 5 1.0
  2 1 2 3 0 0 2 3 6 0.0 6 1.0

points
4
0 0 0
1 0 0
0 1 0
0 0 1

edgedescriptors
3
5 0 1 0.0 0.0 1 edgeA
6 1 2 0.0 0.0 2 edgeB
5 9 9 0.0 0.0 -1 edgeC

singular_edge_right
1
1 3.0
endmesh
)";

static const char *legacy_2d = R"(mesh3d
dimension
2
geomtype
1

facedescriptors
2
0 1 0 0 1
0 2 0 0 2

surfaceelements
2
 1 1 1 0 3 1 2 3
 1 2 2 0 4 2 4 5 3

edgesegments
2
1 1 1 2
2 1 2 4

edgesegmentsgi
1
3 1 4 5 7 8

points
5
0 0 0
1 0 0
0 1 0
1 1 0
2 1 0

materials
2
1 domain one
2	domainTwo

bcnames
3
1 left side
3 top

cd2names
2
1 corner
2

endmesh
)";

static const char *quirks = R"(# a comment with words
mesh3d
dimension
3
geomtype
11

facedescriptors
1
4 1 0 -1 7

surfaceelementsgi
2
 5 7 1 0 0 1 2 3 11 12 13
 5 8 1 0 3 2 3 4 21 22 23

volumeelements
1
0 4 1 2 3 4

edgesegmentsgi3
1
       1       2        3        4   0.5   0.75   0

points
4
 0.1 0.2 0.3
 -1e-300 2.5e-308 1e308
 1.7976931348623157e308 -0 0.30000000000000004
 1 2 3

pointelements
1
 4 2

identifications
3
 1 2 2
 3 4 2
 1 2 5
identificationtypes
2
 2 300
identificationnames
1
periodic

materials
3

1 iron
 4  space name  

  -  

5

bcnames
2
1 b1
9 ignored

cd3names
2
2 vertexB
1 default

edgedescriptors
1
3 4 -1 2.5 0.0 -1 0 1 myedge legacyfdi 7

singular_points
1
2 1.5

singular_edge_left
1
0 2.0

singular_face_inside
1
1 0.5

face_colours
3
1 0 0 0
endmesh
)";

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
    return 1;
  }
  outdir = argv[1];
  static std::ostringstream sink; // SetCD3Name logs to testout
  ngcore::testout = &sink;

  RunCase("empty", "mesh3d\nendmesh\n");
  RunCase("legacy_occ_gi2", legacy_occ_gi2);
  RunCase("legacy_csg_eds", legacy_csg_eds);
  RunCase("legacy_2d", legacy_2d);
  RunCase("quirks", quirks);

  Mesh::GEOM_TYPE gts[] = {Mesh::NO_GEOM, Mesh::GEOM_STL, Mesh::GEOM_OCC, Mesh::GEOM_CSG, Mesh::GEOM_2D, Mesh::GEOM_ACIS};
  for (int k = 0; k < 40; k++) {
    int dim = k % 4 == 3 ? 2 : 3;
    char name[32];
    std::snprintf(name, sizeof name, "random%02d", k);
    RunCase(name, RandomMesh(dim, gts[k % 6]));
  }
  std::printf("%d cases\n", ncases);
  return 0;
}
