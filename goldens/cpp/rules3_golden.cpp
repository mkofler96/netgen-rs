// Golden-data generator for the volume meshing rules
// (crates/meshing/src/rule3.rs). Compiled together with netgen's
// parser3.cpp, netrule3.cpp and the generated rule sources, whose classes are
// not exported from libnglib.
//
// Records, one per line: <kind> <inputs...> | <outputs...>
//   rule <set> <index> | <everything the parser derived>
//   zone <set> <index> <tolclass> <allp...> <queries...> | <results>
// Doubles as 16 hex digits of their bits, floats as 8, integers decimal.

#include <mystdlib.h>
#define private public
#include <meshing.hpp>
#undef private

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>

namespace netgen {
extern const char *tetrules[];
extern const char *prismrules2[];
extern const char *pyramidrules[];
extern const char *pyramidrules2[];
extern const char *hexrules[];
} // namespace netgen

using namespace netgen;

static FILE *out;

static uint64_t state = 0x6a09e667f3bcc909ULL;
static uint64_t next_u64() {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return state;
}
static double rnd() { return double(next_u64() >> 11) / double(1ULL << 53) * 2.0 - 1.0; }
static int rndint(int n) { return int((next_u64() >> 33) % uint64_t(n)); }

struct Rec {
  std::string s;
  explicit Rec(const char *name) : s(name) {}
  Rec &d(double x) {
    uint64_t u;
    std::memcpy(&u, &x, 8);
    char buf[24];
    std::snprintf(buf, sizeof buf, " %016llx", (unsigned long long)u);
    s += buf;
    return *this;
  }
  Rec &f(float x) {
    uint32_t u;
    std::memcpy(&u, &x, 4);
    char buf[16];
    std::snprintf(buf, sizeof buf, " %08x", u);
    s += buf;
    return *this;
  }
  Rec &i(long long x) {
    s += " " + std::to_string(x);
    return *this;
  }
  Rec &str(const std::string &x) {
    s += " " + std::to_string(x.size()) + ":" + x;
    return *this;
  }
  Rec &p(const Point<3> &x) { return d(x(0)).d(x(1)).d(x(2)); }
  Rec &m(const DenseMatrix &x) {
    i(x.Height()).i(x.Width());
    for (int a = 1; a <= x.Height(); a++)
      for (int b = 1; b <= x.Width(); b++) d(x.Get(a, b));
    return *this;
  }
  Rec &sep() {
    s += " |";
    return *this;
  }
  ~Rec() { std::fprintf(out, "%s\n", s.c_str()); }
};

// LoadRules without Meshing3 (whose constructor needs the whole mesher)
static std::vector<std::unique_ptr<vnetrule>> Load(const char **prules) {
  std::string text;
  for (const char **hcp = prules; *hcp; hcp++) text += *hcp;
  std::istringstream ist(text);
  std::vector<std::unique_ptr<vnetrule>> rules;
  char buf[256];
  while (!ist.eof()) {
    buf[0] = 0;
    ist >> buf;
    if (strcmp(buf, "rule") == 0) {
      auto rule = make_unique<vnetrule>();
      rule->LoadRule(ist);
      if (!rule->TestOk()) std::abort();
      rules.push_back(std::move(rule));
    }
  }
  return rules;
}

static void DumpRule(int set, int idx, vnetrule &r) {
  Rec rec("rule");
  rec.i(set).i(idx).sep();
  rec.str(r.name).i(r.quality).i(r.noldp).i(r.noldf);
  rec.i(r.flags.Size());
  for (char c : r.flags) rec.i(c);
  rec.i(r.points.Size());
  for (auto &p : r.points) rec.p(p);
  rec.i(r.tolerances.Size());
  for (double t : r.tolerances) rec.d(t);
  rec.i(r.faces.Size());
  for (auto &f : r.faces) {
    rec.i(f.GetNP());
    for (int j = 0; j < f.GetNP(); j++) rec.i(f[j].Nr1());
  }
  rec.i(r.delfaces.Size());
  for (int x : r.delfaces) rec.i(x);
  rec.i(r.edges.Size());
  for (auto &e : r.edges) rec.i(e[0]).i(e[1]);
  rec.i(r.elements.Size());
  for (auto &el : r.elements) {
    rec.i(int(el.GetType())).i(el.GetNP());
    for (int j = 0; j < el.GetNP(); j++) rec.i(el[j].Nr1());
  }
  rec.i(r.orientations.Size());
  for (auto &o : r.orientations) rec.i(o[0].Nr1()).i(o[1].Nr1()).i(o[2].Nr1()).i(o[3].Nr1());
  rec.i(r.freezone.Size());
  for (auto &p : r.freezone) rec.p(p);
  rec.i(r.freezonelimit.Size());
  for (auto &p : r.freezonelimit) rec.p(p);
  rec.i(r.freezonepi.Size());
  for (int x : r.freezonepi) rec.i(x);
  rec.i(r.freesets.Size());
  for (auto *fs : r.freesets) {
    rec.i(fs->Size());
    for (int x : *fs) rec.i(x);
  }
  rec.i(r.freefaces.Size());
  for (auto *ff : r.freefaces) {
    rec.i(ff->Size());
    for (auto &t : *ff) rec.i(t[0]).i(t[1]).i(t[2]);
  }
  rec.i(r.freeedges.Size());
  for (auto *fe : r.freeedges) {
    rec.i(fe->Size());
    for (auto &e : *fe) rec.i(e[0]).i(e[1]);
  }
  rec.i(r.fnearness.Size());
  for (int x : r.fnearness) rec.i(x);
  rec.i(r.pnearness.Size());
  for (int x : r.pnearness) rec.i(x);
  rec.i(r.maxpnearness);
  rec.m(r.oldutonewu).m(*r.oldutofreezone).m(*r.oldutofreezonelimit);
}

static void ZoneCase(int set, int idx, vnetrule &r) {
  Rec rec("zone");
  int tolclass = 1 + rndint(12);
  double pert = rndint(3) == 0 ? 0.0 : 0.05 * (1 + rndint(4));
  int np = r.GetNP();
  Vector allp(3 * np);
  for (int i = 0; i < np; i++)
    for (int k = 0; k < 3; k++) allp(3 * i + k) = r.points[RulePointIndex::FromNr0(i)](k) + pert * rnd();
  rec.i(set).i(idx).i(tolclass);
  for (int i = 0; i < 3 * np; i++) rec.d(allp(i));

  // queries near the rule's points
  auto rp = [&]() {
    Point<3> c = r.points[RulePointIndex::FromNr0(rndint(np))];
    double s = 0.6 * (1 + rndint(3));
    return Point<3>(c(0) + s * rnd(), c(1) + s * rnd(), c(2) + s * rnd());
  };
  const int nq = 8, nt = 10, nquad = 4;
  Point<3> q[nq], t[nt][3], qd[nquad][4], dp[8];
  int tpi[nt][3], qpi[nquad][4], tnew[nt], qnew[nquad];
  for (int k = 0; k < nq; k++) q[k] = rp();
  for (int k = 0; k < nt; k++) {
    for (int j = 0; j < 3; j++) {
      t[k][j] = rp();
      tpi[k][j] = 0;
      // coincide with a mapped rule point now and then
      if (rndint(3) == 0) {
        int pj = rndint(r.GetNOldP());
        tpi[k][j] = pj + 1;
        for (int a = 0; a < 3; a++) t[k][j](a) = allp(3 * pj + a);
      }
    }
    if (tpi[k][0] && tpi[k][0] == tpi[k][1]) tpi[k][1] = 0;
    if (tpi[k][2] && (tpi[k][2] == tpi[k][0] || tpi[k][2] == tpi[k][1])) tpi[k][2] = 0;
    tnew[k] = rndint(4) != 0;
  }
  for (int k = 0; k < nquad; k++) {
    for (int j = 0; j < 4; j++) {
      qd[k][j] = rp();
      qpi[k][j] = 0;
    }
    if (rndint(2)) {
      int pj = rndint(r.GetNOldP());
      qpi[k][0] = pj + 1;
      for (int a = 0; a < 3; a++) qd[k][0](a) = allp(3 * pj + a);
    }
    qnew[k] = 1;
  }
  int noldp = r.GetNOldP();
  for (int k = 0; k < noldp; k++) dp[k] = rp();

  for (int k = 0; k < nq; k++) rec.p(q[k]);
  for (int k = 0; k < nt; k++) {
    for (int j = 0; j < 3; j++) rec.p(t[k][j]).i(tpi[k][j]);
    rec.i(tnew[k]);
  }
  for (int k = 0; k < nquad; k++) {
    for (int j = 0; j < 4; j++) rec.p(qd[k][j]).i(qpi[k][j]);
    rec.i(qnew[k]);
  }
  for (int k = 0; k < noldp; k++) rec.p(dp[k]);
  rec.sep();

  r.SetFreeZoneTransformation(allp, tolclass);
  rec.i(r.transfreezone.Size());
  for (auto &p : r.transfreezone) rec.p(p);
  rec.p(r.fzbox.PMin()).p(r.fzbox.PMax());
  for (auto *m : r.freefaceinequ) rec.m(*m);
  rec.i(r.ConvexFreeZone());
  for (int k = 0; k < nq; k++) rec.i(r.IsInFreeZone(q[k])).i(r.fzbox.IsIn(q[k]));
  for (int k = 0; k < nt; k++) {
    Array<int> pi(3);
    for (int j = 0; j < 3; j++) pi[j] = tpi[k][j];
    rec.i(r.IsTriangleInFreeZone(t[k][0], t[k][1], t[k][2], pi, tnew[k]));
  }
  for (int k = 0; k < nquad; k++) {
    Array<int> pi(4);
    for (int j = 0; j < 4; j++) pi[j] = qpi[k][j];
    rec.i(r.IsQuadInFreeZone(qd[k][0], qd[k][1], qd[k][2], qd[k][3], pi, qnew[k]));
  }
  for (int k = 0; k < noldp; k++) rec.f(r.CalcPointDist(RulePointIndex::FromNr0(k), dp[k]));
}

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output file>\n", argv[0]);
    return 1;
  }
  out = std::fopen(argv[1], "w");
  static std::ostringstream sink;
  ngcore::testout = &sink;

  const char **sets[] = {tetrules, prismrules2, pyramidrules, pyramidrules2, hexrules};
  for (int s = 0; s < 5; s++) {
    auto rules = Load(sets[s]);
    for (int i = 0; i < int(rules.size()); i++) DumpRule(s, i, *rules[i]);
    for (int i = 0; i < int(rules.size()); i++)
      for (int k = 0; k < 6; k++) ZoneCase(s, i, *rules[i]);
  }
  std::fclose(out);
  return 0;
}
