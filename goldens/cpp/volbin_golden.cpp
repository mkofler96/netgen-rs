// Golden-data generator for netgen's binary mesh archives (`.vol.bin`,
// Mesh::DoArchive through ngcore's BinaryOutArchive / BinaryInArchive;
// crates/mesh volbin.rs).
//
//   volbin_golden <crates dir> <dest dir>
//       For each case below: loads the .vol file, writes <case>.vol.bin,
//       reads that archive back into a fresh mesh and saves it as
//       <case>.vol. For the cases marked `versions`, also copies the input
//       to <case>.in.vol and writes the archive as every netgen version
//       with a different layout would (<case>.<tag>.vol.bin).
//   volbin_golden read <in.vol.bin> <out.vol> [netgen version [archive format]]
//       Reads an archive (e.g. one written by the Rust port) and saves it
//       as .vol.
//
// Binary archives have no header: DoArchive branches on the version of the
// library that reads or writes them. This build reports v6.2.0 (no git tag),
// which takes the oldest branches, and it cannot read its own archives (the
// element arrays and identifications are written in the current layout but
// read in the old one). So the archives here are written and read as
// netgen v6.2.2607-149 (the latest layout change) by setting the archive's
// version map, unless a version is given.
//
// The archived ClosedHashTables contain the unused slots of their value
// arrays, which are uninitialized memory. operator new is replaced by calloc
// here so that these slots are zero, which is what the Rust writer writes.
// Linked against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <new>
#include <sstream>
#include <string>

// zeroed allocations: deterministic unused hash table slots
void *operator new(std::size_t n) {
  if (void *p = std::calloc(n ? n : 1, 1)) return p;
  throw std::bad_alloc();
}
void *operator new[](std::size_t n) { return operator new(n); }
void *operator new(std::size_t n, const std::nothrow_t &) noexcept { return std::calloc(n ? n : 1, 1); }
void *operator new[](std::size_t n, const std::nothrow_t &) noexcept { return std::calloc(n ? n : 1, 1); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
void operator delete[](void *p, std::size_t) noexcept { std::free(p); }

using namespace netgen;
using ngcore::VersionInfo;

static const char *LATEST = "v6.2.2607-149";

// archives that read and write as a given netgen version
class VersionedOut : public ngcore::BinaryOutArchive {
public:
  VersionedOut(const std::string &fn, const std::string &netgen, const std::string &format)
      : BinaryOutArchive(std::filesystem::path(fn)) {
    version_map["netgen"] = VersionInfo(netgen);
    version_map["netgen_archive"] = VersionInfo(format);
  }
};

class VersionedIn : public ngcore::BinaryInArchive {
public:
  VersionedIn(const std::string &fn, const std::string &netgen, const std::string &format)
      : BinaryInArchive(std::filesystem::path(fn)) {
    version_map["netgen"] = VersionInfo(netgen);
    version_map["netgen_archive"] = VersionInfo(format);
  }
};

static void SaveVol(Mesh &mesh, const std::string &fn) {
  std::ofstream f(fn, std::ios::binary);
  mesh.Save(f);
}

static void LoadVol(Mesh &mesh, const std::string &fn) {
  std::ifstream f(fn);
  if (!f) throw std::runtime_error("cannot open " + fn);
  mesh.Load(f);
}

static void WriteBin(Mesh &mesh, const std::string &fn, const std::string &netgen, const std::string &format) {
  VersionedOut ar(fn, netgen, format);
  ar &mesh;
}

static void ReadBin(Mesh &mesh, const std::string &fn, const std::string &netgen, const std::string &format) {
  VersionedIn ar(fn, netgen, format);
  ar &mesh;
}

struct Case {
  const char *name;
  const char *input;  // relative to the crates directory
  bool versions;
};

// tets with identifications and names, second order, curved, prisms, a
// non-canonical topology numbering, hexes and pyramids, 2D quads, 2D vertex
// names, 3D vertex names, edge names, and nothing
static const Case cases[] = {
    {"grid_periodic", "meshing/tests/data/meshops/grid_periodic.vol", true},
    {"quirks", "mesh/tests/data/vol/quirks.vol", true},
    {"legacy_2d", "mesh/tests/data/vol/legacy_2d.vol", true},
    {"cube_second", "meshing/tests/data/meshops/cube_second.vol", false},
    {"sphere_curved", "csg/tests/data/extcurve/sphere3.curved.vol", false},
    {"closelayer", "nglib/tests/data/topology/closelayer.vol", false},
    {"closelayer_tets", "meshing/tests/data/meshops/closelayer_tets.vol", false},
    {"grid", "meshing/tests/data/meshops/grid.vol", false},
    {"lshape_quad", "nglib/tests/data/hpout/lshape_hp_quad.vol", false},
    {"random00", "mesh/tests/data/vol/random00.vol", false},
    {"empty", "mesh/tests/data/vol/empty.vol", false},
};

// the netgen versions where the written layout changes (the versions where
// only reading changes write the same bytes), and the archive format 0
// (no topology)
struct Tag {
  const char *tag, *netgen, *format;
};
static const Tag tags[] = {
    {"v6.2.0", "v6.2.0", "1"},            // this build: oldest layout
    {"v6.2.2103-1", "v6.2.2103-1", "1"},  // + partitions
    {"v6.2.2404-23", "v6.2.2404-23", "1"},  // + point elements
    {"v6.2.2404-67", "v6.2.2404-67", "1"},  // + identification names
    {"v6.2.2604-1", "v6.2.2604-1", "1"},    // + edge descriptors
    {"v6.2.2607-105", "v6.2.2607-105", "1"},  // region names in descriptors
    {"format0", LATEST, "0"},                 // no topology
};

static void CopyFile(const std::string &from, const std::string &to) {
  std::ifstream in(from, std::ios::binary);
  std::ofstream out(to, std::ios::binary);
  out << in.rdbuf();
}

int main(int argc, char **argv) {
  if (argc >= 4 && std::string(argv[1]) == "read") {
    std::string netgen = argc > 4 ? argv[4] : LATEST;
    std::string format = argc > 5 ? argv[5] : "1";
    Mesh mesh;
    ReadBin(mesh, argv[2], netgen, format);
    SaveVol(mesh, argv[3]);
    return 0;
  }
  if (argc != 3) {
    std::fprintf(stderr,
                 "usage: %s <crates dir> <dest dir>\n"
                 "       %s read <in.vol.bin> <out.vol> [netgen version [archive format]]\n",
                 argv[0], argv[0]);
    return 1;
  }
  std::string crates = argv[1], dest = argv[2];
  for (const Case &c : cases) {
    std::string input = crates + "/" + c.input, base = dest + "/" + c.name;
    {
      Mesh mesh;
      LoadVol(mesh, input);
      WriteBin(mesh, base + ".vol.bin", LATEST, "1");
    }
    {
      Mesh mesh;
      ReadBin(mesh, base + ".vol.bin", LATEST, "1");
      SaveVol(mesh, base + ".vol");
    }
    if (c.versions) {
      CopyFile(input, base + ".in.vol");
      // a fresh mesh each: writing as an old version changes the mesh (the
      // compatibility code for region names runs on output too)
      for (const Tag &t : tags) {
        Mesh mesh;
        LoadVol(mesh, input);
        WriteBin(mesh, base + "." + t.tag + ".vol.bin", t.netgen, t.format);
      }
    }
    std::printf("%s\n", c.name);
  }
  return 0;
}
