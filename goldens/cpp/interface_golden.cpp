// Golden-data generator for the mesh file formats (crates/interface).
//
// With "read", reads a mesh file in a user format and saves it as .vol.
// Otherwise loads a .vol mesh and writes it in one registered user format (or, with
// "list", prints the slugs of the writable formats): for mesh <name> and
// format <slug> the files go to <out>/<name>/<slug>/, named
// mesh<extension>. Formats that throw leave an error.txt there; some
// writers crash on some meshes, so the script runs one process per pair.
// Linked against netgen's object files.

#include <mystdlib.h>
#include <meshing.hpp>
#include <interface/writeuser.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

using namespace netgen;
namespace fs = std::filesystem;

static std::string Slug(const std::string &format) {
  std::string s;
  for (char c : format) {
    if (std::isalnum((unsigned char)c))
      s += std::tolower((unsigned char)c);
    else if (!s.empty() && s.back() != '_')
      s += '_';
  }
  while (!s.empty() && s.back() == '_') s.pop_back();
  return s;
}

namespace netgen {
void WriteDolfinFormat(const Mesh &mesh, const filesystem::path &filename);
}

int main(int argc, char **argv) {
  if (argc == 2 && std::string(argv[1]) == "list") {
    for (auto &[key, e] : UserFormatRegister::getFormats())
      if (e.write) std::printf("%s\n", Slug(e.format).c_str());
    return 0;
  }
  if (argc == 5 && std::string(argv[1]) == "read") {
    // read <format or ""> <input> <output.vol>
    Mesh mesh;
    try {
      ReadUserFormat(mesh, fs::absolute(argv[3]), argv[2]);
      mesh.Save(argv[4]);
    } catch (const std::exception &ex) {
      std::ofstream(std::string(argv[4]) + ".txt") << ex.what() << "\n";
    }
    return 0;
  }
  if (argc == 4 && std::string(argv[1]) == "dolfin") {
    // dolfin <mesh.vol> <output.xml>: not a registered format upstream
    Mesh mesh;
    mesh.Load(argv[2]);
    WriteDolfinFormat(mesh, argv[3]);
    return 0;
  }
  if (argc != 4) {
    std::fprintf(stderr, "usage: %s <output directory> <mesh.vol> <format slug>\n", argv[0]);
    return 1;
  }
  static std::ostringstream sink;
  ngcore::testout = &sink;
  fs::path out = fs::absolute(argv[1]);
  {
    fs::path in = fs::absolute(argv[2]);
    std::string name = in.filename().string();
    name = name.substr(0, name.size() - 4);  // .vol
    for (auto &[key, e] : UserFormatRegister::getFormats()) {
      if (!e.write || Slug(e.format) != argv[3]) continue;
      Mesh mesh;
      mesh.Load(in.string());
      fs::path dir = out / name / Slug(e.format);
      fs::create_directories(dir);
      std::string ext = e.extensions[0];
      if (ext == "*" || ext == ".*") ext = "";
      // relative, as some formats print the file name
      fs::current_path(dir);
      try {
        (*e.write)(mesh, "mesh" + ext);
      } catch (const std::exception &ex) {
        std::ofstream(dir / "error.txt") << ex.what() << "\n";
      }
      std::printf("%s %s\n", name.c_str(), Slug(e.format).c_str());
    }
  }
  return 0;
}
