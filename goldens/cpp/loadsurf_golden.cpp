// Golden-data generator for the CSG geometry stored in mesh files
// (crates/csg loadsurf.rs): Mesh::Load reads the csgsurfaces section after
// endmesh (CSGeometry::LoadSurfaces), BuildCurvedElements curves the mesh
// with that geometry, and the curved mesh is saved with it.

#include <mystdlib.h>
#include <meshing.hpp>
#include <csg/csg.hpp>

#include <fstream>
#include <sstream>
#include <string>

using namespace netgen;

int main(int argc, char **argv) {
  if (argc < 3) return 1;
  std::string indir = argv[1], outdir = argv[2];
  for (const char *name : {"sphere", "cylsphere", "torus", "cone", "ellipsoid", "ellipticcyl", "extrusion",
                           "revolution"}) {
    // as Ng_LoadMeshFromStream: the mesh, then the geometry after it
    Mesh mesh;
    std::ifstream ist(indir + "/" + name + ".vol");
    mesh.Load(ist);
    mesh.SetGeometry(GeometryRegister().LoadFromMeshFile(ist));
    if (!dynamic_pointer_cast<CSGeometry>(mesh.GetGeometry())) {
      std::printf("%s: no CSG geometry\n", name);
      return 1;
    }
    mesh.BuildCurvedElements(3);
    std::ostringstream os;
    mesh.Save(os);
    std::ofstream f(outdir + "/" + name + ".curved.vol", std::ios::binary);
    f << os.str();
    std::printf("%s: %d surfaces\n", name, dynamic_pointer_cast<CSGeometry>(mesh.GetGeometry())->GetNSurf());
  }
  return 0;
}
