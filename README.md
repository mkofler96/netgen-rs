# netgen-rs

An experimental port of [netgen](https://github.com/NGSolve/netgen), the
automatic tetrahedral mesh generator, to safe Rust. The long-term plan replaces
OpenCascade with [solidcore](https://github.com/tangency-labs/solidcore) as the
geometry kernel. See [docs/cpp2rust-evaluation.md](docs/cpp2rust-evaluation.md)
for why this is a hand port and for the overall plan.

Ported from netgen `472a203` (2026-11-28).

## Status

| Crate | Upstream | State |
|---|---|---|
| [`netgen-gprim`](crates/gprim) | `libsrc/gprim` (+ ngcore's `simd_math.hpp`) | Points, vectors, matrices, boxes, transforms, intersection tests, `Point3dTree`, `BoxTree`. Bit-identical to C++ on 7,506 golden cases. The 2D spline curves (`spline.hpp`: lines, rational splines, arcs, polygons, B-splines) are ported; legacy 2D classes and `DelaunayTree` are deferred (see the crate docs). |
| [`netgen-mesh`](crates/mesh) | `libsrc/meshing`: `meshtype`, `localh`, the data side of `meshclass` (+ ngcore's `ClosedHashTable`) | Typed indices, element types, points, volume/surface elements, segments, regions, identifications, the `Mesh` container with region names and point classification, `.vol` read/write, the `LocalH` mesh-size octree and the `Mesh` functions filling it (`CalcLocalH*`, `RestrictLocalH*`, mesh-size files). Identical to C++ on 45 `.vol` cases and 304 mesh-size cases (whole trees, bit for bit). `MeshTopology` is ported: the edge and face numbering (the `.vol` topology section) and its tables (element edges and faces with orientations, vertex tables, surface to volume elements, face edges, parent edges and faces of refinement hierarchies), identical to C++ on loaded, prism and bisected meshes. Binary mesh archives (`.vol.bin`, the whole `Mesh::DoArchive`) are read and written for every archive layout netgen has used: Rust reads the C++ archives of 11 meshes into identical `.vol` files, writes archives byte-identical to C++ (unused hash-table slots, which upstream leaves uninitialized, are zero), and the C++ build loads the Rust archives. Archives holding a geometry are refused (the Rust mesh owns none). |
| [`netgen-meshing`](crates/meshing) | `libsrc/meshing`: `meshing2`/`meshing3`, `adfront2`/`adfront3`, `ruler2`/`ruler3`, `parser2`/`parser3`, `delaunay`, `improve2`/`improve3`, `smoothing2`/`smoothing3`, `meshfunc`, `basegeom`, `findip` (+ `libsrc/linalg`'s BFGS) | The whole meshing pipeline for a geometry: the geometry interface (`GeometryVertex`/`Edge`/`Face` traits), mesh size analysis, edge division, surface meshing by advancing front with the triangle or quad rules, surface optimization (edge swapping, collapsing, smoothing, the rule-based `GenericImprove` and mixed smoothing for quads), volume meshing (Delaunay and advancing front with the tet, prism, pyramid and hex rules, several domains), and volume optimization. Identical to C++ byte for byte on 9 planar 2D cases, triangle and quad-dominated, with every optimization step, 9 closed surfaces with 160 single 3D optimization steps (including `ImproveMeshJacobian`, also on second-order tets) and 22 `MeshVolume` + `OptimizeVolume` + `ImproveMeshJacobian` runs, and 10 box geometries meshed end to end through `GenerateMesh` (including quad-dominated, periodic and close-surface ones). OCC-style face meshing (parameter-space charts, bent edge splitting, illegal-triangle splitting) and OCC's mesh size analysis (`OCCSetLocalMeshSize`: shape maximal sizes and layers, elements per edge, edge and face curvature on a face triangulation, close edges) are ported but have no C++ goldens, as OpenCascade is not built here. Shape identifications are ported: periodic faces (edges and vertices derived, faces meshed once and mapped, identified points recorded) and close surfaces (connecting quads on the side faces, prisms filled in by `FillCloseSurface`). Second-order meshes (`MakeSecondOrder`) and uniform refinement (`Refine`, triangles, quads and tets, new points on the geometry) are ported. Prismatic boundary layers (`GenerateBoundaryLayer`: growth vectors, layer insertion with or without a new material, several layers, growth-vector smoothing and the optional thickness limiter) are ported; boundary and material names match only `.*` or exactly, and material maps are not supported. Planar (dimension 2) geometries mesh through the same pipeline, with 2D boundary layers (`InsertBoundaryLayers2d`). Curved elements are built (`BuildCurvedElements`: edge and face bubble coefficients from the geometry, saved in the `.vol` file) and evaluated with their Jacobians (`CalcSegmentTransformation`, `CalcSurfaceTransformation`, `CalcElementTransformation` for trigs, quads, tets, prisms, pyramids and hexes); rational curving is ported too (tets and trigs), the shape-function fallback for second-order input elements is not; bisection and hp refinement are tested in `netgen-nglib`. Invalid curved tets are repaired by `ExtendCurving` (`extend_curving.cpp`: Bezier validity certificates of `det J_c / det J_s`, interior bending by blockwise damped Newton on a regularized distortion energy, vertex relaxation, boundary release with a fidelity continuation, straightening) and their quality certified by `CurvedElementQuality`, identical to C++ on 7 curved CSG meshes, one with a prism boundary layer (repaired meshes, info and per-element bounds); prisms, pyramids and hexes are sampled at Gauss points like upstream (their shape derivatives are ported for that). Surfaces given by a map of the unit square (`surfacegeom.cpp`'s `SurfaceGeometry`, here `MappedSurfaceGeometry`) mesh into structured triangle or quad meshes with boundary layers, point elements and singularities, and project, refine, become second order and curve, identical to C++ on 5 meshes. Point location (`GetElementOfPoint`, `GetSurfaceElementOfPoint` with their search trees, Newton on curved elements and the bilinear quad inversion) and field lines (`fieldlines.cpp`: Runge-Kutta steppers with step doubling) are identical to C++ on straight, curved, 2D triangle and quad meshes. The debugging helpers (`debugging.cpp`: open elements, filtered meshes, mesh checks) match C++ too, as do `linalg`'s quadratic polynomials and `LinearOptimize`. `.vol.gz` files are read and written (upstream's gzstream). The mesh-wide analysis and editing of `meshclass.cpp` (`meshops`: `AverageH`, `CalcTotalBad`, `CalcMinMaxAngle`, `CheckVolumeMesh`, `ElementError`, `Split2Tets` for prisms, pyramids and hexes, `SurfaceMeshOrientation`, `SplitIntoParts`, `GetSubMesh`, `IdentifyPeriodicBoundaries`, `ConsistentIdentificationOrdering`, `GetRegionIncidence`) is identical to C++ on a hex/pyramid grid with two domains, a prism layer mesh and a tet mesh, including upstream's quirks (the shadowed identification number in `IdentifyPeriodicBoundaries`, the face angles of `CalcMinMaxAngle`). `ValidateSecondOrder` (the homotopy repair of inverted quadratic tets with Jacobian smoothing) is identical on a second-order cube with displaced boundary midpoints. Not ported, because upstream never reaches them outside Python: `CloseEdgesIdentification` (only Python creates it; the `closeedges` keyword is parsed but ignored), `Identification::IdentifySpecialPoints` and `BuildVolumeElements` (no callers), `MeshOptimize2d::ImproveVolumeMesh` (no callers) and `RepairBisection` (disabled in `Bisect`). |
| [`netgen-geom2d`](crates/geom2d) | `libsrc/geom2d` (+ `meshfunc2d.cpp`) | 2D spline geometries: the three `.in2d` file formats (read exactly like upstream's stream parsing) and `MeshFromSpline2D` (curve division by mesh size and curvature, periodic edge copies, hp-refinement marks, advancing front with triangles or quads per domain, tensor-product domains, `Optimize2d`). Identical to C++ byte for byte on 14 advancing-front meshes of the tutorial files and custom ones covering every format and feature. Domains can also be meshed by 2D Delaunay triangulation (`delaunay2d.cpp`: `BlockFillLocalH` with the 2D inner-box search, Bowyer-Watson insertion over a `DelaunayTree`, boundary recovery by swaps), identical on 7 more meshes. 2D constructive solid geometry (`csg2d`: solids of line and spline loops, union, intersection and difference by polygon clipping, `GenerateSplineGeometry`) is ported and identical on 7 more meshes. Refinement, second order and curved elements work on these geometries too (their edge functions; the passes take any geometry through a `RefinementGeometry` trait), identical on 3 geometries refined, made second order and curved to orders 2 and 3 with their evaluations. |
| [`netgen-stl`](crates/stl) | `libsrc/stlgeom` | STL geometries: ASCII and binary files with point identification and topology (neighbours sorted around non-manifold edges), edges from the angles between triangles, faces, lines with corner points, the atlas of charts (inner and outer charts grown under the chart angles with boundary fold checks, spiral and cone edges), mesh size restrictions (chart distances, line lengths, close edges), edge meshing, surface meshing in the charts' planes (through the `Meshing2` chart hooks) with repairs and refinement of open segments, surface optimization on the triangulation, and volume meshing. Identical to C++ byte for byte on the netgen tutorials `part1.stl` and `hinge.stl` and two generated files, at every stage (topology, edges, surface, optimized surface, volume). The surface curvature and edge angle mesh size restrictions (off by default) are ported too, identical on both tutorial files; so are the STL doctor's batch functions (marking dirty, reverted, inconsistent and non-smooth triangles, smoothing dirty normals, reverted points, all normals and the geometry, normals from the geometry, inverting, deleting and orienting triangles, removing dirty triangles, body count and info) and the writers (`Save`: ASCII `.stl`, binary `.stlb`, `.stle` with confirmed edges, byte for byte), identical on all four files, including upstream's global terminate flag that a wrongly oriented neighbour sets. The doctor's interactive edge editing is ported too: confirming, excluding and marking edges as candidates by selected triangle, line or cluster, with undo; external edges; the vicinity of the selection; moving the selected point; and the edges, edge data, AVL and marked-triangle files, byte for byte against C++ on four STL models. Visualization is not ported. |
| [`netgen-csg`](crates/csg) | `libsrc/csg` | Constructive solid geometry: the algebraic primitives (plane, sphere, cylinder, elliptic cylinder, ellipsoid, cone, elliptic cone, torus) and bricks, solid trees with tangential and reduced solids, `.geo` files (`ParseCSG` with translations, rotations, flags, boundary conditions, user points, singular faces, edges and points, identifications), identic surfaces, the special point search by box subdivision and its analysis, edge following and analysis, surface meshing in tangent planes with boundary conditions, separated-face splitting, singular edges and points, periodic identifications, and volume meshing. Identical to C++ byte for byte on 31 netgen tutorial geometries at every stage (special points, points, edges, surface, volume). For `manyholes` (154,511 tetrahedra) the repository keeps only the special points, points and edges, so the largest volume mesh `cargo test` checks has 17,834 tetrahedra (`cubemcyl`). Revolutions and extrusions along 3D spline paths are ported too (the revolution and extrusion tutorials match). Polyhedra (triangle and quad faces, per-face boundary conditions) match on two custom geometries. Close-surface identifications (quad layers, copied faces, prisms, domains) match on three custom geometries. Spline surfaces (upstream's Python-only `SplineSurface`), the triangle approximation for visualization (`triapprox.cpp`, the surfaces' `GetTriangleApproximation`) and the spline tube (`spline3d.cpp`) are ported too. The geometry stored in mesh files (`LoadSurfaces`, the `csgsurfaces` after `endmesh`) is read back: loaded meshes curved with it are identical to C++ on eight geometries (sphere, cylinder, torus, cone, ellipsoid, elliptic cylinder, extrusion, revolution), including upstream's inverted `islast` flag of revolution faces. |
| [`netgen-interface`](crates/interface) | `libsrc/interface` (the user formats) | Mesh file formats: all 24 writers netgen registers (Abaqus, Chemnitz, DIFFPACK, edge element, Elmer, FEAP, FEPP, Fluent, Gmsh 1 and 2, JCMwave, Medit, neutral, OpenFOAM 1.5+ plain and "compressed", PERMAS, STL plain and per boundary condition, surface mesh, CST TET, TecPlot, Tochnog, VRML line and face sets) and the readers (neutral, surface mesh, STL, I-DEAS universal, Medit, CST TET, Pro/ENGINEER neutral, Olaf). Writers are identical to C++ byte for byte on six meshes (tetrahedra, prisms, quad surfaces, second order, 2D), including the partial files and errors upstream leaves; readers give identical `.vol` files on seven inputs. Where upstream crashes (TET and FEPP 2D import, some writers on some meshes) the port does what was intended or reports an error. CGNS (an optional upstream dependency) is not ported. |
| [`netgen-nglib`](crates/nglib) | `nglib/nglib.cpp` | The nglib library interface as a safe Rust API: meshes built point by point or loaded and merged, volume meshing of surface meshes with mesh size restrictions, STL geometries from files or added triangles and edges, 2D spline geometries, uniform refinement and second order for plain, 2D, STL and CSG meshes. The globals upstream keeps (meshing parameters, STL input) live in a context. Identical to C++ on the meshes and queries of an nglib session (cube, STL file, STL triangles, 2D, merge). hp refinement (`hprefinement.cpp`, `classifyhpel.hpp`, the `hpref_*.hpp` rules generated by `goldens/gen_hpref_tables.py`) lives in `netgen-meshing` and is tested here: refined meshes, hp elements and orders identical to C++ for 2D trigs and quads and CSG meshes with singular points, edges and faces. Bisection refinement (`bisect.cpp`) is tested here too: CSG (curved, periodic, prism layers) and 2D meshes bisected twice with marked elements, with and without `refine_hp`, identical to C++ including the refinement hierarchy. The interface finite element codes use (`nginterface_v2.cpp`'s `Ngx_Mesh` and `nginterface.cpp`'s `Ng_*` functions) is `NgxMesh`: elements, nodes, element transformations with Jacobians and Hessians, single and multi-point (through the coarse mesh after hp refinement), point location, hierarchies, refinement and curving, identical to C++ on curved, 2D, periodic, bisected and hp-refined meshes; MPI, visualization and Tcl hooks are not ported. |
| [`netgen-solidcore`](crates/solidcore-geom) | (replaces `libsrc/occ`) | netgen's geometry interface over [solidcore](https://github.com/tangency-labs/solidcore)'s B-rep record, and a STEP reader through solidcore. Meshes solidcore's primitives (box, cylinder, sphere, cone, torus) and STEP parts into closed, positively oriented meshes whose volumes match solidcore's to within 0.2% on the test parts. Faces are meshed like netgen's OCC geometry: in their parameters (`OCCSurface`'s chart, ported over a generic `ParametricSurface`), in tangent planes if that fails, with bent edges split; the mesh size comes from OCC's analysis, with solidcore's tessellator (`solidcore-tess`) standing in for OpenCascade's `BRepMesh_IncrementalMesh` as the triangulation the face curvature is sampled on. Like upstream's `LoadOCC_STEP`, a STEP file becomes one geometry of all its solids, each placed as the assembly places its part (once per use), with upstream's shape properties: names of solids, faces, edges and shells, colours of styled solids, faces and edges, and netgen's `netgen_geometry_properties` (maxh, hpref) and `netgen_geometry_identification` (periodic and other face identifications) items; `SolidGeometry::to_step` writes them (`WriteSTEP`). The nglib OCC interface (`Ng_OCC_Load_STEP`, `SetLocalMeshSize`, `GenerateEdgeMesh`, `GenerateSurfaceMesh`, `Generate_SecondOrder`, `Uniform_Refinement`, the face map) is `SolidGeometry`'s methods; second-order meshes, refinement and curved elements follow the surfaces. 2D geometries of planar sheets (upstream's OCC geometry of dimension 2, with `FixFaceOrientation` turning sheets whose normal points down) mesh with the faces as domains, and the solids' and faces' mesh sizes pass on to faces and edges as upstream. There are no C++ goldens here (upstream needs OpenCascade), so the tests check the meshes against the exact geometry. The kernel operations are solidcore's: gluing (upstream's `GlueGeometry`: the solids imprinted on each other and their coinciding faces made one, so touching solids mesh conformingly with a face between their domains; tested on boxes in full and partial contact and a cylinder standing on a box), sewing (`SewFaces`/`MakeSolid`) and healing (`HealGeometry`). OpenCascade BREP files (`load_brep`, `Ng_OCC_Load_BREP`) and IGES files (`load_iges`, `Ng_OCC_Load_IGES`: manifold solid B-reps, and trimmed-surface models sewn into solids) are read into solidcore records without OpenCascade, and `SolidGeometry::to_brep` writes BREP; tested on round trips and hand-written files (no file written by OpenCascade itself), without offset curves and surfaces, binary BREP, compressed IGES, IGES 114/130/140 and boundaries given only in parameter space. Not a default workspace member (solidcore is a long first build): `cargo test -p netgen-solidcore`. |

Every upstream source outside the following is ported and tested against
C++ goldens, or documented above as unreachable upstream (dead code,
Python-only entry points). Left out, as not needed for now:

- the GUI, visualization and Tcl layers (`libsrc/visualization`, `vs*.cpp`,
  `*pkg.cpp`);
- the Python bindings (`python_*.cpp`);
- MPI mesh distribution (`parallelmesh.cpp`, `paralleltop.cpp`);
- the CGNS export (`rw_cgns.cpp`, needs the CGNS library).

`libsrc/occ` is not ported as OpenCascade code: solidcore replaces the
kernel and `netgen-solidcore` provides the OCC geometry's functions over it.

## Building and testing

```bash
cargo test
```

```bash
cargo clippy --workspace --all-targets -- -D warnings
```

solidcore comes from a fork next to this repository: clone
github.com/tangency-labs/solidcore to `../solidcore` and check out its branch
`portable-math` (the `[patch]` at the end of [Cargo.toml](Cargo.toml) points
there; cargo needs it for every command, as it resolves the whole workspace).
The fork pins solidcore's transcendental functions to the `libm` crate, behind
its own `portable-math` feature, which `netgen-solidcore`'s tests and examples
turn on. A crate that depends on `netgen-solidcore` by git gets upstream
solidcore without it: in wasm `std` calls the same `libm`, while a native build
may round differently.

The solidcore geometry is outside the default members; its tests need the
kernel's 8 MiB stack:

```bash
RUST_MIN_STACK=8388608 cargo test -p netgen-solidcore
```

### Defaults and C++ mode

By default the port gives the same bits on every platform, wasm included,
and fixes upstream quirks where they hurt the mesh. Two switches give output
byte-identical to C++ netgen on the same machine:

- the `cpp-math` cargo feature (on `netgen-gprim`, forwarded by every crate):
  `pow`, `exp`, `ln`, `hypot` and the port's direct `sin`/`cos`/`atan2` calls
  use the platform's libm, like C++, instead of the pure-Rust `libm` crate
  (the one std uses on wasm). netgen's own `sin`, `cos`, `atan2`, `acos` and
  `cbrt` are ngcore's polynomials either way.
- `MeshingParameters::cpp_compat`: keeps upstream's quirks. So far one:
  upstream keeps the `fixed` flags the open-face repair of volume meshing sets
  on a single domain, so `OptimizeVolume` skips most of the mesh; by default
  they are cleared first.

On a 1.2 million tetrahedra STEP model the quirk showed up with solidcore on
the platform libm: its surface needed the repair, which left most tets
fixed, and the result kept 1,687,013 tetrahedra with a worst badness of
1.1e7. With solidcore's math pinned (the fork) the surface needs no repair,
so all four combinations of the switches give the same mesh, 1,186,324
tetrahedra, the same `.vol` natively and in wasm.

The library compiles to `wasm32-unknown-unknown` with no imports (threads
are used only off wasm). Under Node, the 21 2D golden cases, four CSG cases
(sphere, cubeandspheres, boxcyl, matrix) and `part1.stl` mesh to the same files
as C++, and solidcore's primitives and that STEP model to the same meshes as
natively. One source of difference remains: solidcore's tessellator uses the
`spade` crate, which calls std's `log2`/`exp2` (the platform's libm); it did
not change the STEP model above. Large models need a big stack
(`-C link-arg=-zstack-size=67108864`); that model took 1.8 GB of wasm memory.

### Modern mode

`MeshingParameters::modern` (its default is the `modern` cargo feature)
swaps in newer algorithms where they give better or faster meshes; the
meshes then differ from C++ netgen's, and stay the same on every platform:

- surfaces: frontal-Delaunay meshing of each parametric face in its
  parameters, in the metric of the surface (Rebay's point placement, exact
  orientation tests); at a pole (a cone's apex, a sphere's poles) the loop is
  closed along the pole line, the edges meeting the pole the way they
  approach it, and the triangles there collapse into a fan; a
  boundary run along an iso-line is put on one exact line (rounding would
  leave dents whose triangles stand across a narrow face); where the curves of
  two edges leave a small gap at their vertex (a model within its CAD
  tolerance) their ends become one; a face whose loop stays open, or whose
  triangles would fold, keeps the advancing front;
- volume: Bowyer-Watson Delaunay with exact predicates and symbolic
  perturbation, in BRIO/Hilbert order; front faces the Delaunay mesh misses
  are recovered by flips instead of upstream's cleanup and re-meshing, and
  inside and outside are told apart by the recovered faces;
- optimization: passes on the worst tets (edge removal, multi-face removal,
  max-min smoothing).

On the 3408-face STEP model `uz` (maxh unlimited), with the advancing-front
surface and with the frontal-Delaunay one (all 3408 faces frontal, 252 of
them with a pole):

| surface | triangles | surface time | tets | tets under 10° | mean badness | volume error |
|---|---|---|---|---|---|---|
| advancing front | 314,822 | 14.9 s | 1,174,555 | 1,115 | 3.344 | +0.56 % |
| frontal Delaunay | 343,560 | 12.5 s | 1,234,461 | 1,126 | 3.286 | +0.45 % |

The volume error is against the volume both surfaces give once corrected
for the chords of their triangles (they agree to 1e-5). Every missing front
face (about 1,900) is recovered, none is left to the advancing front. The
smallest angles are set by the edge discretization of narrow faces: every
surface triangle under 10° has its three corners on CAD edges. The whole
run takes 54.4 s, against 63.2 s with modern mode off (volume meshing 9.9 s
against 19.8 s), measured one after the other.

To mesh a STEP file (writes one `.vol` per solid):

```bash
RUST_MIN_STACK=8388608 cargo run --release -p netgen-solidcore --example mesh_step -- part.step 2
```

## Golden tests

Each crate is checked **bit for bit** against the C++ netgen. Run them in
C++ mode (`cargo test --features netgen-gprim/cpp-math`) for the full check;
in the default mode they pass too, but the field line and `ExtendCurving`
tests skip comparing, since their output holds the platform libm's last
digits. The generators in
[goldens/cpp](goldens/cpp) are built against a netgen checkout, run the C++ code
on pseudo-random and degenerate inputs, and write inputs plus expected outputs to
`crates/*/tests/data/`. The Rust tests replay them:

- `gprim.golden`: one record per call, inputs and outputs as IEEE-754 bits.
- `vol/<case>.vol`: meshes built with the C++ API and saved, plus hand-written
  files in older formats. For each, `<case>.dump` is the C++ mesh state after
  `Mesh::Load` and `<case>.resave.vol` what `Mesh::Save` writes for it.
- `localh.golden`: mesh-size trees built by random operation sequences,
  directly and through a `Mesh`, with every box (centre, size, flags, links)
  and query results.
- `rules3.golden`: the parsed volume meshing rules.
- `mesh3/`: closed surface meshes (boxes, spheres, jittered variants, two
  boxes sharing a face, quad boxes) and the meshes C++ makes from them: one
  advancing front pass, Delaunay, every single optimization step (Jacobian
  smoothing also with the worst-case goal and on hand-made second-order
  tets), `MeshVolume` with and without Delaunay, `OptimizeVolume` (also with
  `j` steps) and `ImproveMeshJacobian`. Upstream's
  threaded `OptimizeVolume` varies from run to run, so the goldens run it
  serially; meshes with open faces are not optimized, since upstream's
  `SwapImprove` then reads out of bounds.
- `mesh2/`: planar polygons meshed by `Meshing2` with a plane geometry,
  with triangles and with quads (`<case>.quad.*`), each surface
  optimization step and `OptimizeSurface`.
- `geom/`: a box geometry (a fixture implementing netgen's geometry
  interface on both sides) meshed by `NetgenGeometry::GenerateMesh` up to the
  edges, the optimized surface, the optimized volume, refined (tet meshes)
  and made second order;
  also with quads, periodic in one or two directions, and as a plate with
  close surfaces; boundary layers grown on some of these meshes
  (`bl_*`); and a planar rectangle (dimension 2) with and without 2D
  boundary layers (`rect2d*`); a box with a bumped top face curved to orders
  2 to 4, also quad-dominated and with a prism layer under the bump
  (`*_bump*`: the `.vol` files and the mapping evaluated on every segment,
  surface and volume element).

- `crates/geom2d/tests/data/vol/`: `.in2d` files (`../in2d/`, the netgen
  tutorials plus custom ones) meshed by `MeshFromSpline2D`, also by Delaunay,
  refined, second order and curved (`*_hi.*`), and `CSG2d` geometries
  (`csg_*`).

- `crates/stl/tests/data/vol/`: `.stl` files (`../stl/`, the netgen tutorials
  plus a generated cube and cylinder) loaded (`*.topo.txt`) and meshed up to
  each stage (`*.edges.vol`, `*.surf.vol`, `*.optsurf.vol`, `*.vol`).

- `crates/meshing/tests/data/meshops/`: a hand-built hex/pyramid grid, the
  prism layer mesh and a tet mesh after the `meshclass.cpp` analysis and
  editing functions (`.vol` files and quality, incidence dumps), and a
  second-order cube repaired by `ValidateSecondOrder`.

- `crates/stl/tests/data/doctor/`: the same `.stl` files after the batch
  STL doctor functions (marked triangles, smoothed normals, badness, moved
  points) with default and strong doctor parameters, and after the other
  doctor actions in sequence (`*.doctor2.txt`).

- `crates/csg/tests/data/vol/`: `.geo` files (`../geo/`, the netgen
  tutorials) meshed up to each stage (`*.points.vol`, `*.edges.vol`,
  `*.surf.vol`, `*.vol`), with their analysed special points
  (`*.specpoints.txt`).

- `crates/csg/tests/data/loadsurf/`: CSG meshes loaded with the surfaces
  stored in them and curved to order 3 (`*.curved.vol`).

- `crates/interface/tests/data/`: meshes (`vol/`) written in every format
  (`out/<mesh>/<format>/`), and files in the readable formats (`read/`) read
  and saved as `.vol` (`readvol/`).

To regenerate (only needed when changing the generators or the upstream pin),
first build netgen without GUI/Python/OCC:

```bash
cmake -GNinja -DUSE_SUPERBUILD=OFF -DUSE_GUI=OFF -DUSE_PYTHON=OFF -DUSE_OCC=OFF -DUSE_NATIVE_ARCH=OFF .. && ninja
```

then run the generator script:

```bash
NETGEN_SRC=/path/to/netgen NETGEN_BUILD=/path/to/netgen/build goldens/build.sh
```

## Porting rules

These keep the port bit-identical to upstream in C++ mode (see "Defaults and
C++ mode" above), which is what lets us compare whole meshes.

1. **Same arithmetic, same order.** Sum loops from index 0 starting at `0.0`,
   keep upstream's parenthesization, and copy constants digit for digit. netgen
   builds with `-ffp-contract=off` and Rust never fuses multiply-adds on its
   own, so the results agree exactly.
2. **Use ngcore's math, not libm.** netgen's `mydefs.hpp` has
   `using ngcore::math::{sin, cos, atan2, acos, cbrt}`, so all of netgen uses
   ngcore's Cephes-style polynomials. Use `netgen_gprim::math`, never
   `f64::sin` and friends. (`sqrt` is the IEEE hardware operation on both sides.)
   A bonus: results are then the same on every platform.
3. **`min2`/`max2`, not `f64::min`/`max`.** They differ for `-0.0` and NaN.
   The same goes for `if a < b { b = a }` patterns: keep them explicit.
4. **Keep quirks, document them.** Where upstream has odd behaviour (e.g.
   `Vec::Normalize` adds `1e-40`, `MinDistLL2` returns overwritten parameters,
   `Transformation(c, axes, angle)` uses an unnormalized frame vector), port it
   as is and say so in the doc comment. A fix becomes the default only with
   the upstream behaviour kept behind `cpp_compat` (or `cpp-math` for libm),
   so the goldens still compare.
5. **Keep iteration order.** Search trees must return elements in upstream's
   order (mesh generation depends on it). That's why `BoxTree` reimplements
   ngcore's `QuickSortI` instead of using `sort_by`.
6. **Same text, same bytes.** Text formats go through the iostream
   emulation in `netgen-mesh` (`%g` / fixed formatting with C++'s precision,
   width and `showpoint` state; `>>` and `getline` parsing), so files match
   upstream byte for byte, quirks included.
7. **Idiomatic where it's free.** Arenas with indices instead of pointers,
   `Option` instead of error codes plus out-parameters, `HashMap` instead of
   closed hash tables where only lookups matter (the ones netgen iterates are
   ported exactly), errors instead of silently truncated input, no `unsafe`
   (`unsafe_code = "forbid"`).

## License

LGPL-2.1, like netgen (see [LICENSE](LICENSE)).
