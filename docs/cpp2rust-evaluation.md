# Can cpp2rust help port netgen to Rust?

Evaluated 2026-11-29 against:

| Project | Commit | License |
|---|---|---|
| [NGSolve/netgen](https://github.com/NGSolve/netgen) | `472a203` | LGPL-2.1 |
| [Cpp2Rust/cpp2rust](https://github.com/Cpp2Rust/cpp2rust) | `09d7859` | MIT |
| [tangency-labs/solidcore](https://github.com/tangency-labs/solidcore) | `70832f0` | Apache-2.0 |

Toolchain: macOS arm64, Homebrew LLVM 23.1.6, Rust 1.100.0.

## Short answer

**Not as the main porting tool.** cpp2rust is a solid research tool, but on
netgen it:

1. **crashes on real netgen sources.** Every netgen `.cpp` includes
   `mystdlib.h` → all of `ngcore`. Even the smallest file (`gprim/geom2d.cpp`,
   243 lines) pulls in 62 headers / 21.5k lines. cpp2rust translates the whole
   translation unit and stops at the first construct it can't handle. I patched
   my way through 4 distinct blockers before stopping, with no output yet:
   - `std::chrono` time-point arithmetic (`ngcore/utils.hpp` `WallTime`):
     "unsupported CXXOperatorCallExpr"
   - `reinterpret_cast<T*>` in uninstantiated templates (`LocalHeap::Alloc`,
     `GetSymbol<TFunc>`): segfault
   - `reinterpret_cast<std::atomic<T>&>(d)` (`AsAtomic`): reference casts aren't
     supported, and the assert is compiled out, so it segfaults
   - array init-list in a template field initializer: segfault

   The unsafe model crashes on the same headers.
2. **produces safe code that is ~390× slower.** The default "refcount" model
   wraps every variable in `Rc<RefCell<T>>` and every pointer in a runtime-checked
   `Ptr<T>`. On a netgen geometry-kernel extract: C++ 0.07 s, unsafe model
   0.07 s, safe model **27.5 s** (CPU time). Results were bit-identical in all three.
   A mesh generator spends its life in exactly this kind of inner loop.
3. **produces code you wouldn't maintain.** Templates are monomorphized into names
   like `netgen_Vec_3__double_`, operators become `operator_sub_2(...)`,
   references become `Ptr<T>` / `*const T`, and a whole program becomes **one
   `.rs` file**. There are no modules, traits or generics to build on.
4. **has thin std coverage for numeric code.** There was no rule for `sqrt` (cmath
   only had `abs` and `log2`). Adding one was easy
   ([patch](../experiments/cpp2rust/cpp2rust-sqrt-rule.patch)), but netgen also
   relies on `shared_ptr`, `std::function`, `mutex`/`atomic`/`thread`,
   `optional`, `variant`, `tuple` and `stringstream`, and none of those have
   rules yet.

## What it *is* good for

- **A behavioural oracle for leaf numerics.** On self-contained code (no
  ngcore), `--model=unsafe` produced Rust that compiled and ran **bit-identical
  and as fast as the C++**. That's useful as a scratch reference while
  hand-porting a tricky numeric routine: translate an extract, then diff-test the
  idiomatic port against it.
- **Watching it.** It's under active development (PLDI 2026 paper). The
  blockers above are all fixable upstream. Filing them as issues is cheap,
  though the performance and readability of the safe model are inherent to its
  design.

## The experiment (reproducible)

`experiments/cpp2rust/` contains:

- `gprim_extract.cpp`: near-verbatim extract of netgen's `Point`/`Vec`/`Mat`,
  `geomops.hpp` operators, `Det`, `CalcInverse`, `Cross`, `Fastatan2`, and a
  circumcenter routine, plus a 2M-iteration checksum benchmark. ngcore removed.
- `generated/gprim_extract.{refcount,unsafe}.rs`: cpp2rust output, unedited.
- `cpp2rust-sqrt-rule.patch`: the rule I had to add.

```text
C++ (clang -O2)     checksum = 10688500.4300370608   0.07 s user
unsafe model        checksum = 10688500.4300370608   0.07 s user
refcount (safe)     checksum = 10688500.4300370608  27.45 s user
```

To build the generated code: create a cargo crate depending on
`libcc2rs = { path = "<cpp2rust>/libcc2rs" }` and `libc = "0.2"`. Plain `rustc`
needs a pile of `-L` paths.

Notes for building cpp2rust on macOS: `brew install llvm cmake ninja`, configure
with `CC/CXX` pointing at Homebrew clang and
`-DCMAKE_PREFIX_PATH=/opt/homebrew/opt/llvm`. Pass compiler flags as **repeated**
`--cxxflags=<one flag>` options; it's a list option, not a string.

## Recommended porting approach instead

Do a **hand port (LLM-assisted), bottom-up, module by module, with golden
tests against the C++ build**. This is the method solidcore used to port NVIDIA's
SMLib (per-unit plans, committed golden outputs, upstream C++ as a read-only
reference), and it's the reason solidcore is idiomatic, safe Rust.

Netgen sizes (lines incl. headers): meshing 86k, core 28k, csg 26k, stlgeom
14k, interface 12k, occ 12k, visualization 12k, gprim 10k, geom2d 6k,
linalg 3k. Total ≈ 210k. The meshing core (meshclass, meshing2/3, adfront2/3,
improve2/3, delaunay, smoothing3) is ~20k.

Suggested order:

1. **ngcore → std + crates.** Don't port ngcore. `Array`/`Table` become
   `Vec`/CSR structs, `TaskManager`/`ParallelFor` become `rayon`, `Archive`
   becomes `serde`, the profiler becomes `tracing`, `LocalHeap` becomes a bump
   arena (`bumpalo`) or just `Vec`.
2. **gprim + linalg.** `Point<D>`/`Vec<D>`/`Mat<H,W>` as const-generic
   `Copy` structs (or `nalgebra`), `Box`, `ADTree`. Small, pure and testable,
   and cpp2rust's unsafe output works as an oracle here.
3. **Mesh data structures.** `Mesh`, `Element`, `Element2d`, `Segment`,
   typed indices (`PointIndex`, `SurfaceElementIndex`, …), mesh file I/O
   (`.vol`). Golden-test by round-tripping C++-written `.vol` files.
4. **Geometry trait** (see below), then **2D surface meshing** (advancing front
   with netgen's rule files, `improve2`) on a simple geometry (STL or a CSG box).
5. **3D volume meshing**: delaunay, advancing front, `improve3`, smoothing.
6. **Geometry backends**: STL (`stlgeom`), then **solidcore** for B-rep/STEP.
   CSG and geom2d if needed.

Goldens: build C++ netgen (works out of the box with
`-DUSE_GUI=OFF -DUSE_PYTHON=OFF -DUSE_OCC=OFF -DUSE_SUPERBUILD=OFF`), mesh a
fixed set of geometries, record element counts and quality histograms. Exact mesh
equality isn't a realistic target (float order, hash iteration), but statistics
within tolerance are.

## Swapping OCCT for solidcore

Good news: **netgen already isolates OCCT.** All `TopoDS_*` / `BRep_Tool` use
is confined to `libsrc/occ` (21 files). The mesher talks to geometry only
through `libsrc/meshing/basegeom.hpp`:

- `GeometryVertex`: `GetPoint`
- `GeometryEdge`: `GetPoint(t)`, `GetTangent(t)`, `ProjectPoint`,
  `CalcStep(t, sag)`, `GetLength`, `PointBetween`, `Divide`
- `GeometryFace`: `Project`, `ProjectPointGI`, `GetPoint(uv)`, `GetNormal`,
  `GetCurvature`, `GetBoundary`, `GetBoundingBox`, `CalcEdgePointGI`,
  `PointBetween`, `RestrictH`
- `NetgenGeometry`: owns vertices/edges/faces/solids, and drives `Analyse`,
  `FindEdges`, `MeshSurface`, `OptimizeSurface`, identifications

So the plan is to **never port `libsrc/occ`.** Define these as Rust traits on
day one and implement them over solidcore. solidcore already has what's needed:
STEP import (`solidcore-step::read_solids`), B-rep topology traversal
(`topology::{brep,face,vertex,loopuse}`), closest-point queries
(`query::edge::closest_point`, surface projections), and principal curvatures
(`query::continuity::principal_curvatures`). Caveats: solidcore is 0.0.x with an
experimental API and some deferred paths, and it bans `unsafe`/panics, so pin a
commit and keep the adapter thin.

## Licensing note

netgen is LGPL-2.1, and a port is a derivative work, so the Rust port should be
LGPL-2.1 too. solidcore (Apache-2.0) and cpp2rust's runtime (MIT) are
compatible dependencies.
