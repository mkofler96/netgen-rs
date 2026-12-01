#!/usr/bin/env bash
# Build the C++ golden generators against a netgen checkout and regenerate the
# golden files.
#
# Usage:
#   NETGEN_SRC=/path/to/netgen NETGEN_BUILD=/path/to/netgen/build goldens/build.sh
#
# NETGEN_BUILD must be a configured *and built* netgen. A minimal build that
# works:
#   cmake -GNinja -DUSE_SUPERBUILD=OFF -DUSE_GUI=OFF -DUSE_PYTHON=OFF \
#         -DUSE_OCC=OFF -DUSE_NATIVE_ARCH=OFF ..  && ninja
#
# The generators link netgen's object files directly rather than libnglib:
# netgen builds with -fvisibility=hidden, so most of the mesher is not
# exported from the shared library, but hidden symbols link fine statically.
# The generators thus run exactly the code libnglib contains.
#
# Compiler flags must match netgen's own (-O2 -ffp-contract=off), otherwise the
# C++ side may fuse multiply-adds and the goldens stop being reproducible.
set -euo pipefail

: "${NETGEN_SRC:?set NETGEN_SRC to the netgen source checkout}"
: "${NETGEN_BUILD:?set NETGEN_BUILD to a built netgen build directory}"
CXX="${CXX:-c++}"

here="$(cd "$(dirname "$0")" && pwd)"
repo="$(dirname "$here")"
out="$here/build"
mkdir -p "$out"

flags=(
  -std=gnu++17 -O2 -ffp-contract=off -DNDEBUG -DHAVE_DLFCN_H
  -I"$NETGEN_BUILD" -I"$NETGEN_SRC" -I"$NETGEN_SRC/include"
  -I"$NETGEN_SRC/libsrc" -I"$NETGEN_SRC/libsrc/include" -I"$NETGEN_SRC/nglib" -I"$NETGEN_SRC/libsrc/geom2d"
)
# all of nglib except the Tcl GUI glue
find "$NETGEN_BUILD/CMakeFiles/nglib.dir" -name '*.o' -not -path '*/ng/*' > "$out/nglib_objs.txt"
libs=(
  "@$out/nglib_objs.txt" -L"$NETGEN_BUILD/libsrc/core" -lngcore -lz
  -Wl,-rpath,"$NETGEN_BUILD/libsrc/core"
)
rev="$(git -C "$NETGEN_SRC" rev-parse --short HEAD 2>/dev/null || echo unknown)"

build() {
  echo "building $1 with $CXX"
  "$CXX" "${flags[@]}" "$here/cpp/$1.cpp" "${libs[@]}" -o "$out/$1"
}

build gprim_golden
dest="$repo/crates/gprim/tests/data/gprim.golden"
"$out/gprim_golden" > "$dest"
echo "wrote $dest ($(wc -l < "$dest") records, netgen $rev)"

build mesh_golden
dest="$repo/crates/mesh/tests/data/vol"
rm -rf "$dest" && mkdir -p "$dest"
"$out/mesh_golden" "$dest"
echo "wrote $dest (netgen $rev)"

build localh_golden
dest="$repo/crates/mesh/tests/data/localh.golden"
"$out/localh_golden" "$dest" > /dev/null
echo "wrote $dest ($(wc -l < "$dest") records, netgen $rev)"

build rules3_golden
dest="$repo/crates/meshing/tests/data/rules3.golden"
"$out/rules3_golden" "$dest"
echo "wrote $dest ($(wc -l < "$dest") records, netgen $rev)"

build mesh3_golden
dest="$repo/crates/meshing/tests/data/mesh3"
rm -rf "$dest" && mkdir -p "$dest"
"$out/mesh3_golden" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build mesh2_golden
dest="$repo/crates/meshing/tests/data/mesh2"
rm -rf "$dest" && mkdir -p "$dest"
"$out/mesh2_golden" "$dest"
echo "wrote $dest (netgen $rev)"

build geom_golden
dest="$repo/crates/meshing/tests/data/geom"
rm -rf "$dest" && mkdir -p "$dest"
"$out/geom_golden" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build geom2d_golden
dest="$repo/crates/geom2d/tests/data/vol"
rm -rf "$dest" && mkdir -p "$dest"
"$out/geom2d_golden" "$repo/crates/geom2d/tests/data/in2d" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build stl_golden
dest="$repo/crates/stl/tests/data/vol"
rm -rf "$dest" && mkdir -p "$dest"
"$out/stl_golden" "$repo/crates/stl/tests/data/stl" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build csg_golden
dest="$repo/crates/csg/tests/data/vol"
rm -rf "$dest" && mkdir -p "$dest"
"$out/csg_golden" "$repo/crates/csg/tests/data/geo" "$dest" | grep -v '^ *El:'
# manyholes' surface and volume meshes are 11 MB; keep its early stages only
rm -f "$dest/manyholes.surf.vol" "$dest/manyholes.vol"
# keep the smaller triangle approximations only
find "$dest" -name '*.triapprox.txt' -size +200k -delete
echo "wrote $dest (netgen $rev)"

build interface_golden
dest="$repo/crates/interface/tests/data/out"
rm -rf "$dest" && mkdir -p "$dest"
# one process per mesh and format: some upstream writers crash on some
# meshes (those pairs are left out); run from a scratch directory, as some
# writers leave files in the working directory
work="$(mktemp -d)"
for m in "$repo"/crates/interface/tests/data/vol/*.vol; do
  for f in $("$out/interface_golden" list); do
    (cd "$work" && "$out/interface_golden" "$dest" "$m" "$f" > /dev/null 2>&1) ||
      { echo "crash: $(basename "$m") $f"; rm -rf "$dest/$(basename "$m" .vol)/$f"; }
  done
done
rm -rf "$work"
echo "wrote $dest (netgen $rev)"

# readers: each input read by its format and saved as .vol (the TET and
# FEPP 2D readers crash upstream, Olaf's reads uninitialized data: none)
read_dest="$repo/crates/interface/tests/data/readvol"
rm -rf "$read_dest" && mkdir -p "$read_dest"
rd="$repo/crates/interface/tests/data/read"
while read -r name format input; do
  [ "$format" = "-" ] && format=""
  format="${format//_/ }"
  "$out/interface_golden" read "$format" "$rd/$input" "$read_dest/$name.vol" > /dev/null
done <<'CASES'
twobricks_neutral Neutral_Format twobricks_neutral.mesh
twobricks_medit Medit_Format twobricks_medit.mesh
squarecircle_medit Medit_Format squarecircle_medit.mesh
twobricks_surf - twobricks.surf
twobricks_stl - twobricks.stl
cube_unv - cube.unv
tet_fnf - tet.fnf
CASES
echo "wrote $read_dest (netgen $rev)"

build nglib_golden
dest="$repo/crates/nglib/tests/data/out"
rm -rf "$dest" && mkdir -p "$dest"
"$out/nglib_golden" "$repo/crates/nglib/tests/data/in" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build hp_golden
dest="$repo/crates/nglib/tests/data/hpout"
rm -rf "$dest" && mkdir -p "$dest"
"$out/hp_golden" "$repo/crates/nglib/tests/data/hp" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build bisect_golden
dest="$repo/crates/nglib/tests/data/bisectout"
rm -rf "$dest" && mkdir -p "$dest"
"$out/bisect_golden" "$repo/crates/nglib/tests/data/bisect" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build extcurve_golden
dest="$repo/crates/csg/tests/data/extcurve"
rm -rf "$dest" && mkdir -p "$dest"
"$out/extcurve_golden" "$repo/crates/csg/tests/data/geo" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build surfgeom_golden
dest="$repo/crates/meshing/tests/data/surfgeom"
rm -rf "$dest" && mkdir -p "$dest"
"$out/surfgeom_golden" "$dest" | grep -v '^Warning'
echo "wrote $dest (netgen $rev)"

build fieldlines_golden
dest="$repo/crates/meshing/tests/data/fieldlines"
rm -rf "$dest" && mkdir -p "$dest"
"$out/fieldlines_golden" "$repo/crates/csg/tests/data/geo" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build debugging_golden
dest="$repo/crates/meshing/tests/data/debugging"
rm -rf "$dest" && mkdir -p "$dest"
"$out/debugging_golden" "$repo/crates/meshing/tests/data/fieldlines/cube.vol" "$dest" > /dev/null
echo "wrote $dest (netgen $rev)"

build misc_golden
dest="$repo/crates/csg/tests/data/misc"
rm -rf "$dest" && mkdir -p "$dest"
"$out/misc_golden" "$repo/crates/meshing/tests/data/fieldlines/cube.vol" "$dest" > /dev/null
echo "wrote $dest (netgen $rev)"

build topology_golden
dest="$repo/crates/nglib/tests/data/topology"
rm -rf "$dest" && mkdir -p "$dest"
"$out/topology_golden" "$repo/crates" "$repo/crates/csg/tests/data/geo" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build ngx_golden
dest="$repo/crates/nglib/tests/data/ngx"
rm -rf "$dest" && mkdir -p "$dest"
"$out/ngx_golden" "$repo/crates" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build stldoctor_golden
dest="$repo/crates/stl/tests/data/doctor"
rm -rf "$dest" && mkdir -p "$dest"
"$out/stldoctor_golden" "$repo/crates/stl/tests/data/stl" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build meshops_golden
dest="$repo/crates/meshing/tests/data/meshops"
rm -rf "$dest" && mkdir -p "$dest"
"$out/meshops_golden" "$repo/crates" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build loadsurf_golden
dest="$repo/crates/csg/tests/data/loadsurf"
rm -rf "$dest" && mkdir -p "$dest"
"$out/loadsurf_golden" "$repo/crates/csg/tests/data/vol" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build stldoctor_edit_golden
dest="$repo/crates/stl/tests/data/doctor_edit"
rm -rf "$dest" && mkdir -p "$dest"
"$out/stldoctor_edit_golden" "$repo/crates/stl/tests/data/stl" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"

build volbin_golden
dest="$repo/crates/mesh/tests/data/volbin"
rm -rf "$dest" && mkdir -p "$dest"
"$out/volbin_golden" "$repo/crates" "$dest" 2>&1 | grep -v 'WARNING: Mesh archive'
echo "wrote $dest (netgen $rev)"

# the DOLFIN writer (not registered upstream)
dd="$repo/crates/interface/tests/data/dolfin"
rm -rf "$dd" && mkdir -p "$dd"
for m in twobricks closelayer squarecircle; do
  "$out/interface_golden" dolfin "$repo/crates/interface/tests/data/vol/$m.vol" "$dd/$m.xml" > /dev/null
done
