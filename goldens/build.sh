#!/usr/bin/env bash
# Build the C++ golden generators against a netgen checkout and regenerate the
# golden files.
#
# Usage:
#   NETGEN_SRC=/path/to/netgen NETGEN_BUILD=/path/to/netgen/build goldens/build.sh
#
# NETGEN_BUILD must be a configured *and built* netgen (libnglib, libngcore).
# A minimal build that works:
#   cmake -GNinja -DUSE_SUPERBUILD=OFF -DUSE_GUI=OFF -DUSE_PYTHON=OFF \
#         -DUSE_OCC=OFF -DUSE_NATIVE_ARCH=OFF ..  && ninja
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
  -I"$NETGEN_SRC/libsrc" -I"$NETGEN_SRC/libsrc/include"
)
libs=(
  -L"$NETGEN_BUILD" -lnglib -L"$NETGEN_BUILD/libsrc/core" -lngcore
  -Wl,-rpath,"$NETGEN_BUILD" -Wl,-rpath,"$NETGEN_BUILD/libsrc/core"
)

# gprim sources compiled in directly: several functions the harness calls are
# not exported from libnglib (netgen builds with -fvisibility=hidden).
gprim_src=(geom2d.cpp geom3d.cpp geomfuncs.cpp geomtest3d.cpp transform3d.cpp)
srcs=("$here/cpp/gprim_golden.cpp")
for f in "${gprim_src[@]}"; do srcs+=("$NETGEN_SRC/libsrc/gprim/$f"); done

echo "building gprim_golden with $CXX"
"$CXX" "${flags[@]}" "${srcs[@]}" "${libs[@]}" -o "$out/gprim_golden"

rev="$(git -C "$NETGEN_SRC" rev-parse --short HEAD 2>/dev/null || echo unknown)"

dest="$repo/crates/gprim/tests/data/gprim.golden"
"$out/gprim_golden" > "$dest"
echo "wrote $dest ($(wc -l < "$dest") records, netgen $rev)"

echo "building mesh_golden with $CXX"
"$CXX" "${flags[@]}" "$here/cpp/mesh_golden.cpp" "${libs[@]}" -o "$out/mesh_golden"

dest="$repo/crates/mesh/tests/data/vol"
rm -rf "$dest" && mkdir -p "$dest"
"$out/mesh_golden" "$dest"
echo "wrote $dest (netgen $rev)"

# localh.cpp compiled in for the same reason as the gprim sources
echo "building localh_golden with $CXX"
"$CXX" "${flags[@]}" "$here/cpp/localh_golden.cpp" "$NETGEN_SRC/libsrc/meshing/localh.cpp" "${libs[@]}" \
  -o "$out/localh_golden"

dest="$repo/crates/mesh/tests/data/localh.golden"
"$out/localh_golden" "$dest" > /dev/null
echo "wrote $dest ($(wc -l < "$dest") records, netgen $rev)"

# volume meshing rules: the rule classes and generated rule sources are not
# exported from libnglib either
echo "building rules3_golden with $CXX"
rulesrc=()
for r in tetrules prismrules2 pyramidrules pyramidrules2 hexrules; do rulesrc+=("$NETGEN_BUILD/rules/rule_$r.cpp"); done
"$CXX" "${flags[@]}" "$here/cpp/rules3_golden.cpp" "$NETGEN_SRC/libsrc/meshing/parser3.cpp" \
  "$NETGEN_SRC/libsrc/meshing/netrule3.cpp" "$NETGEN_SRC/libsrc/gprim/geom3d.cpp" "${rulesrc[@]}" "${libs[@]}" \
  -o "$out/rules3_golden"

dest="$repo/crates/meshing/tests/data/rules3.golden"
"$out/rules3_golden" "$dest"
echo "wrote $dest ($(wc -l < "$dest") records, netgen $rev)"

# end-to-end advancing front tet meshing: Meshing3 and its helpers are not
# exported either
echo "building mesh3_golden with $CXX"
m="$NETGEN_SRC/libsrc/meshing"
g="$NETGEN_SRC/libsrc/gprim"
"$CXX" "${flags[@]}" "$here/cpp/mesh3_golden.cpp" "$m/meshing3.cpp" "$m/adfront3.cpp" "$m/geomsearch.cpp" \
  "$m/ruler3.cpp" "$m/parser3.cpp" "$m/netrule3.cpp" "$m/localh.cpp" "$g/geom3d.cpp" "$g/geomtest3d.cpp" \
  "$g/geomfuncs.cpp" "${rulesrc[@]}" "${libs[@]}" -o "$out/mesh3_golden"

dest="$repo/crates/meshing/tests/data/mesh3"
rm -rf "$dest" && mkdir -p "$dest"
"$out/mesh3_golden" "$dest" | grep -v '^ *El:'
echo "wrote $dest (netgen $rev)"
