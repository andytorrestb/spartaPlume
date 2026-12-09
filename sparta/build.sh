#!/usr/bin/env bash
# Build SPARTA for this repository (WSL or Linux), into $SPARTA_BUILD.
#   1. extract the SPARTA tarball, if the source is not there yet;
#   2. configure with CMake and the mpi_big preset (64-bit cell IDs), and build;
#   3. link $SPA to the binary.
# Safe to re-run: a second run only rebuilds what changed.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"

if [ ! -d "$SPARTA_SRC" ]; then
    tarball="${SPARTA_TARBALL:-$SPARTAPLUME_ROOT/../sparta.tar.gz}"
    [ -f "$tarball" ] || { echo "no SPARTA tarball at $tarball (set SPARTA_TARBALL)" >&2; exit 1; }
    # tar is killed by SIGPIPE once head has its line; that is expected, not an error.
    top="$( (tar tzf "$tarball" || true) | head -1 | cut -d/ -f1)"
    want="sparta-$(cat "$SPARTAPLUME_ROOT/sparta/VERSION")"
    if [ "$top" != "$want" ]; then
        echo "$tarball holds $top, but this repository is pinned to $want (sparta/VERSION)" >&2
        exit 1
    fi
    mkdir -p "$SPARTA_BUILD"
    tar xzf "$tarball" -C "$SPARTA_BUILD"
fi

cmake -S "$SPARTA_SRC/cmake" -B "$SPARTA_SRC/build" \
      -C "$SPARTA_SRC/cmake/presets/mpi_big.cmake"
cmake --build "$SPARTA_SRC/build" -j "${JOBS:-16}"

binary="$(find "$SPARTA_SRC/build" -maxdepth 3 -type f -name spa_mpi_big -perm -u+x | head -1)"
[ -n "$binary" ] || { echo "the build finished but spa_mpi_big was not found" >&2; exit 1; }
mkdir -p "$(dirname "$SPA")"
ln -sf "$binary" "$SPA"
echo "SPARTA ready: $SPA -> $binary"
