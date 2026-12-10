#!/usr/bin/env bash
# Tutorial 07: adapt the grid (Kn = 1), then rerun tutorials 05 and 06 on it.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 07-amr

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data="$here/../../data"
top="$RUN"

# One folder per input, each with its own surfaces from the case its input names.
step() {
    local name="$1" input="$2"
    RUN="$top/$name"
    mkdir -p "$RUN"
    cp "$here/$input" "$data/ar.species" "$RUN/"
    write_surfaces "$here/$input"
}

step adapt in.adapt
cp "$data/ar.vss" "$RUN/"
run_sparta in.adapt log.sparta

step plate in.plate
cp "$top/adapt/amr.grid" "$RUN/"
run_sparta in.plate log.sparta

step free in.free
cp "$top/adapt/amr.grid" "$RUN/"
run_sparta in.free log.sparta

echo "outputs in $top; now run: python tutorials/07-amr/check.py"
