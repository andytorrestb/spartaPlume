#!/usr/bin/env bash
# Tutorial 02: collisions in a box of argon at the Kn = 0.01 exit state.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 02-collisions

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cp "$here/in.collide" "$here/../../data/ar.species" "$here/../../data/ar.vss" "$RUN/"
run_sparta in.collide log.sparta
echo "outputs in $RUN; now run: python tutorials/02-collisions/check.py"
