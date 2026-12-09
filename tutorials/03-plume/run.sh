#!/usr/bin/env bash
# Tutorial 03: the collisionless plume at Kn = 100.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 03-plume

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cp "$here/in.plume" "$here/../../data/ar.species" "$RUN/"
run_sparta in.plume log.sparta
# A dump writes at the first step of the run that defines it (step 500), before any
# averaging: that snapshot is all zeros. Keep only the 20 batch averages.
rm -f "$RUN/dump.grid.500"
echo "outputs in $RUN; now run: python tutorials/03-plume/check.py"
