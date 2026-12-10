#!/usr/bin/env bash
# Tutorial 05: a diffuse plate in the collisionless plume (Kn = 100, z/D = 25).
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 05-plate

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cp "$here/in.plate" "$here/../../data/ar.species" "$RUN/"
write_surfaces "$here/in.plate"        # plate.surf, from the case the input names
run_sparta in.plate log.sparta
echo "outputs in $RUN; now run: python tutorials/05-plate/check.py"
