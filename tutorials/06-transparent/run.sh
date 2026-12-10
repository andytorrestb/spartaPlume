#!/usr/bin/env bash
# Tutorial 06: transparent probes in the Kn = 100 free twin.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 06-transparent

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cp "$here/in.free" "$here/../../data/ar.species" "$RUN/"
write_surfaces "$here/in.free"         # the hemispheres and the plane, from the named case
run_sparta in.free log.sparta
echo "outputs in $RUN; now run: python tutorials/06-transparent/check.py"
