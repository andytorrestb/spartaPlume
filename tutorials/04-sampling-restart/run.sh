#!/usr/bin/env bash
# Tutorial 04: fill, restart, sample; then convert the grid dumps for ParaView.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 04-sampling-restart

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cp "$here/in.fill" "$here/in.sample" "$here/grid.desc" "$here/../../data/ar.species" "$RUN/"
run_sparta in.fill log.fill
run_sparta in.sample log.sample
# As in tutorial 03: the dump's first snapshot (step 500) precedes any averaging.
rm -f "$RUN/dump.grid.500"

# grid2paraview needs VTK, which the system python3 has (apt: python3-vtk9).
cd "$RUN"
/usr/bin/python3 "$SPARTAPLUME_ROOT/sparta/grid2paraview_serial.py" grid.desc plume_pv -r dump.grid.*
echo "outputs in $RUN; now run: python tutorials/04-sampling-restart/check.py"
