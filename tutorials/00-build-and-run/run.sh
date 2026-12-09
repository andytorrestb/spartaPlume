#!/usr/bin/env bash
# Tutorial 00: run SPARTA's own examples/free on 1 and on 4 processes.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 00-build-and-run

cp "$SPARTA_SRC/examples/free/in.free" "$SPARTA_SRC/examples/free/ar.species" "$RUN/"
NP=1 run_sparta in.free log.np1
NP=4 run_sparta in.free log.np4
echo "outputs in $RUN; now run: python tutorials/00-build-and-run/check.py"
