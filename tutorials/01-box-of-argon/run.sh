#!/usr/bin/env bash
# Tutorial 01: a box of argon at rest.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
prepare_run_dir 01-box-of-argon

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cp "$here/in.box" "$here/../../data/ar.species" "$RUN/"
run_sparta in.box log.sparta
echo "outputs in $RUN; now run: python tutorials/01-box-of-argon/check.py"
