#!/usr/bin/env bash
# Tutorial 08: the four pilots at full resolution, each run as segments that resume from
# restart files (segment.sh), so that one run can span many cluster jobs.
#     bash run.sh                  the laptop smoke: every case in $CASES (default: all
#                                  four), coarsened by run.args, in three segments that
#                                  must halt in startup, halt in sampling, then finish;
#                                  a folder holding a full run that has begun is refused
#     bash run.sh --prepare-full   only prepare the case folders at full resolution, for
#                                  the cluster; a case that has started is refused
#                                  (FORCE=1 prepares it again, deleting that run)
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data="$here/../../data"
: "${RUNS_DIR:?RUNS_DIR is not set}"
top="$RUNS_DIR/08-scaling"
read -r -a cases <<< "${CASES:-Kn100_zD25 Kn100_free Kn0p1_zD25 Kn0p1_free}"

# prepare CASE ARGS: an emptied $top/CASE holding everything a segment reads: the case
# input and the body it includes, the species and collision files, the surfaces, and
# ARGS (the -var overrides every segment passes to SPARTA) as run.args.
prepare() {
    local case="$1" args="$2" input="$here/in.$1" body
    if [ ! -f "$input" ]; then
        echo "no case $case: $input does not exist" >&2
        exit 2
    fi
    RUN="$top/$case"
    rm -rf "$RUN"
    mkdir -p "$RUN"
    body=$(awk '$1 == "include" {print $2}' "$input")
    cp "$input" "$here/$body" "$data/ar.species" "$data/ar.vss" "$RUN/"
    write_surfaces "$input"
    echo "$args" > "$RUN/run.args"
}

# refuse_started CASE: stop, rather than empty a case folder whose run has begun.
refuse_started() {
    local dir="$top/$1"
    if [ "${FORCE:-0}" != 1 ] && { compgen -G "$dir/restart.*" > /dev/null || [ -e "$dir/finished" ]; }; then
        echo "$dir holds a restart or finished file: its run has begun." >&2
        echo "FORCE=1 prepares it again, deleting that run." >&2
        exit 1
    fi
}

# refuse_full_run CASE: stop, rather than let the smoke empty a folder holding a
# full-resolution run (run.args without "mode smoke") that has begun.
refuse_full_run() {
    local dir="$top/$1"
    if [ "${FORCE:-0}" != 1 ] && [ -e "$dir/run.args" ] && ! grep -q -- "-var mode smoke" "$dir/run.args" \
        && { compgen -G "$dir/restart.*" > /dev/null || compgen -G "$dir/log.seg*" > /dev/null \
             || [ -e "$dir/finished" ]; }; then
        echo "$dir holds a full-resolution run that has begun: the smoke will not delete it." >&2
        echo "FORCE=1 runs the smoke there anyway, deleting that run." >&2
        exit 1
    fi
}

# smoke_args CASE: the laptop smoke's overrides. fnum is tutorial 05's weight, 2.3e10 at
# Kn = 100, scaled with the case's density, so every case holds about as many particles.
smoke_args() {
    local fnum
    fnum=$(python -c 'import sys
from spartaplume import inputs
print("%.4g" % (2.3e10 * float(inputs.read_variables(sys.argv[1])["n0"]) / 6.62008e16))' "$here/in.$1")
    echo "-var mode smoke -var maxlevel 4 -var startup_transits 2 -var sample_transits 1 -var n_batches 6 -var fnum $fnum"
}

# expect CODE CASE [ARG...]: run one segment of CASE; stop unless it exits with CODE.
expect() {
    local want="$1" case="$2" got=0
    shift 2
    bash "$here/segment.sh" "$top/$case" "$@" || got=$?
    if [ "$got" != "$want" ]; then
        echo "$case: the segment exited $got, not $want: see $top/$case/log.seg*" >&2
        exit 1
    fi
}

if [ "${1:-}" = --prepare-full ]; then
    for case in "${cases[@]}"; do refuse_started "$case"; done
    for case in "${cases[@]}"; do prepare "$case" ""; done
    echo "prepared ${cases[*]} in $top: run segment.sh on a case folder once per job"
    exit 0
elif [ $# -gt 0 ]; then
    echo "usage: bash run.sh [--prepare-full]" >&2
    exit 2
fi

require_spa
for case in "${cases[@]}"; do refuse_full_run "$case"; done
for case in "${cases[@]}"; do prepare "$case" "$(smoke_args "$case")"; done
for case in "${cases[@]}"; do
    expect 3 "$case" -var stop_s 1                  # halts at the first startup check
    expect 3 "$case" -var halt_sample_batches 3     # halts three batches into sampling
    expect 0 "$case"                                # finishes
done
echo "outputs in $top; now run: python tutorials/08-scaling/check.py"
