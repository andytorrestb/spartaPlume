# Shared helpers for every tutorials/NN-*/run.sh. Source it; do not run it.
source "$(dirname "${BASH_SOURCE[0]}")/../sparta/env.sh"

# Stop with exit code 2 when SPARTA has not been built.
require_spa() {
    if [ ! -x "$SPA" ]; then
        echo "SPARTA not found at $SPA: run sparta/build.sh first" >&2
        exit 2
    fi
}

# RUN=$RUNS_DIR/NAME, emptied, so no output of an earlier run can be mistaken for this one's.
prepare_run_dir() {
    local name="${1:?prepare_run_dir needs a name}"
    : "${RUNS_DIR:?RUNS_DIR is not set}"
    RUN="$RUNS_DIR/$name"
    rm -rf "$RUN"
    mkdir -p "$RUN"
}

# run_sparta INPUT [LOG]: run SPARTA on NP ranks (default 4) inside $RUN.
run_sparta() {
    local input="${1:?run_sparta needs an input file}" log="${2:-log.sparta}"
    (cd "$RUN" && mpirun -np "${NP:-4}" "$SPA" -in "$input" -log "$log")
}
