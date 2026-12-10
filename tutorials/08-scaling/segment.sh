#!/usr/bin/env bash
# Tutorial 08: run one segment of a pilot in CASE_DIR, a folder run.sh prepared.
#     bash segment.sh CASE_DIR [ARG...]
# A pilot runs as a sequence of segments, one per job. The first starts fresh; each later
# one resumes from the newest restart.* file. Every ARG goes on to SPARTA after run.args
# (-var NAME VALUE ...), so a job can add its own, e.g. -var stop_s <seconds it may run>.
# Exit codes:
#     0  the pilot has finished (the input wrote "finished"), in this segment or before it
#     3  it halted with progress: the newest restart is later than before; run it again
#     1  anything else: the segment made no progress, or the case cannot start
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_lib.sh"
require_spa
RUN="$(cd "${1:?usage: segment.sh CASE_DIR [ARG...]}" && pwd)"
shift

shopt -s nullglob
inputs=("$RUN"/in.*)
logs=("$RUN"/log.seg*)
shopt -u nullglob
if [ "${#inputs[@]}" -ne 1 ]; then
    echo "$RUN must hold exactly one in.* file (run.sh prepares it)" >&2
    exit 1
fi
input="$(basename "${inputs[0]}")"
if [ -e "$RUN/finished" ]; then
    # A job queued past the end: resuming would redo batches, and could rewrite the
    # final grid from fresh, empty averages.
    echo "$RUN: already $(cat "$RUN/finished"); nothing to run"
    exit 0
fi

# newest_restart: the largest step among the restart.<step> files, or -1 if none.
newest_restart() {
    local f step best=-1
    for f in "$RUN"/restart.*; do
        step="${f##*/restart.}"
        if [[ $step =~ ^[0-9]+$ ]] && (( step > best )); then best=$step; fi
    done
    echo "$best"
}

before=$(newest_restart)
if [ "$before" -lt 0 ] && [ -e "$RUN/log.seg01" ]; then
    echo "the first segment failed before any restart: prepare the case again (see $RUN/log.seg01)" >&2
    exit 1
fi
resume=0
if [ "$before" -ge 0 ]; then resume=1; fi
log=$(printf 'log.seg%02d' $(( ${#logs[@]} + 1 )))

status=0
# run.args is split into words on purpose: it holds -var NAME VALUE triples.
# shellcheck disable=SC2046
run_sparta "$input" "$log" $(cat "$RUN/run.args") -var resume "$resume" "$@" || status=$?

if [ -e "$RUN/finished" ]; then
    echo "$RUN: $(cat "$RUN/finished")"
    exit 0
fi
after=$(newest_restart)
if [ "$after" -gt "$before" ]; then
    echo "$RUN: halted with a restart at step $after: run segment.sh on it again to continue"
    exit 3
fi
echo "$RUN: the segment made no progress (SPARTA exit $status): see $RUN/$log" >&2
exit 1
