# Source this file (do not run it): source sparta/env.sh
# Sets the paths every script and tutorial uses. A variable you have already
# set keeps its value, so you can point any of them elsewhere first.

SPARTAPLUME_ROOT="${SPARTAPLUME_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
SPARTA_VERSION="${SPARTA_VERSION:-24Sep2025}"
SPARTA_BUILD="${SPARTA_BUILD:-$HOME/spartaPlume-build}"
SPARTA_SRC="${SPARTA_SRC:-$SPARTA_BUILD/sparta-$SPARTA_VERSION}"
SPA="${SPA:-$SPARTA_BUILD/bin/spa}"
SPARTA_TOOLS="${SPARTA_TOOLS:-$SPARTA_SRC/tools}"
RUNS_DIR="${RUNS_DIR:-$HOME/spartaPlume-runs}"
export SPARTAPLUME_ROOT SPARTA_VERSION SPARTA_BUILD SPARTA_SRC SPA SPARTA_TOOLS RUNS_DIR

if [ -f "$HOME/spartaPlume-venv/bin/activate" ]; then
    # shellcheck disable=SC1091
    . "$HOME/spartaPlume-venv/bin/activate"
fi
