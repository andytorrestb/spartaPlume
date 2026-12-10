#!/usr/bin/env bash
# Create the Python environment for this repository: ~/spartaPlume-venv,
# with this package installed in editable mode plus its test and plotting tools.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV="$HOME/spartaPlume-venv"
if [ ! -x "$VENV/bin/python" ]; then
    python3 -m venv "$VENV"
fi
"$VENV/bin/python" -m pip install --quiet --upgrade pip
cd "$ROOT"
"$VENV/bin/python" -m pip install --quiet -e ".[test,plot]"
echo "venv ready: $VENV  (activate it with: source sparta/env.sh)"
