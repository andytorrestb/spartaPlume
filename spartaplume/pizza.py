"""Load SPARTA's Pizza.py post-processing modules (``tools/pizza``) into this Python.

Pizza.py ships with SPARTA. Its modules are plain files, not a package, and
``dump.py`` predates current Python and numpy in two places: it calls ``np.float``
(removed in numpy 1.24) and sorts with a Python 2 comparison function. ``load``
fixes both as it imports, without touching SPARTA's files.
``load("dump").dump`` gives Pizza's dump class.
"""
from __future__ import annotations

import os
import sys
import types
import warnings
from pathlib import Path

import numpy as np

#: Python 2 idioms in Pizza modules, replaced in the source text at import.
#: Each must occur exactly once, so a changed upstream file fails loudly.
PY3_FIXES = {
    "dump": [("self.snaps.sort(self.compare_time)",
              "self.snaps.sort(key=__import__('functools').cmp_to_key(self.compare_time))")],
}


def tools_dir() -> Path:
    """``$SPARTA_TOOLS``, else the built tree, else the source beside this repository."""
    override = os.environ.get("SPARTA_TOOLS")
    if override:
        return Path(override)
    built = Path.home() / "spartaPlume-build" / "sparta-24Sep2025" / "tools"
    if built.is_dir():
        return built
    return Path(__file__).resolve().parents[2] / "sparta-24Sep2025" / "tools"


def load(name: str) -> types.ModuleType:
    """Import ``tools/pizza/<name>.py`` and return the module."""
    pizza_dir = tools_dir() / "pizza"
    path = pizza_dir / f"{name}.py"
    if not path.is_file():
        raise FileNotFoundError(f"no Pizza module {name!r} in {pizza_dir}: "
                                "run sparta/build.sh, or set SPARTA_TOOLS")
    if not hasattr(np, "float"):
        np.float = float  # Pizza's dump.py predates numpy 1.24
    if str(pizza_dir) not in sys.path:
        sys.path.append(str(pizza_dir))  # appended, so Pizza's cfg/dump never shadow other modules
    source = path.read_text()
    for old, new in PY3_FIXES.get(name, []):
        if source.count(old) != 1:
            raise RuntimeError(f"{path} changed: expected {old!r} exactly once; update PY3_FIXES")
        source = source.replace(old, new)
    module = types.ModuleType(f"pizza_{name}")
    module.__file__ = str(path)
    with warnings.catch_warnings():
        # Pizza's strings hold regex escapes like "\$" that current Python flags as
        # SyntaxWarning; Python keeps the backslash, so they work as written.
        warnings.simplefilter("ignore", SyntaxWarning)
        code = compile(source, str(path), "exec")
    exec(code, module.__dict__)
    return module
