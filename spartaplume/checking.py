"""The pass/fail table every tutorial's check.py prints."""
from __future__ import annotations

import dataclasses
import importlib.util
import os
import sys
from pathlib import Path
from types import ModuleType
from typing import Callable

import numpy as np
from scipy import stats as sps

from . import params
from .readers import IncompleteRun

TUTORIALS = Path(__file__).resolve().parents[1] / "tutorials"
FALSE_ALARM = 1e-3  # the chance that a correct run fails the max |z| row


@dataclasses.dataclass(frozen=True)
class Row:
    quantity: str
    sparta: float
    reference: float
    allowed: str
    ok: bool


class Report:
    """A check's results: one row per compared quantity, then free-text notes."""

    def __init__(self, title: str):
        self.title = title
        self.rows: list[Row] = []
        self.notes: list[str] = []

    def add(self, quantity: str, sparta: float, reference: float, allowed: str, ok: bool) -> None:
        self.rows.append(Row(quantity, float(sparta), float(reference), allowed, bool(ok)))

    def note(self, text: str) -> None:
        self.notes.append(text)

    @property
    def ok(self) -> bool:
        """True when there is at least one row and every row passed."""
        return bool(self.rows) and all(r.ok for r in self.rows)

    def render(self) -> str:
        head = ("quantity", "SPARTA", "reference", "allowed", "result")
        body = [(r.quantity, f"{r.sparta:.6g}", f"{r.reference:.6g}", r.allowed,
                 "PASS" if r.ok else "FAIL") for r in self.rows]
        widths = [max(len(row[j]) for row in [head, *body]) for j in range(len(head))]
        fmt = "  ".join(f"{{:<{w}}}" for w in widths)
        lines = [self.title, "=" * len(self.title), fmt.format(*head),
                 fmt.format(*("-" * w for w in widths))]
        lines += [fmt.format(*row) for row in body]
        if not self.rows:
            lines.append("(no rows: nothing was compared, so this check FAILS)")
        lines += [f"note: {n}" for n in self.notes]
        lines.append(f"overall: {'PASS' if self.ok else 'FAIL'}")
        return "\n".join(lines)


def provenance() -> str:
    """Which rarefiedPlume commit this check ran against, beside the one the tutorials were tested on."""
    tested = params.tested_commit()
    current = params.rarefiedplume_commit()
    if current is None:
        return f"rarefiedPlume commit unknown (not a git checkout?); tutorials tested against {tested[:7]}"
    line = f"rarefiedPlume {current[:7]}, tutorials tested against {tested[:7]}"
    if current != tested:
        line += ": differs, so a FAIL may come from a change in rarefiedPlume"
    return line


def main_for(check: Callable[[Path], Report], tutorial: str, argv: list[str] | None = None) -> int:
    """Run ``check`` on a tutorial's run directory and turn the result into an exit code.

    The run directory is ``argv[1]`` if given, else ``$RUNS_DIR/<tutorial>``.
    """
    argv = sys.argv if argv is None else argv
    if len(argv) > 1:
        run_dir = Path(argv[1])
    else:
        runs = os.environ.get("RUNS_DIR") or str(Path.home() / "spartaPlume-runs")
        run_dir = Path(runs) / tutorial
    try:
        report = check(run_dir)
    except (IncompleteRun, FileNotFoundError) as err:
        print(f"run incomplete: {err}", file=sys.stderr)
        return 1
    print(report.render())
    print(provenance())
    return 0 if report.ok else 1


def max_z_limit(n_cells: int, dof: int = 19) -> float:
    """The |z| that n_cells Student-t(dof) scores all stay below, but for FALSE_ALARM.

    With 20 batches each z is a Student t with 19 dof, whose tails are heavy: among
    2000 cells a |z| above 6 turns up in about 2 % of correct runs. So the limit grows
    with the number of cells (Bonferroni: each cell gets FALSE_ALARM / n_cells).
    """
    return float(sps.t(df=dof).isf(FALSE_ALARM / (2 * n_cells)))


def add_z_rows(report: Report, label: str, z: np.ndarray) -> None:
    """Pass if max |z| < max_z_limit(len(z)) and 0.8 <= rms z <= 1.3 (Student t, 19 dof: rms 1.06)."""
    if z.size == 0:  # nothing had enough samples to compare: that is a failure, not a pass
        report.add(f"{label}: cells compared", 0, 1, ">= 1", False)
        return
    rms, worst = float(np.sqrt(np.mean(z ** 2))), float(np.max(np.abs(z)))
    limit = max_z_limit(z.size)
    report.add(f"{label}: max |z|", worst, 0.0, f"< {limit:.2f} ({z.size} cells)", worst < limit)
    report.add(f"{label}: rms z", rms, 1.0, "0.8 to 1.3", 0.8 <= rms <= 1.3)


def add_z_row(report: Report, label: str, value: float, reference: float, se: float,
              n_rows: int) -> None:
    """One row: pass if |value - reference| / se < max_z_limit(n_rows).

    ``n_rows`` is the number of rows in the family this row belongs to, so that a
    correct run fails any of them with chance FALSE_ALARM in all.
    """
    limit = max_z_limit(n_rows)
    gap = abs(value - reference)
    # se = 0 (every batch identical, e.g. exactly zero) leaves no noise to excuse a gap.
    z = gap / se if se > 0 else (0.0 if gap == 0 else np.inf)
    report.add(label, value, reference, f"< {limit:.2f} SE", bool(z < limit))


def tutorial_module(name: str, filename: str = "check.py") -> ModuleType:
    """Load ``tutorials/<name>/<filename>`` by path (tutorial directories are not packages)."""
    path = TUTORIALS / name / filename
    if not path.is_file():
        raise FileNotFoundError(path)
    module_name = f"tutorial_{name.replace('-', '_')}_{Path(filename).stem}"
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    # Registered before running it: a dataclass in the file looks its module up here.
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module
