"""The pass/fail table every tutorial's check.py prints."""
from __future__ import annotations

import dataclasses
import functools
import importlib.util
import math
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

    def demote(self, prefix: str, reason: str) -> int:
        """Move every row whose quantity starts with ``prefix`` into a note, unjudged.

        For a run that cannot meet a row by design (the laptop smoke's coarse grid):
        its value is still shown, with ``reason``. Returns how many rows moved.
        """
        moved = [r for r in self.rows if r.quantity.startswith(prefix)]
        self.rows = [r for r in self.rows if not r.quantity.startswith(prefix)]
        for r in moved:
            self.note(f"{r.quantity}: {r.sparta:.6g} (reference {r.reference:.6g}, allowed {r.allowed}); "
                      f"not judged: {reason}")
        return len(moved)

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


#: the rms z band every family of at least this many cells uses (see rms_z_band)
RMS_BAND = (0.8, 1.3)
RMS_BAND_FIXED_FROM = 200


@functools.lru_cache(maxsize=None)
def rms_z_band(n_cells: int, dof: int = 19) -> tuple[float, float]:
    """The range rms z stays inside, but for FALSE_ALARM, widened from RMS_BAND as needed.

    The rms of n Student-t(dof) scores is centred near sqrt(dof/(dof-2)) = 1.06 and
    narrows as n grows. From 200 cells RMS_BAND already holds it but for less than
    FALSE_ALARM; for fewer cells the band is widened to the FALSE_ALARM/2 quantiles on
    each side, found by drawing 200000 families (seeded, so every check agrees).
    """
    if n_cells >= RMS_BAND_FIXED_FROM:
        return RMS_BAND
    rng = np.random.default_rng(20261210)
    draws, chunk, rms = 200_000, max(1, 4_000_000 // n_cells), []
    for start in range(0, draws, chunk):
        z = rng.standard_t(dof, size=(min(chunk, draws - start), n_cells))
        rms.append(np.sqrt(np.mean(z * z, axis=1)))
    lo, hi = np.quantile(np.concatenate(rms), [FALSE_ALARM / 2, 1 - FALSE_ALARM / 2])
    # rounded outwards, so the shown band is never narrower than the quantiles
    return min(RMS_BAND[0], math.floor(100 * lo) / 100), max(RMS_BAND[1], math.ceil(100 * hi) / 100)


def add_z_rows(report: Report, label: str, z: np.ndarray) -> None:
    """Pass if max |z| < max_z_limit(len(z)) and rms z is inside rms_z_band(len(z))."""
    if z.size == 0:  # nothing had enough samples to compare: that is a failure, not a pass
        report.add(f"{label}: cells compared", 0, 1, ">= 1", False)
        return
    rms, worst = float(np.sqrt(np.mean(z ** 2))), float(np.max(np.abs(z)))
    limit = max_z_limit(z.size)
    report.add(f"{label}: max |z|", worst, 0.0, f"< {limit:.2f} ({z.size} cells)", worst < limit)
    lo, hi = rms_z_band(z.size)
    report.add(f"{label}: rms z", rms, 1.0, f"{lo:g} to {hi:g}", lo <= rms <= hi)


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
