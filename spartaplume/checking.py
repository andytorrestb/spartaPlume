"""The pass/fail table every tutorial's check.py prints."""
from __future__ import annotations

import dataclasses
import os
import sys
from pathlib import Path
from typing import Callable

from . import params
from .readers import IncompleteRun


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
