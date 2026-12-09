#!/usr/bin/env python3
"""Tutorial 00 check: our build reproduces SPARTA's reference logs for examples/free."""
import os
import re
import sys
from pathlib import Path

import numpy as np

from spartaplume import checking, readers

#: our log -> SPARTA's shipped reference log, both for examples/free
RUNS = {"log.np1": "log.11Sep23.mpi_1.free", "log.np4": "log.11Sep23.mpi_4.free"}


def reference_dir() -> Path:
    default = Path.home() / "spartaPlume-build" / "sparta-24Sep2025"
    return Path(os.environ.get("SPARTA_SRC") or default) / "examples" / "free"


def moves_per_cpu_second(log: Path) -> float:
    found = re.search(r"Particle-moves/CPUsec/proc:\s*(\S+)", log.read_text())
    return float(found.group(1)) if found else float("nan")


def check(run_dir: Path) -> checking.Report:
    report = checking.Report("Tutorial 00: build and run (examples/free vs SPARTA's reference logs)")
    for ours_name, ref_name in RUNS.items():
        ours_log, ref_log = run_dir / ours_name, reference_dir() / ref_name
        [ours] = readers.read_log_stats(ours_log)
        [ref] = readers.read_log_stats(ref_log)
        tag = ours_name.removeprefix("log.")
        same_rows = ours["Step"].shape == ref["Step"].shape
        for column in ("Step", "Np"):
            report.add(f"{column} ({tag})", ours[column][-1], ref[column][-1], "every row equal",
                       same_rows and np.array_equal(ours[column], ref[column]))
        report.add(f"c_temp ({tag})", ours["c_temp"][-1], ref["c_temp"][-1], "every row, rel 1e-6",
                   same_rows and np.allclose(ours["c_temp"], ref["c_temp"], rtol=1e-6, atol=0.0))
        report.note(f"{tag}: {moves_per_cpu_second(ours_log):.3g} particle-moves/CPU-s/proc here, "
                    f"{moves_per_cpu_second(ref_log):.3g} on SPARTA's reference machine (not tested)")
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "00-build-and-run"))
