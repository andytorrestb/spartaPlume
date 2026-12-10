#!/usr/bin/env python3
"""Tutorial 04 check: a run survives a restart unchanged, and every tool reads the same numbers."""
import contextlib
import importlib.util
import io
import os
import sys
from pathlib import Path

import numpy as np

from spartaplume import checking, inputs, pizza, readers

HERE = Path(__file__).resolve().parent


def tutorial_03():
    """Tutorial 03's check, whose density comparison this check reuses."""
    spec = importlib.util.spec_from_file_location("tutorial_03_check", HERE.parent / "03-plume" / "check.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check(run_dir: Path) -> checking.Report:
    t03 = tutorial_03()
    var = inputs.read_variables(HERE / "in.fill")
    n0, S0 = float(var["n0"]), float(var["S0"])
    radius = 0.5 * float(inputs.read_variables(HERE / "in.sample")["D"])  # the sampling run's exit
    report = checking.Report("Tutorial 04: sampling after a restart; Pizza and ParaView")

    # 1. the restart carries every particle, and the timestep size
    [fill] = readers.read_log_stats(run_dir / "log.fill")
    [sample] = readers.read_log_stats(run_dir / "log.sample")
    report.add("Np: last of fill vs first after restart", sample["Np"][0], fill["Np"][-1], "exact",
               sample["Np"][0] == fill["Np"][-1])
    report.add("timestep after restart [s]", sample["Dt"][0], fill["Dt"][-1], "exact (not re-issued)",
               sample["Dt"][0] == fill["Dt"][-1])

    # 2. the restarted run's density against Cai, as in tutorial 03
    geometry, mean, se, count = t03.batch_density(run_dir)
    keep = t03.well_sampled(geometry, count)
    t03.add_z_rows(report, "density vs Cai",
                   (mean[keep] / n0 - t03.cai_density_ratio(geometry, keep, S0, radius)) / (se[keep] / n0))

    # 3. against tutorial 03's (unrestarted, independently seeded) run, cell by cell
    runs = Path(os.environ.get("RUNS_DIR") or Path.home() / "spartaPlume-runs")
    other_dir = runs / "03-plume"
    if not other_dir.is_dir():
        raise FileNotFoundError(f"run tutorial 03 first: no {other_dir}")
    other_geometry, other_mean, other_se, other_count = t03.batch_density(other_dir)
    if not np.array_equal(geometry["id"], other_geometry["id"]):
        raise ValueError("tutorials 03 and 04 must use the same grid")
    both = keep & t03.well_sampled(other_geometry, other_count)
    t03.add_z_rows(report, "density vs tutorial 03",
                   (mean[both] - other_mean[both]) / np.hypot(se[both], other_se[both]))
    report.note(f"{int(keep.sum())} cells compared with Cai, {int(both.sum())} with tutorial 03")

    # 4. Pizza reads the same numbers as spartaplume.readers
    last = readers.read_dump(str(run_dir / "dump.grid.*"))[-1]
    with contextlib.redirect_stdout(io.StringIO()):  # Pizza prints its progress
        d = pizza.load("dump").dump(str(run_dir / f"dump.grid.{last.step}"))
        d.tselect.all()
        theirs = np.asarray(d.vecs(d.time()[0], "f_avg[2]"))
    ours = last.columns["f_avg[2]"]
    report.add(f"Pizza f_avg[2] = readers (step {last.step})", float(np.max(np.abs(theirs - ours))), 0.0,
               "exact", theirs.shape == ours.shape and np.array_equal(theirs, ours))

    # 5. the ParaView files were written
    pvd, folder = run_dir / "plume_pv.pvd", run_dir / "plume_pv"
    pieces = sorted(folder.glob("*")) if folder.is_dir() else []
    written = pvd.is_file() and pvd.stat().st_size > 0 and pieces and all(p.stat().st_size > 0 for p in pieces)
    report.add("ParaView files plume_pv*", len(pieces), 1, "pvd and pieces non-empty", bool(written))
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "04-sampling-restart"))
