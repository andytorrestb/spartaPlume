#!/usr/bin/env python3
"""Tutorial 02 check: SPARTA's collision rate, mean free path and collision time match
VHS theory (and plumetools) at the Kn = 0.01 exit state."""
import math
import sys
from pathlib import Path

import numpy as np

from spartaplume import checking, inputs, params, readers, stats

HERE = Path(__file__).resolve().parent
STEP = 2000


def check(run_dir: Path) -> checking.Report:
    study = params.load_study()
    var = inputs.read_variables(HERE / "in.collide")
    n0, T0, target = float(var["n0"]), float(var["T0"]), float(var["Np_target"])
    volume, dt = 0.01 ** 3, 1.0e-6
    fnum = n0 * volume / target

    [run] = readers.read_log_stats(run_dir / "log.sparta")
    [cells] = [s for s in readers.read_dump(str(run_dir / "dump.grid.*")) if s.step == STEP]
    report = checking.Report("Tutorial 02: collisions (Kn 0.01 exit state, VHS argon)")

    # The gas's actual state. Energy is conserved, so it keeps the temperature it was
    # created with, which differs from T0 by sampling noise (tutorial 01).
    n_gas = run["Np"][0] * fnum / volume
    T_gas = float(np.mean(run["c_temp"]))

    # 1. collision rate per unit volume (step 0 is the pre-run row: no collisions yet)
    ncoll = run["Ncoll"][run["Step"] > 0]
    mean, se = stats.batch_mean(ncoll, 20)
    to_rate = fnum / (volume * dt)
    rate_theory = n_gas / (2.0 * study.collision_time(n_gas, T_gas))
    report.add("collision rate [1/m^3/s]", mean * to_rate, rate_theory, f"within 4 SE ({4 * se * to_rate:.3g})",
               abs(mean * to_rate - rate_theory) <= 4 * se * to_rate)
    report.note(f"nominal rate at n0, T0: {n0 / (2.0 * study.collision_time(n0, T0)):.7g} /m^3/s")

    # 2. temperature: right on creation, and no heating or cooling afterwards
    band = 4 * T0 * math.sqrt(2.0 / (3.0 * run["Np"][0]))
    report.add("mean c_temp [K]", T_gas, T0, f"within {band:.2f} K (creation noise)", abs(T_gas - T0) <= band)
    half = len(run["c_temp"]) // 2
    (m1, s1), (m2, s2) = (stats.batch_mean(run["c_temp"][:half], 10), stats.batch_mean(run["c_temp"][half:], 10))
    drift_allowed = max(4 * math.hypot(s1, s2), 1e-6 * T0)  # floor: the log prints 8 digits
    report.add("c_temp drift, 2nd - 1st half [K]", m2 - m1, 0.0, f"within {drift_allowed:.2g} K",
               abs(m2 - m1) <= drift_allowed)

    # 3. SPARTA's per-cell lambda and tau use the same formulas as plumetools
    n_cell, T_cell = cells.columns["f_avg[1]"], cells.columns["f_avg[2]"]
    lam, tau = cells.columns["c_lam[1]"], cells.columns["c_lam[2]"]
    lam_ref = np.array([study.mean_free_path(n, T) for n, T in zip(n_cell, T_cell)])
    tau_ref = np.array([study.collision_time(n, T) for n, T in zip(n_cell, T_cell)])
    for name, ours, ref in (("lambda", lam, lam_ref), ("tau", tau, tau_ref)):
        worst = float(np.max(np.abs(ours - ref) / ref))
        report.add(f"max rel diff {name}, every cell", worst, 0.0, "<= 1e-6", worst <= 1e-6)

    # 4. the cell-mean lambda against the gas's lambda
    lam_mean, lam_se = float(lam.mean()), float(lam.std(ddof=1) / math.sqrt(lam.size))
    lam_theory = study.mean_free_path(n_gas, T_gas)
    report.add("cell-mean lambda [m]", lam_mean, lam_theory, f"within 4 SE ({4 * lam_se:.2g})",
               abs(lam_mean - lam_theory) <= 4 * lam_se)
    report.note(f"nominal lambda at n0, T0: {study.mean_free_path(n0, T0):.6g} m; "
                f"gas state used: n = {n_gas:.6g} /m^3, T = {T_gas:.6g} K")
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "02-collisions"))
