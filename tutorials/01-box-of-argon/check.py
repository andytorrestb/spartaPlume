#!/usr/bin/env python3
"""Tutorial 01 check: SPARTA creates the Maxwellian gas and the density in.box asks for."""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats as sps

from spartaplume import checking, inputs, params, readers

HERE = Path(__file__).resolve().parent
BOLTZMANN = 1.380649e-23  # J/K, the value SPARTA uses in SI units


def check(run_dir: Path) -> checking.Report:
    study = params.load_study()
    var = inputs.read_variables(HERE / "in.box")
    n0, T0, target = float(var["n0"]), float(var["T0"]), float(var["Np_target"])
    volume = 0.1 ** 3
    fnum = n0 * volume / target
    mass = study.gas.mass_kg

    [run] = readers.read_log_stats(run_dir / "log.sparta")
    particles = {s.step: s for s in readers.read_dump(str(run_dir / "dump.particle.*"))}
    cells = {s.step: s for s in readers.read_dump(str(run_dir / "dump.grid.*"))}
    report = checking.Report("Tutorial 01: a box of argon (Kn 0.1 exit density, 300 K, at rest)")

    # 1. particle count: SPARTA creates exactly (bigint)(n0 V / fnum) particles, not a
    #    random number, so the only slack is floating-point rounding before the truncation.
    expected = n0 * volume / fnum
    np0 = run["Np"][0]
    report.add("Np at step 0", np0, expected, "within 1 (rounding)", abs(np0 - expected) <= 1.0)

    # 2. speeds: a Maxwell distribution with scale sqrt(kT/m)
    v = particles[0].columns
    speed = np.sqrt(v["vx"] ** 2 + v["vy"] ** 2 + v["vz"] ** 2)
    scale = math.sqrt(BOLTZMANN * T0 / mass)
    ks = sps.kstest(speed, sps.maxwell(scale=scale).cdf)
    report.add("speed KS p-value", ks.pvalue, 1e-3, "p >= 1e-3", ks.pvalue >= 1e-3)
    report.note(f"mean speed {speed.mean():.2f} m/s vs Maxwell {sps.maxwell(scale=scale).mean():.2f} m/s")

    # 3. temperature: T0 within the sampling noise of Np particles
    temp = float(np.mean(run["c_temp"]))
    band = 4 * T0 * math.sqrt(2.0 / (3.0 * np0))
    report.add("mean c_temp [K]", temp, T0, f"within {band:.2f} K", abs(temp - T0) <= band)

    # 4. density bookkeeping: the cell-mean of the averaged nrho is Np fnum / V
    nrho = cells[1000].columns["f_avg[2]"]
    total = np0 * fnum / volume
    rel = abs(nrho.mean() - total) / total
    report.add("cell-mean nrho [1/m^3]", nrho.mean(), total, "rel 1e-9", rel <= 1e-9)
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "01-box-of-argon"))
