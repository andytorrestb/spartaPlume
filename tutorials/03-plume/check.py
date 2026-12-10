#!/usr/bin/env python3
"""Tutorial 03 check: the plume SPARTA emits is Cai's collisionless plume."""
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats as sps

from spartaplume import cai, checking, inputs, params, readers, stats

HERE = Path(__file__).resolve().parent
FNUM, DT, FILL = 2.3e9, 1.0e-5, 500
OUTFLOW = ("c_bnd[1][1]", "c_bnd[2][1]", "c_bnd[4][1]", "c_bnd[6][1]")  # xlo, xhi, yhi, zhi


def snapshots_by_id(run_dir: Path) -> tuple[dict, list]:
    """Cell geometry, and each batch's columns, all ordered by cell id."""
    snaps = readers.read_dump(str(run_dir / "dump.grid.*"))
    if len(snaps) != 20:
        raise readers.IncompleteRun(f"expected 20 batch snapshots in {run_dir}, found {len(snaps)}")
    ordered = []
    for snap in snaps:
        order = np.argsort(snap.columns["id"])
        ordered.append({k: v[order] for k, v in snap.columns.items()})
    return ordered[0], ordered


def batch_density(run_dir: Path):
    """Cell geometry, then the batch mean and standard error of nrho, and the mean count."""
    geometry, batches = snapshots_by_id(run_dir)
    nrho = np.stack([b["f_avg[2]"] for b in batches])
    count = np.stack([b["f_avg[1]"] for b in batches])
    mean, se = stats.batch_mean(nrho, 20)
    return geometry, mean, se, count.mean(axis=0)


def well_sampled(geometry: dict, mean_count: np.ndarray) -> np.ndarray:
    """The cells compared: at least 0.25 m from the exit, averaging 10 or more particles."""
    return (geometry["xlo"] >= 0.25) & (mean_count >= 10.0)


def cai_density_ratio(geometry: dict, keep: np.ndarray, S0: float, exit_radius: float) -> np.ndarray:
    lo = np.column_stack([geometry[k][keep] for k in ("xlo", "ylo", "zlo")])
    hi = np.column_stack([geometry[k][keep] for k in ("xhi", "yhi", "zhi")])
    return cai.cell_average_density_ratio(lo, hi, exit_radius, S0)


FALSE_ALARM = 1e-3  # the chance that a correct run fails the max |z| row


def max_z_limit(n_cells: int, dof: int = 19) -> float:
    """The |z| that n_cells Student-t(dof) scores all stay below, but for FALSE_ALARM.

    With 20 batches each z is a Student t with 19 dof, whose tails are heavy: among
    2000 cells a |z| above 6 turns up in about 2 % of correct runs. So the limit grows
    with the number of cells (Bonferroni: each cell gets FALSE_ALARM / n_cells).
    """
    return float(sps.t(df=dof).isf(FALSE_ALARM / (2 * n_cells)))


def add_z_rows(report: checking.Report, label: str, z: np.ndarray) -> None:
    """Pass if max |z| < max_z_limit(len(z)) and 0.8 <= rms z <= 1.3 (Student t, 19 dof: rms 1.06)."""
    rms, worst = float(np.sqrt(np.mean(z ** 2))), float(np.max(np.abs(z)))
    limit = max_z_limit(z.size)
    report.add(f"{label}: max |z|", worst, 0.0, f"< {limit:.2f} ({z.size} cells)", worst < limit)
    report.add(f"{label}: rms z", rms, 1.0, "0.8 to 1.3", 0.8 <= rms <= 1.3)


def check(run_dir: Path) -> checking.Report:
    study = params.load_study()
    var = inputs.read_variables(HERE / "in.plume")
    n0, T0, S0 = float(var["n0"]), float(var["T0"]), float(var["S0"])
    radius = 0.5 * float(var["D"])  # the input's exit region is built from D the same way
    blocks = readers.read_log_stats(run_dir / "log.sparta")
    if len(blocks) != 2:
        raise readers.IncompleteRun(f"expected a fill and a sampling run in the log, found {len(blocks)}")
    sample = blocks[1]
    report = checking.Report("Tutorial 03: the collisionless plume (Kn 100) against Cai")

    # 1. insertion rate: particles added per step vs the drifting Maxwellian's flux
    added = sample["f_in[1]"][1:]          # row 1 is the run's setup row
    area = math.pi * radius ** 2 / 4.0  # the quarter disk
    expected = cai.inflow_rate(n0, T0, S0, study.gas.mass_kg, area) * DT / FNUM
    band = 4.0 * math.sqrt(expected / added.size)
    report.add("particles added per step", added.mean(), expected, f"within {band:.2f} (Poisson)",
               abs(added.mean() - expected) <= band)

    # 2. exact bookkeeping: what came in minus what went out is what changed
    out = sum(sample[c][1:] for c in OUTFLOW)
    change = sample["Np"][-1] - sample["Np"][0]
    balance = float(np.sum(added - out))
    report.add("Np change vs in - out (sampling)", change, balance, "exact", change == balance)

    # 3. steady state: Np does not drift during sampling
    np_series = sample["Np"][1:]
    half = np_series.size // 2
    (m1, s1), (m2, s2) = stats.batch_mean(np_series[:half], 10), stats.batch_mean(np_series[half:], 10)
    allowed = 4.0 * math.hypot(s1, s2)
    report.add("Np, 2nd half - 1st half", m2 - m1, 0.0, f"within {allowed:.0f}", abs(m2 - m1) <= allowed)

    # 4. density in every well-sampled cell against Cai's cell-averaged density
    geometry, mean, se, mean_count = batch_density(run_dir)
    keep = well_sampled(geometry, mean_count)
    started = time.perf_counter()
    z = (mean[keep] / n0 - cai_density_ratio(geometry, keep, S0, radius)) / (se[keep] / n0)
    add_z_rows(report, "density vs Cai", z)
    report.note(f"{int(keep.sum())} cells compared (xlo >= 0.25 m, mean count >= 10); "
                f"with 20 batches z is a Student t with 19 dof, rms 1.06 expected; "
                f"Cai averages took {time.perf_counter() - started:.1f} s")
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "03-plume"))
