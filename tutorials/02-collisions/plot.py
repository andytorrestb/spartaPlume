#!/usr/bin/env python3
"""Tutorial 02 figure: SPARTA's collision rate and mean free path against VHS theory."""
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from spartaplume import figures, inputs, params, readers, stats

HERE = Path(__file__).resolve().parent
STEP = 2000
VOLUME, DT = 0.01 ** 3, 1.0e-6
LIGHT_BLUE = figures.BLUE_RAMP[2]


def make(run_dir: Path, out: Path) -> list[Path]:
    study = params.load_study()
    var = inputs.read_variables(HERE / "in.collide")
    n0, target = float(var["n0"]), float(var["Np_target"])
    fnum = n0 * VOLUME / target
    [run] = readers.read_log_stats(run_dir / "log.sparta")
    [cells] = [s for s in readers.read_dump(str(run_dir / "dump.grid.*")) if s.step == STEP]

    # Theory at the gas's actual state (tutorial 02's README explains why not n0, T0).
    n_gas = run["Np"][0] * fnum / VOLUME
    T_gas = float(np.mean(run["c_temp"]))
    per_step_theory = n_gas / (2.0 * study.collision_time(n_gas, T_gas)) * VOLUME * DT / fnum

    steps = run["Step"][run["Step"] > 0]
    ratio = run["Ncoll"][run["Step"] > 0] / per_step_theory
    nbatch = 20
    size = ratio.size // nbatch
    batch = ratio[: nbatch * size].reshape(nbatch, size)
    batch_mean = batch.mean(axis=1)
    batch_centre = steps[: nbatch * size].reshape(nbatch, size).mean(axis=1)
    mean, se = stats.batch_mean(ratio, nbatch)

    lam = cells.columns["c_lam[1]"]
    lam_theory = study.mean_free_path(n_gas, T_gas)
    lam_ref = np.array([study.mean_free_path(n, T) for n, T in
                        zip(cells.columns["f_avg[1]"], cells.columns["f_avg[2]"])])
    formula_diff = float(np.max(np.abs(lam - lam_ref) / lam_ref))
    lam_ratio = lam / lam_theory
    lam_se = float(lam_ratio.std(ddof=1) / math.sqrt(lam_ratio.size))

    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 7.4), gridspec_kw={"hspace": 0.62})

    # (a) collision rate, step by step
    a.plot(steps, ratio, color=LIGHT_BLUE, linewidth=0.6, label="SPARTA, each step")
    a.errorbar(batch_centre, batch_mean, yerr=2 * se, fmt="o", color=figures.SPARTA,
               markeredgecolor="white", markeredgewidth=1.0, elinewidth=1.2,
               label=f"SPARTA, mean of each {size} steps (±2 SE)")
    a.axhline(1.0, color=figures.THEORY, label="VHS theory, n / (2τ)")
    a.set_ylim(0.952, 1.062)
    a.set_xlim(0, steps[-1])
    a.set_xlabel("timestep")
    a.set_ylabel("collisions per step / theory")
    a.legend(loc="upper left", ncols=3, fontsize=8, handlelength=1.6, columnspacing=1.2)
    a.annotate(f"step 1: {ratio[0]:.2f} (off scale). NTC starts from an estimate\n"
               "of the largest collision rate and corrects it after one step.",
               xy=(steps[0], 0.952), xytext=(60, 0.958), fontsize=8, color=figures.INK_2, va="bottom",
               arrowprops={"arrowstyle": "-|>", "color": figures.INK_2, "linewidth": 0.8,
                           "shrinkA": 0, "shrinkB": 0})
    figures.title(a, "(a) The collision rate matches VHS theory",
                  f"Tutorial 02 · mean over {ratio.size} steps = {mean:.4f} ± {se:.4f} (1 SE) of theory\n"
                  f"energy is conserved: the temperature stays at {T_gas:.5f} K for every step")

    # (b) mean free path, cell by cell
    edges = np.linspace(0.965, 1.035, 36)
    counts, _, _ = b.hist(lam_ratio, bins=edges, color=figures.SPARTA, edgecolor="white", linewidth=1.0,
                          label=f"SPARTA, {lam_ratio.size:,} cells (averaged over {STEP} steps)")
    b.set_ylim(0, 1.32 * counts.max())  # headroom: the legend sits above the bars
    b.axvline(1.0, color=figures.THEORY, label="VHS theory at the gas's n and T")
    b.set_xlabel("cell mean free path / theory")
    b.set_ylabel("number of cells")
    b.legend(loc="upper left", fontsize=8)
    figures.title(b, "(b) Every cell's mean free path sits on theory",
                  f"cell mean = {lam_ratio.mean():.5f} ± {lam_se:.5f} (1 SE); the spread is sampling noise\n"
                  f"SPARTA's per-cell λ equals the plumetools formula to {formula_diff:.0e}")

    path = out / "collisions.png"
    fig.savefig(path)
    plt.close(fig)
    return [path]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "02-collisions"))
