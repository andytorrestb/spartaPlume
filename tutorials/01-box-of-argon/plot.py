#!/usr/bin/env python3
"""Tutorial 01 figure: the speeds SPARTA created, against the Maxwell distribution."""
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats as sps

from spartaplume import figures, inputs, params, readers

HERE = Path(__file__).resolve().parent
BOLTZMANN = 1.380649e-23


def make(run_dir: Path, out: Path) -> list[Path]:
    T0 = float(inputs.read_variables(HERE / "in.box")["T0"])
    mass = params.load_study().gas.mass_kg
    [snap] = [s for s in readers.read_dump(str(run_dir / "dump.particle.*")) if s.step == 0]
    v = snap.columns
    speed = np.sqrt(v["vx"] ** 2 + v["vy"] ** 2 + v["vz"] ** 2)
    maxwell = sps.maxwell(scale=math.sqrt(BOLTZMANN * T0 / mass))
    ks = sps.kstest(speed, maxwell.cdf)

    edges = np.linspace(0.0, 1400.0, 57)
    counts, _ = np.histogram(speed, bins=edges)
    expected = speed.size * np.diff(maxwell.cdf(edges))
    width = np.diff(edges)
    centres = edges[:-1] + width / 2

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(7.2, 5.6), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1.3], "hspace": 0.12})
    top.bar(centres, counts / (speed.size * width), width=width, color=figures.SPARTA,
            edgecolor="white", linewidth=1.0, label=f"SPARTA, {speed.size:,} particles at step 0")
    fine = np.linspace(0.0, 1400.0, 400)
    top.plot(fine, maxwell.pdf(fine), color=figures.THEORY, label=f"Maxwell distribution, argon at {T0:g} K")
    top.set_ylabel("probability density [s/m]")
    top.legend(loc="upper right")
    figures.title(top, "Created speeds follow the Maxwell distribution",
                  f"Tutorial 01 · Kolmogorov–Smirnov p = {ks.pvalue:.2f} (a mismatch would give p < 0.001)")

    z = (counts - expected) / np.sqrt(expected)
    bottom.axhspan(-2, 2, color=figures.NEUTRAL, zorder=0)
    bottom.axhline(0, color=figures.AXIS, linewidth=0.8)
    bottom.plot(centres, z, "o", color=figures.SPARTA, markeredgecolor="white", markeredgewidth=1.0, markersize=5)
    bottom.set_ylabel("(SPARTA − Maxwell) / √N")
    bottom.set_xlabel("molecular speed [m/s]")
    bottom.set_ylim(-4.5, 4.5)
    bottom.set_yticks([-4, -2, 0, 2, 4])
    bottom.text(10, -4.3, "gray band ±2σ: about 95 % of bins expected inside", ha="left", va="bottom",
                fontsize=8, color=figures.INK_2)

    path = out / "speeds.png"
    fig.savefig(path)
    plt.close(fig)
    return [path]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "01-box-of-argon"))
