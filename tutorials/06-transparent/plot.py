#!/usr/bin/env python3
"""Tutorial 06 figure: the plume's angular mass flux on the three hemispheres.

angular.png   dm/dOmega against theta for R = 1, 2 and 4 m (SPARTA against Cai), and
              beneath each, the cumulative fraction of the flow with theta50 and theta90
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from spartaplume import checking, figures

HERE = Path(__file__).resolve().parent
UG = 1e9   # kg -> micrograms


def angular(r, out: Path) -> Path:
    radii = r.case.sphere_radii_m
    fig, axs = plt.subplots(2, len(radii), figsize=(13.0, 7.6), sharex=True,
                            gridspec_kw={"height_ratios": [1.6, 1.0], "hspace": 0.28, "wspace": 0.22})
    mid = 0.5 * (r.edges[:-1] + r.edges[1:])
    letters = iter("abcdef")
    for col, R in enumerate(radii):
        top, bottom = axs[0, col], axs[1, col]
        top.stairs(UG * r.cai[R], r.edges, color=figures.THEORY, linewidth=2.0, zorder=2)
        shown = r.crossings[R] > 0
        for compared, face in ((True, figures.SPARTA), (False, "white")):
            m = shown & (r.keep[R] == compared)
            top.errorbar(mid[m], UG * r.mean[R][m], yerr=2 * UG * r.se[R][m], fmt="o", color=figures.SPARTA,
                         markerfacecolor=face, markeredgecolor=figures.SPARTA, markersize=3.6,
                         markeredgewidth=1.0, elinewidth=1.0, zorder=3)
        top.set_yscale("log")
        top.set_ylim(UG * r.cai[R][r.cai[R] > 0].min() / 3, UG * r.cai[R].max() * 2)
        if col == 0:
            top.set_ylabel("dṁ/dΩ [µg/(s sr)], whole plume")
        k = r.keep[R]
        z = (r.mean[R][k] - r.cai[R][k]) / r.se[R][k]
        figures.title(top, f"({next(letters)}) R = {R:g} m",
                      f"{int(k.sum())} bins compared · rms z {np.sqrt(np.mean(z ** 2)):.2f}")

        ours = np.concatenate([[0.0], np.cumsum(r.mean[R] * r.omega)])
        theirs = np.concatenate([[0.0], np.cumsum(r.cai[R] * r.omega)])
        bottom.plot(r.edges, theirs / theirs[-1], color=figures.THEORY, zorder=2)
        bottom.plot(r.edges, ours / ours[-1], color=figures.SPARTA, linewidth=1.4, linestyle=(0, (4, 2)),
                    zorder=3)
        for level, y in ((0.5, 0.5), (0.9, 0.9)):
            m, s, ref = r.theta[(R, level)]
            bottom.axhline(y, color=figures.AXIS, linewidth=0.8, zorder=1)
            bottom.plot([m, m], [0, y], color=figures.SPARTA, linewidth=1.0, zorder=3)
            bottom.annotate(f"θ{round(100 * level)} {m:.2f}° ± {2 * s:.2f}\nCai {ref:.2f}°",
                            xy=(m, y), xytext=(m + 4, y - (0.33 if level == 0.5 else 0.3)),
                            fontsize=8, color=figures.INK)
        bottom.set_ylim(0, 1.02)
        bottom.set_xlim(0, r.case.theta_max_deg)
        bottom.set_xlabel("θ from the plume axis [deg]")
        if col == 0:
            bottom.set_ylabel("fraction of the flow\ninside θ")
        figures.title(bottom, f"({next(letters)}) cumulative, R = {R:g} m")
    handles = [Line2D([], [], color=figures.THEORY, label="Cai (2012), averaged over each 1° bin"),
               Line2D([], [], color=figures.SPARTA, marker="o", linestyle="", markersize=4.5,
                      label="SPARTA, compared (≥ 100 crossings per batch), 2-SE bars"),
               Line2D([], [], color=figures.SPARTA, marker="o", markerfacecolor="white", linestyle="",
                      markersize=4.5, label="SPARTA, too few crossings to compare"),
               Line2D([], [], color=figures.SPARTA, linewidth=1.4, linestyle=(0, (4, 2)),
                      label="SPARTA, cumulative")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.07, 0.985), ncol=4, fontsize=8.5)
    fig.suptitle("The transparent hemispheres see Cai's angular spread at every radius", x=0.07, y=1.035,
                 ha="left", fontsize=11, fontweight="bold", color=figures.INK)
    path = out / "angular.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def make(run_dir: Path, out: Path) -> list[Path]:
    r = checking.tutorial_module("06-transparent").analyse_free(run_dir, HERE / "in.free")
    return [angular(r, out)]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "06-transparent"))
