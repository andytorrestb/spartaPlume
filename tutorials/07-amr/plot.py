#!/usr/bin/env python3
"""Tutorial 07 figures: the adapted grid, and the plate and free-twin totals on it.

grid.png            the z = 0 layer of cells coloured by size (whole domain, and the exit
                    region), and the distribution of cell size / target
amr_vs_static.png   SPARTA / Cai for each compared total, on the static and the adapted grid
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D

from spartaplume import checking, figures

HERE = Path(__file__).resolve().parent
T07 = checking.tutorial_module("07-amr")
STATIC = "#00b894"   # categorical slot 3: the static grid; slot 1 (blue) is the adapted one


def _layer(ax, g, norm, cmap, xlim, ylim, H, half_y, D):
    layer = g.lo[:, 2] == 0.0
    lo, hi = g.lo[layer], g.hi[layer]
    inside = (lo[:, 0] < xlim[1]) & (lo[:, 1] < ylim[1])
    lo, hi, size = lo[inside], hi[inside], g.size[layer][inside]
    quads = np.stack([np.column_stack([lo[:, 0], lo[:, 1]]), np.column_stack([hi[:, 0], lo[:, 1]]),
                      np.column_stack([hi[:, 0], hi[:, 1]]), np.column_stack([lo[:, 0], hi[:, 1]])], axis=1)
    cells = PolyCollection(quads, array=size, cmap=cmap, norm=norm, edgecolors="white", linewidths=0.15)
    ax.add_collection(cells)
    t = np.linspace(0, np.pi / 2, 200)
    for R in (1.0, 2.0, 4.0):
        ax.plot(R * np.cos(t), R * np.sin(t), color=figures.INK, linewidth=0.8, linestyle=(0, (3, 2)))
        if R < xlim[1]:
            ax.annotate(f"r = {R:g} m", xy=(R * np.cos(0.5), R * np.sin(0.5)), xytext=(4, 2),
                        textcoords="offset points", fontsize=8, color=figures.INK)
    ax.plot([H, H], [0, half_y], color=figures.INK, linewidth=2.5, solid_capstyle="butt")
    ax.plot([0, 0], [0, D / 2], color=figures.THEORY, linewidth=4, solid_capstyle="butt")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    return cells


def grid_figure(g, case, D, out: Path) -> Path:
    fig = plt.figure(figsize=(13.0, 6.2))
    spec = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.05], wspace=0.32)
    a, b, c = fig.add_subplot(spec[0]), fig.add_subplot(spec[1]), fig.add_subplot(spec[2])
    norm = LogNorm(g.size.min(), g.size.max())
    cmap = figures.sequential().reversed()      # small cells dark: where the rule works hardest
    half_y = case.plate.size_y_m / 2
    cells = _layer(a, g, norm, cmap, (0, case.x_max_m), (0, case.half_span_m), case.plate.standoff_m, half_y, D)
    figures.title(a, "(a) the z = 0 layer", "plate face (black), exit (orange),\ncircles r = 1, 2, 4 m")
    _layer(b, g, norm, cmap, (0, 1.6), (0, 1.6), case.plate.standoff_m, half_y, D)
    figures.title(b, "(b) near the exit", f"maxlevel {g.maxlevel} caps cells at {g.size.min() * 1e3:.0f} mm;\n"
                                          "the rule asks for 10 mm at the exit")
    bar = fig.colorbar(cells, ax=[a, b], orientation="horizontal", fraction=0.05, pad=0.12, aspect=40)
    bar.set_label("cell size (mean edge) [m]")

    ratio = g.ratio
    bins = np.logspace(np.log10(ratio.min() * 0.95), np.log10(max(ratio.max(), 1.0) * 1.05), 60)
    below = g.level < g.maxlevel
    c.hist([ratio[below], ratio[~below]], bins=bins, stacked=True, color=[figures.SPARTA, figures.BLUE_RAMP[2]],
           edgecolor="white", linewidth=0.4, label=[f"levels 1 to {g.maxlevel - 1}", f"level {g.maxlevel} (capped)"])
    c.axvline(1.0, color=figures.INK, linewidth=1.0)
    c.annotate("target", xy=(1.0, 1), xycoords=("data", "axes fraction"), xytext=(4, -12),
               textcoords="offset points", fontsize=8.5, color=figures.INK)
    c.set_xscale("log")
    c.set_yscale("log")
    c.set_xlabel("cell size / target")
    c.set_ylabel("cells")
    c.legend(loc="upper left", fontsize=8.5)
    over = int(np.sum((ratio > 1) & below))
    beside = int(np.sum((ratio < 0.3) & (g.level == g.maxlevel - 1)))
    figures.title(c, "(c) how close each cell is to its target",
                  f"{over} above 1 below maxlevel. The hump near 0.1: {beside}\n"
                  "level-4 cells beside the plate face, kept by siblings on it")
    fig.suptitle("The adapted grid: cells shrink towards the exit (r/20) and on the plate's face (0.08 m)",
                 x=0.07, y=1.04, ha="left", fontsize=11, fontweight="bold", color=figures.INK)
    path = out / "grid.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def amr_vs_static(results, out: Path) -> Path:
    rows = []   # (label, [(SPARTA / Cai, SE / Cai) for static, adapted])
    for group, labels in T07.DIFFERENCES.items():
        static, adapted = results[group]
        for key, label in labels.items():
            ref = adapted.cai_totals[key]
            rows.append((label.split(" [")[0], [(r.totals[key][0] / ref, r.totals[key][1] / ref)
                                                 for r in (static, adapted)]))
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    y = np.arange(len(rows))[::-1]
    for k, (name, color, marker, shift) in enumerate((("static grid (tutorials 05, 06)", STATIC, "s", 0.13),
                                                      ("adapted grid", figures.SPARTA, "o", -0.13))):
        v = np.array([r[1][k][0] for r in rows])
        s = np.array([r[1][k][1] for r in rows])
        ax.errorbar(100 * (v - 1), y + shift, xerr=200 * s, fmt=marker, color=color, markersize=6,
                    elinewidth=1.2, label=name, zorder=3)
    ax.axvline(0.0, color=figures.THEORY, linewidth=2.0, zorder=2)
    ax.annotate("Cai", xy=(0, 1), xycoords=("data", "axes fraction"), xytext=(4, -10),
                textcoords="offset points", fontsize=8.5, color=figures.INK)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.tick_params(axis="y", labelcolor=figures.INK)
    ax.set_xlabel("SPARTA / Cai − 1 [%], 2-SE bars")
    ax.grid(axis="y", visible=False)
    span = max(abs(lim) for lim in ax.get_xlim())
    ax.set_xlim(-span, span)
    handles = [Line2D([], [], color=STATIC, marker="s", linestyle="", markersize=6, label="static grid (05, 06)"),
               Line2D([], [], color=figures.SPARTA, marker="o", linestyle="", markersize=6, label="adapted grid"),
               Line2D([], [], color=figures.THEORY, linewidth=2.0, label="Cai")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.13), ncol=3, fontsize=8.5)
    figures.title(ax, "Same answers on the adapted grid", "\n")
    path = out / "amr_vs_static.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def make(run_dir: Path, out: Path) -> list[Path]:
    t05, t06 = T07.T05, T07.T06
    grid = T07.analyse_grid(run_dir / "adapt", HERE / "in.adapt")
    var = T07.inputs.read_variables(HERE / "in.adapt")
    case = T07.params.load_case(T07.inputs.read_strings(HERE / "in.adapt")["case"])
    results = {
        "plate": (t05.analyse_plate(T07._static(run_dir, "05-plate"), t05.HERE / "in.plate"),
                  t05.analyse_plate(run_dir / "plate", HERE / "in.plate")),
        "free": (t06.analyse_free(T07._static(run_dir, "06-transparent"), t06.HERE / "in.free"),
                 t06.analyse_free(run_dir / "free", HERE / "in.free")),
    }
    return [grid_figure(grid, case, float(var["D"]), out), amr_vs_static(results, out)]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "07-amr"))
