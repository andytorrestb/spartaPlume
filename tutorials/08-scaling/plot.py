#!/usr/bin/env python3
"""Tutorial 08 figure: each pilot's history, from its first segment to its last.

figures/history.png, one column per case:
- top: the particle count against simulated time over every segment, with the end of
  startup and each resume marked, and the sampling window shaded;
- bottom: each stationarity series per batch, divided by its mean, with the line
  between the two halves the check compares (and each series' z in the legend).
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from spartaplume import checking, figures, stats

T08 = checking.tutorial_module("08-scaling")
#: series colours in fixed categorical order, skipping slot 2 (orange: theory in these figures)
SERIES_COLOURS = [figures.SPARTA, figures.THIRD, "#f2a600"]
NP_COLOUR = "#ee7fac"
MARKERS = ["o", "s", "^"]
CASE_LABELS = {"Kn100_zD25": "plate at z/D = 25, Kn = 100", "Kn100_free": "free twin, Kn = 100",
               "Kn0p1_zD25": "plate at z/D = 25, Kn = 0.1", "Kn0p1_free": "free twin, Kn = 0.1"}


def _history(ax, r) -> None:
    steps, time, n_p = r.history
    ms = 1e3 * time
    ax.plot(ms, n_p / 1e6, color=figures.SPARTA, linewidth=1.6)
    resumed = np.isin(steps, r.resume_steps)
    ax.plot(ms[resumed], n_p[resumed] / 1e6, "o", color=figures.INK, markersize=6,
            markeredgecolor="white", markeredgewidth=1.2, zorder=3)
    ax.axvspan(float(ms[steps == r.S_start][0]), float(ms[steps == r.S_end][0]), color=figures.NEUTRAL,
               zorder=0, linewidth=0)
    ax.axvline(1e3 * r.t_startup_end, color=figures.INK_2, linewidth=0.9, linestyle=(0, (3, 2)))
    ax.set_xlabel("simulated time [ms]")
    ax.set_ylim(0, 1.12 * n_p.max() / 1e6)


def _series(ax, r) -> None:
    n = r.n_batches
    batch = np.arange(1, n + 1)
    handles = []
    for k, (label, values) in enumerate(r.series.items()):
        z = stats.halves_z(values)
        is_np = label == "Np"
        colour = NP_COLOUR if is_np else SERIES_COLOURS[k]
        style = dict(linestyle=(0, (4, 2)) if is_np else "-", marker="D" if is_np else MARKERS[k])
        ax.plot(batch, values / values.mean(), color=colour, linewidth=1.6, markersize=5, **style)
        handles.append(Line2D([], [], color=colour, linewidth=1.6, markersize=5,
                              label=f"{label}  (z = {z:+.2f})", **style))
    dropped = n % 2                        # an odd series drops its oldest batch
    ax.axvline(dropped + (n - dropped) // 2 + 0.5, color=figures.INK, linewidth=1.0)
    if dropped:
        ax.axvspan(0.5, 1.5, color=figures.NEUTRAL, zorder=0)
    ax.set_xlim(0.5, n + 0.5)
    ax.set_xticks(batch if n <= 10 else batch[::2])
    ax.set_xlabel(f"batch ({r.B} steps each)")
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.24), fontsize=8, handlelength=2.6)


def history_figure(results, out: Path) -> Path:
    fig, axes = plt.subplots(2, len(results), figsize=(3.6 * len(results), 7.0),
                             gridspec_kw={"height_ratios": [1, 1], "hspace": 0.62, "wspace": 0.28})
    for col, r in enumerate(results):
        top, bottom = axes[0, col], axes[1, col]
        _history(top, r)
        figures.title(top, r.name, f"{CASE_LABELS.get(r.name, r.kind)}, {r.mode} run")
        _series(bottom, r)
        figures.title(bottom, "Batch series / mean")
    axes[0, 0].set_ylabel("particles [millions]")
    axes[1, 0].set_ylabel("value / its mean")
    key = [Line2D([], [], color=figures.INK, marker="o", linestyle="", markersize=6, markeredgecolor="white",
                  label="a segment resumed from a restart"),
           Line2D([], [], color=figures.INK_2, linewidth=0.9, linestyle=(0, (3, 2)), label="startup ends"),
           Patch(color=figures.NEUTRAL, label="sampling window"),
           Line2D([], [], color=figures.INK, linewidth=1.0, label="between the halves the check compares")]
    fig.legend(handles=key, loc="upper left", bbox_to_anchor=(0.02, 1.015), ncol=4, fontsize=8.5)
    fig.suptitle("Each pilot's particle count across its segments, and its sampled batches",
                 x=0.02, y=1.06, ha="left", fontsize=11.5, fontweight="bold", color=figures.INK)
    path = out / "history.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def make(run_dir: Path, out: Path) -> list[Path]:
    return [history_figure([T08.analyse_case(run_dir / name) for name in T08.CASES], out)]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "08-scaling"))
