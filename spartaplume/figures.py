"""One look for every tutorial figure, and the entry point each plot.py uses.

Colours come from a validated palette (categorical slots checked for colour-vision
deficiency): SPARTA is always blue, theory always orange, a third curve aqua.
Magnitudes use one blue ramp, light to dark; signed quantities (z-scores) use
blue <-> red through a neutral gray.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Callable

import matplotlib

matplotlib.use("Agg")  # files only: WSL has no display
import matplotlib.pyplot as plt  # noqa: E402
from cycler import cycler  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

from .readers import IncompleteRun  # noqa: E402

SPARTA = "#257de0"   # categorical slot 1: the simulation
THEORY = "#f47230"   # slot 2: theory, Cai (2012)
THIRD = "#00b894"    # slot 3: a third curve, when one is needed
INK, INK_2 = "#191919", "#666666"
GRID, AXIS, NEUTRAL = "#e7e7e7", "#c2c2c2", "#efefef"
BLUE_RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
             "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
RED_POLE = "#ec4647"


def apply_style() -> None:
    """Thin marks, hairline solid grid, recessive axes, text in ink colours."""
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "font.size": 9.5, "axes.titlesize": 11, "axes.titleweight": "bold",
        "axes.titlelocation": "left", "axes.titlecolor": INK, "axes.labelcolor": INK_2,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "axes.grid.which": "major", "grid.color": GRID,
        "grid.linewidth": 0.6, "grid.linestyle": "-", "axes.axisbelow": True,
        "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
        "lines.linewidth": 2.0, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
        "lines.markersize": 5, "errorbar.capsize": 0,
        "legend.frameon": False, "legend.labelcolor": INK, "legend.fontsize": 9,
        "axes.prop_cycle": cycler(color=[SPARTA, THEORY, THIRD]),
        "savefig.dpi": 160, "savefig.bbox": "tight",
    })


def sequential() -> LinearSegmentedColormap:
    """Magnitude: one blue hue, light (low) to dark (high)."""
    return LinearSegmentedColormap.from_list("spartaplume_blue", BLUE_RAMP)


def diverging() -> LinearSegmentedColormap:
    """Sign: blue (negative) through neutral gray (zero) to red (positive)."""
    # An odd number of entries puts 0.5 exactly on the neutral midpoint.
    return LinearSegmentedColormap.from_list("spartaplume_diverging", [SPARTA, NEUTRAL, RED_POLE], N=257)


def title(ax, text: str, note: str | None = None) -> None:
    """The axes title (what the figure shows), with an optional note under it ("\\n" splits lines)."""
    ax.set_title(text, pad=9 + 12 * (note.count("\n") + 1) if note else 6)
    if note:
        ax.annotate(note, xy=(0, 1), xycoords="axes fraction", xytext=(0, 5),
                    textcoords="offset points", fontsize=8.5, color=INK_2, va="bottom")


def main_for(make: Callable[[Path, Path], list[Path]], tutorial: str, argv: list[str] | None = None) -> int:
    """Run ``make(run_dir, figures_dir)`` and list the files it wrote.

    The run directory is ``argv[1]`` if given, else ``$RUNS_DIR/<tutorial>``;
    figures go to ``<run_dir>/figures``.
    """
    argv = sys.argv if argv is None else argv
    if len(argv) > 1:
        run_dir = Path(argv[1])
    else:
        run_dir = Path(os.environ.get("RUNS_DIR") or Path.home() / "spartaPlume-runs") / tutorial
    out = run_dir / "figures"
    try:
        out.mkdir(parents=True, exist_ok=True)
        apply_style()
        written = make(run_dir, out)
    except (IncompleteRun, FileNotFoundError) as err:
        print(f"run incomplete: {err}", file=sys.stderr)
        return 1
    for path in written:
        print(path)
    return 0
