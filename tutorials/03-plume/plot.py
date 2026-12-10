#!/usr/bin/env python3
"""Tutorial 03 figures: SPARTA's collisionless plume against Cai's analytical solution.

axis_and_profiles.png   density along the axis and across the plume
field.png               SPARTA and Cai side by side in the z = 0 layer, and the z-scores
statistics.png          every compared cell: SPARTA vs Cai, and the z-score distribution
"""
import importlib.util
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, Normalize
from matplotlib.patches import Rectangle
from scipy import stats as sps

from spartaplume import cai, figures, inputs, params, stats

HERE = Path(__file__).resolve().parent
CELL = 0.05                        # m, the 20 x 20 x 20 grid of a 1 m box
PROFILE_XLO = (0.25, 0.5, 0.75)    # transverse profiles, by the cells' lower x face
Z_LIMIT = 4.0


def tutorial_03_check():
    spec = importlib.util.spec_from_file_location("tutorial_03_check", HERE / "check.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@dataclass
class Plume:
    g: dict                # cell geometry, ordered by cell id
    batches: np.ndarray    # SPARTA n/n0 in each of the 20 batches, (20, cells)
    ratio: np.ndarray      # SPARTA n/n0, batch mean
    ratio_se: np.ndarray   # its standard error
    keep: np.ndarray       # the cells the check compares
    cai_keep: np.ndarray   # Cai's cell-averaged n/n0 there (exactly the check's numbers)
    cai_layer: np.ndarray  # Cai's cell-averaged n/n0 for every cell with zlo = 0 (nan at xlo = 0)
    n0: float
    S0: float
    D: float


def load(run_dir: Path) -> Plume:
    check = tutorial_03_check()
    var = inputs.read_variables(HERE / "in.plume")
    n0, S0, D = float(var["n0"]), float(var["S0"]), float(var["D"])
    g, mean, se, count = check.batch_density(run_dir)
    _, snapshots = check.snapshots_by_id(run_dir)
    batches = np.stack([s["f_avg[2]"] for s in snapshots]) / n0
    keep = check.well_sampled(g, count)
    cai_keep = check.cai_density_ratio(g, keep, S0)

    # The z = 0 layer, for the maps and profiles. Order 6 (not the check's 3) because this
    # layer includes the cells next to the exit, where order 3 is off by up to 3e-4.
    layer = np.isclose(g["zlo"], 0.0) & (g["xlo"] > 0.0)
    lo = np.column_stack([g[k][layer] for k in ("xlo", "ylo", "zlo")])
    hi = np.column_stack([g[k][layer] for k in ("xhi", "yhi", "zhi")])
    cai_layer = np.full(g["xlo"].size, np.nan)
    cai_layer[layer] = cai.cell_average_density_ratio(lo, hi, check.EXIT_RADIUS, S0, order=6)
    return Plume(g, batches, mean / n0, se / n0, keep, cai_keep, cai_layer, n0, S0, D)


def centre(p: Plume, axis: str) -> np.ndarray:
    return (p.g[f"{axis}lo"] + p.g[f"{axis}hi"]) / 2.0


def sparta_points(ax, x, y, err, label=None):
    ax.errorbar(x, y, yerr=2 * err, fmt="o", color=figures.SPARTA, markeredgecolor="white",
                markeredgewidth=1.0, markersize=5.5, elinewidth=1.2, label=label, zorder=3)


# --------------------------------------------------------------------------------------
# axis_and_profiles.png

def axis_and_profiles(p: Plume, out: Path) -> Path:
    fig = plt.figure(figsize=(7.6, 10.2))
    gs = fig.add_gridspec(3, 3, height_ratios=[2.4, 1.15, 1.75], hspace=0.78, wspace=0.2)
    top = fig.add_subplot(gs[0, :])
    mid = fig.add_subplot(gs[1, :], sharex=top)
    small = [fig.add_subplot(gs[2, i]) for i in range(3)]

    on_axis = np.isclose(p.g["ylo"], 0.0) & np.isclose(p.g["zlo"], 0.0)
    order = np.argsort(p.g["xlo"][on_axis])
    xc = centre(p, "x")[on_axis][order]
    xlo, xhi = p.g["xlo"][on_axis][order], p.g["xhi"][on_axis][order]
    ratio, err = p.ratio[on_axis][order], p.ratio_se[on_axis][order]
    cai_cells = p.cai_layer[on_axis][order]
    has_cai = ~np.isnan(cai_cells)
    edges = np.append(xlo[has_cai], xhi[has_cai][-1]) / p.D

    params.rarefiedplume_dir()
    from plumetools.cai2012 import analytical
    fine = np.linspace(0.004, 1.0, 400)
    top.plot(fine / p.D, analytical.centerline_density_ratio(fine, p.D / 2, p.S0), color=figures.THIRD,
             linewidth=1.5, label="Cai (2012), on the axis itself (a point value)")
    top.stairs(cai_cells[has_cai], edges, baseline=None, color=figures.THEORY, linewidth=2.0,
               label="Cai (2012), averaged over the same cells as SPARTA")
    sparta_points(top, xc / p.D, ratio, err, "SPARTA, cell average (±2 SE)")
    top.set_yscale("log")
    top.set_ylim(0.03, 1.4)
    top.set_ylabel("density / exit density  n/n₀")
    top.legend(loc="upper right", fontsize=8.5)
    top.tick_params(labelbottom=False)
    figures.title(top, "Along the plume axis, SPARTA's density is Cai's",
                  f"Tutorial 03 · Kn = 100 (no collisions) · exit diameter D = {p.D:g} m, speed ratio S = {p.S0:g}\n"
                  "SPARTA's cells touch the axis (0 ≤ y, z ≤ 5 cm). Near the exit they also cover the\n"
                  "plume's falling flanks, so they sit below Cai's value on the axis itself.")

    rel, rel_err = ratio[has_cai] / cai_cells[has_cai], err[has_cai] / cai_cells[has_cai]
    mid.axvspan(0, 0.25 / p.D, color=figures.NEUTRAL, zorder=0)
    mid.axhline(1.0, color=figures.THEORY)
    sparta_points(mid, xc[has_cai] / p.D, rel, rel_err)
    half = max(0.004, 1.25 * float(np.max(np.abs(rel - 1) + 2 * rel_err)))
    mid.set_ylim(1 - half, 1 + half)
    mid.set_xlim(0, 1.0 / p.D)
    mid.set_xlabel("distance from the exit  x/D")
    mid.set_ylabel("SPARTA / Cai")
    mid.text(0.02, 1 - 0.92 * half, "gray: within 0.25 m of the exit,\nnot part of the check",
             fontsize=7.5, color=figures.INK_2, va="bottom")

    # The compared axis cells, batch by batch. Neighbours share molecules, so their errors
    # move together; the row's mean needs the batch-to-batch spread, not one cell's error bar.
    row = on_axis & (p.g["xlo"] >= 0.25)
    row_cai = p.cai_layer[row]
    per_batch = p.batches[:, row] / row_cai
    row_mean, row_se = stats.batch_mean(per_batch.mean(axis=1), per_batch.shape[0])
    deviations = per_batch - per_batch.mean(axis=0)
    by_x = np.argsort(p.g["xlo"][row])
    neighbours = float(np.mean([np.corrcoef(deviations[:, i], deviations[:, j])[0, 1]
                                for i, j in zip(by_x[:-1], by_x[1:])]))
    worst = float(np.max(np.abs(rel - 1)))
    figures.title(mid, f"SPARTA / Cai on the axis, magnified: within {100 * worst:.2f} % everywhere",
                  f"neighbouring cells share molecules (their errors correlate at {neighbours:.2f}), so the row "
                  f"moves as one:\naveraged batch by batch it is {row_mean:.4f} ± {row_se:.4f} of Cai, "
                  f"{abs(row_mean - 1) / row_se:.1f} SE from 1")

    yc = centre(p, "y")
    for ax, x0 in zip(small, PROFILE_XLO):
        cells = np.isclose(p.g["xlo"], x0) & np.isclose(p.g["zlo"], 0.0)
        o = np.argsort(p.g["ylo"][cells])
        y_edges = np.append(p.g["ylo"][cells][o], p.g["yhi"][cells][o][-1])
        ax.stairs(p.cai_layer[cells][o], y_edges, baseline=None, color=figures.THEORY, linewidth=1.8)
        sparta_points(ax, yc[cells][o], p.ratio[cells][o], p.ratio_se[cells][o])
        ax.set_yscale("log")
        ax.set_ylim(3e-4, 1.0)
        ax.set_xlim(0, 1.0)
        ax.set_xticks([0, 0.5, 1.0], ["0", "0.5", "1"])
        ax.set_xlabel("y [m]")
        ax.set_title(f"x = {x0:g}–{x0 + CELL:g} m", fontsize=9.5, loc="left")
        if ax is not small[0]:
            ax.tick_params(labelleft=False)
    small[0].set_ylabel("n/n₀ across the plume")
    fig.text(0.125, small[0].get_position().y1 + 0.04,
             "Across the plume (z = 0 layer): SPARTA dots on Cai's cell averages, out to the edge",
             fontsize=11, fontweight="bold", color=figures.INK)

    path = out / "axis_and_profiles.png"
    fig.savefig(path)
    plt.close(fig)
    return path


# --------------------------------------------------------------------------------------
# field.png

def layer_grid(p: Plume, values: np.ndarray) -> np.ndarray:
    """A (y, x) array of one value per cell of the z = 0 layer, nan where there is none."""
    layer = np.isclose(p.g["zlo"], 0.0)
    nx = int(round(p.g["xhi"].max() / CELL))
    ny = int(round(p.g["yhi"].max() / CELL))
    grid = np.full((ny, nx), np.nan)
    ix = np.rint(p.g["xlo"][layer] / CELL).astype(int)
    iy = np.rint(p.g["ylo"][layer] / CELL).astype(int)
    grid[iy, ix] = values[layer]
    return grid


def hatch_missing(ax, grid: np.ndarray, edges: np.ndarray) -> None:
    """Hatch the cells that have no value, so a blank never reads as a colour."""
    for iy, ix in zip(*np.nonzero(np.isnan(grid))):
        ax.add_patch(Rectangle((edges[ix], edges[iy]), CELL, CELL, facecolor="white",
                               edgecolor=figures.AXIS, hatch="////", linewidth=0))


def field(p: Plume, out: Path) -> Path:
    W, H = 11.9, 4.75
    fig = plt.figure(figsize=(W, H))

    def axes(x, w):  # position in inches
        return fig.add_axes([x / W, 0.55 / H, w / W, 2.95 / H])

    a, b, c = axes(0.6, 2.95), axes(3.95, 2.95), axes(8.1, 2.95)
    cb1, cb2 = axes(7.05, 0.13), axes(11.2, 0.13)

    edges = np.arange(0, 1.0 + CELL / 2, CELL)
    seq = figures.sequential()
    seq.set_under(figures.BLUE_RAMP[0])
    seq.set_bad("white")
    norm = LogNorm(vmin=1e-3, vmax=1.0)
    sparta = layer_grid(p, np.where(p.ratio > 0, p.ratio, np.nan))
    im = a.pcolormesh(edges, edges, sparta, cmap=seq, norm=norm)
    cai_grid = layer_grid(p, p.cai_layer)
    b.pcolormesh(edges, edges, cai_grid, cmap=seq, norm=norm)
    hatch_missing(b, cai_grid, edges)
    fig.colorbar(im, cax=cb1, extend="min").set_label("n/n₀", color=figures.INK_2)

    z = np.full(p.ratio.size, np.nan)
    z[p.keep] = (p.ratio[p.keep] - p.cai_keep) / p.ratio_se[p.keep]
    z_grid = layer_grid(p, z)
    div = figures.diverging()
    zim = c.pcolormesh(edges, edges, z_grid, cmap=div, norm=Normalize(-Z_LIMIT, Z_LIMIT))
    fig.colorbar(zim, cax=cb2, extend="both").set_label("z = (SPARTA − Cai) / SE", color=figures.INK_2)
    hatch_missing(c, z_grid, edges)

    for ax, name in ((a, "SPARTA"), (b, "Cai (2012), same cells"), (c, "z-score, compared cells")):
        ax.set_aspect("equal")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.grid(False)
        ax.set_xlabel("x [m], along the axis")
        ax.set_title(name, fontsize=10, loc="left")
        ax.plot([0, 0], [0, 0.1], color=figures.INK, linewidth=4, solid_capstyle="butt", clip_on=False)
    a.set_ylabel("y [m]")
    b.tick_params(labelleft=False)
    c.tick_params(labelleft=False)
    a.annotate("exit", xy=(0.0, 0.05), xytext=(0.09, 0.16), fontsize=8, color=figures.INK,
               arrowprops={"arrowstyle": "-", "color": figures.INK, "linewidth": 0.8})

    zs = z[p.keep]
    fig.text(0.6 / W, (H - 0.3) / H, "The plume SPARTA computes is Cai's, cell for cell",
             fontsize=11, fontweight="bold", color=figures.INK, va="top")
    fig.text(0.6 / W, (H - 0.62) / H,
             f"Tutorial 03 · the z = 0 layer (0 ≤ z ≤ 5 cm) of the quarter domain · colour on a log scale; "
             f"below 10⁻³ shows as the lightest blue; Cai is singular in the exit plane, so its first column is hatched\n"
             f"z-scores: {int(p.keep.sum()):,} cells compared in the whole domain, rms "
             f"{np.sqrt(np.mean(zs ** 2)):.2f} (1.06 expected), max |z| {np.max(np.abs(zs)):.1f}; "
             "hatched: not compared (within 0.25 m of the exit, or fewer than 10 particles)",
             fontsize=8.5, color=figures.INK_2, va="top")

    path = out / "field.png"
    fig.savefig(path)
    plt.close(fig)
    return path


# --------------------------------------------------------------------------------------
# statistics.png

def statistics(p: Plume, out: Path) -> Path:
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 4.6), gridspec_kw={"wspace": 0.32})
    ours, theirs = p.ratio[p.keep], p.cai_keep
    z = (ours - theirs) / p.ratio_se[p.keep]
    rms, worst = float(np.sqrt(np.mean(z ** 2))), float(np.max(np.abs(z)))

    span = np.array([0.6 * theirs.min(), 1.6 * theirs.max()])
    a.plot(span, span, color=figures.THEORY, label="SPARTA = Cai", zorder=2)
    a.plot(theirs, ours, "o", color=figures.SPARTA, markersize=3.2, markeredgewidth=0, alpha=0.75,
           label=f"SPARTA, {ours.size:,} cells", zorder=3)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(*span)
    a.set_ylim(*span)
    a.set_aspect("equal")
    a.set_xlabel("Cai (2012), cell-averaged n/n₀")
    a.set_ylabel("SPARTA n/n₀")
    a.legend(loc="upper left", fontsize=8.5)
    figures.title(a, "(a) Cell by cell, SPARTA equals Cai",
                  "every cell the check compares: x ≥ 0.25 m,\n10 or more particles on average")

    bins = np.arange(-5.0, 5.01, 0.5)
    b.hist(np.clip(z, bins[0], bins[-1]), bins=bins, density=True, color=figures.SPARTA,
           edgecolor="white", linewidth=1.0, label=f"SPARTA − Cai, {z.size:,} cells")
    t = np.linspace(-5, 5, 300)
    b.plot(t, sps.t(df=19).pdf(t), color=figures.THEORY, label="Student t, 19 dof:\npure statistical noise")
    b.set_xlim(-5, 5)
    b.set_ylim(0, 0.5)
    b.set_xlabel("z = (SPARTA − Cai) / standard error")
    b.set_ylabel("fraction of cells per unit z")
    b.legend(loc="upper right", fontsize=8.5)
    figures.title(b, "(b) The differences are statistical noise",
                  f"rms z = {rms:.2f} (1.06 expected) · max |z| = {worst:.1f}\n"
                  "a real disagreement would widen this or add far tails")

    path = out / "statistics.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def make(run_dir: Path, out: Path) -> list[Path]:
    p = load(run_dir)
    return [axis_and_profiles(p, out), field(p, out), statistics(p, out)]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "03-plume"))
