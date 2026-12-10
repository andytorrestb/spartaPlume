#!/usr/bin/env python3
"""Tutorial 05 figures: the loads on the plate against Cai's collisionless solution.

plate_maps.png       pressure and heat flux over the quarter face: SPARTA, Cai, and the z-scores
plate_profiles.png   p, tau and q along the two centrelines, with 2-SE bars
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from spartaplume import checking, figures

HERE = Path(__file__).resolve().parent
Z_LIMIT = 4.0


def grid(r, values: np.ndarray) -> np.ndarray:
    """A (z, y) array of one value per band rectangle."""
    return values.reshape(r.case.bands_y.n, r.case.bands_z.n).T


def edges(r):
    by, bz = r.case.bands_y, r.case.bands_z
    return np.linspace(by.lo_m, by.hi_m, by.n + 1), np.linspace(bz.lo_m, bz.hi_m, bz.n + 1)


def hatch_missing(ax, r, values: np.ndarray) -> None:
    """Hatch the rectangles that have no value, so a blank never reads as a colour."""
    ye, ze = edges(r)
    g = grid(r, values)
    for iz, iy in zip(*np.nonzero(np.isnan(g))):
        ax.add_patch(Rectangle((ye[iy], ze[iz]), ye[1] - ye[0], ze[1] - ze[0], facecolor="white",
                               edgecolor=figures.AXIS, hatch="////", linewidth=0))


# --------------------------------------------------------------------------------------
# plate_maps.png

def plate_maps(r, out: Path) -> Path:
    W, H = 15.6, 6.1
    fig = plt.figure(figsize=(W, H))
    panel_w = 4.2
    panel_h = panel_w * (r.case.bands_z.hi_m / r.case.bands_y.hi_m)

    def axes(x, y, w, h):  # inches from the lower left
        return fig.add_axes([x / W, y / H, w / W, h / H])

    ye, ze = edges(r)
    rows = (("press", "pressure", "p [Pa]", "Pressure"), ("ke", "heat_flux", "q [W/m²]", "Heat flux"))
    seq = figures.sequential()
    seq.set_bad("white")
    seq.set_under(figures.BLUE_RAMP[0])
    div = figures.diverging()
    div.set_bad("white")
    for k, (column, cai_key, unit, name) in enumerate(rows):
        y0 = 0.55 + (1 - k) * (panel_h + 1.05)
        a, b = axes(0.75, y0, panel_w, panel_h), axes(5.2, y0, panel_w, panel_h)
        cb1 = axes(9.5, y0, 0.12, panel_h)
        c, cb2 = axes(10.55, y0, panel_w, panel_h), axes(14.85, y0, 0.12, panel_h)

        ours = np.where(r.mean[column] > 0, r.mean[column], np.nan)
        ref = r.cai[cai_key]
        norm = LogNorm(vmin=ref.min(), vmax=max(ref.max(), np.nanmax(ours)))
        im = a.pcolormesh(ye, ze, grid(r, ours), cmap=seq, norm=norm)
        hatch_missing(a, r, ours)
        b.pcolormesh(ye, ze, grid(r, ref), cmap=seq, norm=norm)
        fig.colorbar(im, cax=cb1, extend="min").set_label(unit, color=figures.INK_2)

        z = np.full(r.keep.size, np.nan)
        z[r.keep] = (r.mean[column][r.keep] - ref[r.keep]) / r.se[column][r.keep]
        zim = c.pcolormesh(ye, ze, grid(r, z), cmap=div, norm=Normalize(-Z_LIMIT, Z_LIMIT))
        hatch_missing(c, r, z)
        fig.colorbar(zim, cax=cb2, extend="both").set_label("z", color=figures.INK_2)

        for ax, title in ((a, f"{name}, SPARTA"), (b, f"{name}, Cai (2012), same rectangles"),
                          (c, f"{name}, z = (SPARTA − Cai) / SE")):
            ax.set_xlim(ye[0], ye[-1])
            ax.set_ylim(ze[0], ze[-1])
            ax.set_aspect("equal")
            ax.grid(False)
            ax.set_title(title, fontsize=10, loc="left")
            ax.set_xlabel("y [m]")
        a.set_ylabel("z [m]")
        b.tick_params(labelleft=False)
        c.tick_params(labelleft=False)

    zs = {col: (r.mean[col][r.keep] - r.cai[key][r.keep]) / r.se[col][r.keep] for col, key, _, _ in rows}
    fig.text(0.75 / W, (H - 0.2) / H, "The plate loads SPARTA computes are Cai's, rectangle for rectangle",
             fontsize=11, fontweight="bold", color=figures.INK, va="top")
    fig.text(0.75 / W, (H - 0.5) / H,
             "Tutorial 05 · the upstream face of the quarter plate (the plume axis hits its lower left corner) "
             "· 40 × 20 band rectangles, colour on a log scale\nhatched: SPARTA rectangles with no hits or a mean ≤ 0 "
             "(a few hits, far from the axis: a log scale cannot show them); z rectangles not compared\n"
             f"z-scores over the {int(r.keep.sum())} rectangles averaging ≥ 100 hits per batch: "
             f"p rms {np.sqrt(np.mean(zs['press'] ** 2)):.2f}, q rms {np.sqrt(np.mean(zs['ke'] ** 2)):.2f} "
             "(1.06 expected for pure noise with 20 batches)",
             fontsize=8.5, color=figures.INK_2, va="top")
    path = out / "plate_maps.png"
    fig.savefig(path)
    plt.close(fig)
    return path


# --------------------------------------------------------------------------------------
# plate_profiles.png

def profile(ax, r, along: str, column: str, cai_key: str, log: bool, scale: float = 1.0) -> None:
    by, bz = r.case.bands_y, r.case.bands_z
    iy, iz = np.divmod(np.arange(r.keep.size), bz.n)
    strip = (iz == 0) if along == "y" else (iy == 0)
    k = 0 if along == "y" else 1
    centre = 0.5 * (r.rect_lo[strip, k] + r.rect_hi[strip, k])
    mean, se, keep = scale * r.mean[column][strip], scale * r.se[column][strip], r.keep[strip]
    ax.plot(centre, scale * r.cai[cai_key][strip], color=figures.THEORY, zorder=2)
    shown = r.hits[strip] > 0
    for compared, face in ((True, figures.SPARTA), (False, "white")):
        m = shown & (keep == compared)
        ax.errorbar(centre[m], mean[m], yerr=2 * se[m], fmt="o", color=figures.SPARTA,
                    markerfacecolor=face, markeredgecolor=figures.SPARTA, markersize=5,
                    markeredgewidth=1.2, elinewidth=1.1, zorder=3)
    if log:
        ax.set_yscale("log")
    ax.set_xlim(0, (by.hi_m if along == "y" else bz.hi_m))
    ax.set_xlabel(f"{along} [m], along the {'z' if along == 'y' else 'y'} = 0 edge strip")


def plate_profiles(r, out: Path) -> Path:
    fig, axs = plt.subplots(2, 3, figsize=(13.0, 7.4), gridspec_kw={"hspace": 0.62, "wspace": 0.28})
    rows = (("y", (("press", "pressure", "p [Pa]", True), ("shy", "shear_y", "τ_y [µPa]", False),
                   ("ke", "heat_flux", "q [W/m²]", True))),
            ("z", (("press", "pressure", "p [Pa]", True), ("shz", "shear_z", "τ_z [µPa]", False),
                   ("ke", "heat_flux", "q [W/m²]", True))))
    letters = iter("abcdef")
    for row, (along, panels) in enumerate(rows):
        for col, (column, cai_key, unit, log) in enumerate(panels):
            ax = axs[row, col]
            profile(ax, r, along, column, cai_key, log, 1e6 if "µPa" in unit else 1.0)
            ax.set_ylabel(unit)
            figures.title(ax, f"({next(letters)}) {unit.split(' ')[0]} along {along}",
                          f"the first band rectangle off the {'z' if along == 'y' else 'y'} = 0 mirror plane")
    handles = [Line2D([], [], color=figures.THEORY, label="Cai (2012), rectangle averages"),
               Line2D([], [], color=figures.SPARTA, marker="o", linestyle="", markersize=5,
                      label="SPARTA, compared (≥ 100 hits per batch), 2-SE bars"),
               Line2D([], [], color=figures.SPARTA, marker="o", markerfacecolor="white", linestyle="",
                      markersize=5, label="SPARTA, too few hits to compare")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.07, 0.985), ncol=3, fontsize=9)
    fig.suptitle("Along both centrelines, SPARTA's plate loads follow Cai's", x=0.07, y=1.04,
                 ha="left", fontsize=11, fontweight="bold", color=figures.INK)
    path = out / "plate_profiles.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def make(run_dir: Path, out: Path) -> list[Path]:
    r = checking.tutorial_module("05-plate").analyse_plate(run_dir, HERE / "in.plate")
    return [plate_maps(r, out), plate_profiles(r, out)]


if __name__ == "__main__":
    sys.exit(figures.main_for(make, "05-plate"))
