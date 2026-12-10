#!/usr/bin/env python3
"""Tutorial 07 check: the adapted grid meets the resolution rule, and tutorials 05 and 06
give the same answers on it.

- **Part A (adapt/).** The rule is redone from scratch (``spartaplume.amr``) on the last
  grid snapshot, from the dumped cell corners and flow fields, and the grid and the time
  step are checked against it.
- **Part B (plate/, free/).** Tutorials 05's and 06's checks, rerun on the adapted grid,
  and each total compared with the same total on the static grid. Tutorials 05 and 06
  must have been run first.
"""
from __future__ import annotations

import dataclasses
import math
import sys
from pathlib import Path

import numpy as np

from spartaplume import amr, checking, inputs, params, readers

HERE = Path(__file__).resolve().parent
RULE_TOLERANCE = 1e-9         # relative: SPARTA's f_rule against amr's ratio
DT_TAU_MAX = 0.2              # dt below 0.2 of the local collision time (spec section 7.4)
DT_TRANSIT_MAX = 1.0          # about one cell per step
TRANSIT_MIN_PARTICLES = 10.0  # the transit limit is judged where a cell averages this many
COLLISIONAL_MIN_PARTICLES = 10.0  # every collisional cell averages this many (spec section 7.4)

T05 = checking.tutorial_module("05-plate")
T06 = checking.tutorial_module("06-transparent")
#: the totals compared between the adapted and the static grid: key -> label
DIFFERENCES = {
    "plate": {key: f"{T05.TOTALS[key][0]} [{T05.TOTALS[key][1]}]" for key in ("Fx", "mdot_inc", "Q")},
    "free": {"mdot_out_R1": "outward mass rate, R = 1 m [kg/s]",
             "mdot_out_R2": "outward mass rate, R = 2 m [kg/s]",
             "mdot_out_R4": "outward mass rate, R = 4 m [kg/s]",
             "capture": "capture fraction, virtual plate"},
}


@dataclasses.dataclass
class GridResult:
    rule: amr.Rule
    maxlevel: int
    lam_n: float
    dt: float                    # the step during sampling [s]
    ngrid: np.ndarray            # stats ngrid during sampling
    lo: np.ndarray               # (C, 3) flow cells of the last snapshot
    hi: np.ndarray
    level: np.ndarray
    size: np.ndarray             # mean edge [m]
    r: np.ndarray                # cell centre's distance from the exit centre [m]
    count: np.ndarray            # particles per step, averaged over the last window
    lam: np.ndarray              # SPARTA's lambda, as dumped
    lam_ref: np.ndarray          # SPARTA's lambda from the density alone (c_lamref)
    target: np.ndarray           # amr.target_size
    ratio: np.ndarray            # size / target, from amr
    ratio_sparta: np.ndarray     # f_rule
    on_face: np.ndarray
    by_tau: np.ndarray           # dt / tau
    by_transit: np.ndarray       # dt / transit
    has_plate: bool              # a plate case: its upstream face has a row of its own


def grid_from_columns(rule: amr.Rule, maxlevel: int, lam_n: float, plate: params.Plate | None, dt: float,
                      ngrid: np.ndarray, columns: dict[str, np.ndarray]) -> GridResult:
    """The rule redone on one grid snapshot's columns (``dump grid ... f_avg[*] c_lam[*] ...``).

    ``dt`` is the step during sampling and ``ngrid`` the cell count at each sampling stats
    row; ``plate`` is None for a free twin. Pure, so tutorial 08 reuses it on its own files.
    """
    flow = columns["vol"] > 0                             # cells inside the plate hold no gas
    c = {k: v[flow] for k, v in columns.items()}
    lo = np.column_stack([c["xlo"], c["ylo"], c["zlo"]])
    hi = np.column_stack([c["xhi"], c["yhi"], c["zhi"]])
    size = amr.cell_size(lo, hi)
    count = c["f_avg[1]"]
    target = amr.target_size(lo, hi, amr.trusted_lambda(c["c_lam[1]"], count, lam_n), plate, rule)
    if plate is not None:
        on_face = ((lo[:, 0] <= plate.standoff_m) & (plate.standoff_m <= hi[:, 0])
                   & (lo[:, 1] <= plate.size_y_m / 2) & (lo[:, 2] <= plate.size_z_m / 2))
    else:
        on_face = np.zeros(len(lo), dtype=bool)
    by_tau, by_transit = amr.step_limits(dt, lo, hi, c["c_lam[2]"], c["f_avg[6]"], c["f_avg[3]"],
                                         c["f_avg[4]"], c["f_avg[5]"], params.load_study().gas.mass_kg)
    return GridResult(rule, int(maxlevel), lam_n, dt, np.asarray(ngrid), lo, hi,
                      amr.level(c["idstr"]), size, np.linalg.norm((lo + hi) / 2, axis=1), count,
                      c["c_lam[1]"], c["c_lamref"], target, size / target, c["f_rule"], on_face,
                      by_tau, by_transit, plate is not None)


def analyse_grid(run_dir: Path, input_path: Path) -> GridResult:
    var = inputs.read_variables(input_path)
    rule = amr.Rule(*(float(var[k]) for k in ("lam_div", "r_div", "floor", "face_m")))
    case = params.load_case(inputs.read_strings(input_path)["case"])
    sampling = readers.read_log_stats(run_dir / "log.sparta")[-1]
    columns = readers.read_dump(str(run_dir / "dump.grid.*"))[-1].columns
    return grid_from_columns(rule, int(var["maxlevel"]), float(var["lam_n"]), case.plate,
                             float(sampling["Dt"][-1]), sampling["Ngrid"], columns)


def add_grid_rows(report: checking.Report, g: GridResult, prefix: str = "") -> None:
    """The grid's rows; ``prefix`` labels them when several grids share a report (tutorial 08)."""
    gap = float(np.max(np.abs(g.ratio_sparta - g.ratio) / g.ratio))
    report.add(f"{prefix}f_rule against amr's ratio: max relative difference", gap, 0.0,
               f"<= {RULE_TOLERANCE:g}: the same rule, computed twice", gap <= RULE_TOLERANCE)
    too_big = int(np.sum((g.ratio > 1.0) & (g.level < g.maxlevel)))
    report.add(f"{prefix}cells larger than their target, below maxlevel", too_big, 0, "exact", too_big == 0)
    if g.has_plate:
        face = float(g.size[g.on_face].max()) if g.on_face.any() else math.nan
        report.add(f"{prefix}largest cell on the plate's upstream face [m]", face, g.rule.face_m,
                   f"<= {g.rule.face_m:g}", bool(face <= g.rule.face_m))
    occupied = g.count > 0
    worst_tau = float(g.by_tau[occupied].max())
    report.add(f"{prefix}dt / tau, cells with particles: max", worst_tau, DT_TAU_MAX, f"<= {DT_TAU_MAX:g}",
               worst_tau <= DT_TAU_MAX)
    full = g.count >= TRANSIT_MIN_PARTICLES
    worst_transit = float(g.by_transit[full].max()) if full.any() else math.nan
    report.add(f"{prefix}dt / transit, cells averaging >= {TRANSIT_MIN_PARTICLES:g} particles: max",
               worst_transit, DT_TRANSIT_MAX, f"<= {DT_TRANSIT_MAX:g}", bool(worst_transit <= DT_TRANSIT_MAX))
    collisional = amr.collisional_lambda(g.lam, g.lam_ref, g.count, g.lam_n) < g.r / 2
    thin = int(np.sum(collisional & (g.count < COLLISIONAL_MIN_PARTICLES)))
    report.add(f"{prefix}collisional cells (lambda < r/2) averaging < {COLLISIONAL_MIN_PARTICLES:g} particles a step",
               thin, 0, "exact (spec section 7.4)", thin == 0)
    report.add(f"{prefix}ngrid during sampling", float(g.ngrid[-1]), float(g.ngrid[0]),
               "exact: the grid is fixed while sampling", bool(np.all(g.ngrid == g.ngrid[0])))


def grid_notes(report: checking.Report, g: GridResult, prefix: str = "") -> None:
    levels = np.bincount(g.level, minlength=g.maxlevel + 1)[1:]
    report.note(f"{prefix}flow cells by level: " + ", ".join(f"{i + 1}: {n}" for i, n in enumerate(levels))
                + f" ({g.size.size} in all)")
    capped = (g.ratio > 1.0) & (g.level >= g.maxlevel)
    if capped.any():
        report.note(f"{prefix}{int(capped.sum())} cells at maxlevel {g.maxlevel} are still larger than their "
                    f"target (largest ratio {g.ratio[capped].max():.2f}): maxlevel stops them")
    lam = amr.trusted_lambda(g.lam, g.count, g.lam_n)
    binds = lam / g.rule.lambda_divisor <= g.target
    report.note(f"{prefix}cells where the lambda term sets the target: {int(binds.sum())}")
    collisional = amr.collisional_lambda(g.lam, g.lam_ref, g.count, g.lam_n) < g.r / 2
    if collisional.any():
        report.note(f"{prefix}collisional cells (lambda < r/2): {int(collisional.sum())}, the fewest particles "
                    f"in one {g.count[collisional].min():.1f} per step")
    else:
        report.note(f"{prefix}collisional cells (lambda < r/2): none at this Kn")
    hidden = collisional & (g.count < g.lam_n)
    report.note(f"{prefix}of them, cells under lam_n = {g.lam_n:g} particles a step, collisional by density "
                f"alone: {int(hidden.sum())}")
    report.note(f"{prefix}step during sampling {g.dt:.4g} s")


def _static(run_dir: Path, tutorial: str) -> Path:
    static = run_dir.parent / tutorial
    if not static.is_dir():
        raise readers.IncompleteRun(f"run tutorial {tutorial[:2]} first ({static} is missing)")
    return static


def add_difference_rows(report: checking.Report, adapted, static, labels: dict[str, str]) -> None:
    n_rows = sum(len(v) for v in DIFFERENCES.values())
    for key, label in labels.items():
        value, se = adapted.totals[key]
        value0, se0 = static.totals[key]
        checking.add_z_row(report, f"AMR - static: {label}", value - value0, 0.0, math.hypot(se, se0), n_rows)


def check(run_dir: Path) -> checking.Report:
    static_plate = T05.analyse_plate(_static(run_dir, "05-plate"), T05.HERE / "in.plate")
    static_free = T06.analyse_free(_static(run_dir, "06-transparent"), T06.HERE / "in.free")
    grid = analyse_grid(run_dir / "adapt", HERE / "in.adapt")
    plate = T05.analyse_plate(run_dir / "plate", HERE / "in.plate")
    free = T06.analyse_free(run_dir / "free", HERE / "in.free")

    report = checking.Report("Tutorial 07: the adapted grid meets the resolution rule, "
                             "and tutorials 05 and 06 hold on it")
    add_grid_rows(report, grid)
    T05.add_plate_rows(report, plate, prefix="AMR ")
    T06.add_free_rows(report, free, prefix="AMR ")
    add_difference_rows(report, plate, static_plate, DIFFERENCES["plate"])
    add_difference_rows(report, free, static_free, DIFFERENCES["free"])
    grid_notes(report, grid)
    report.note(f"AMR plate: {int(plate.keep.sum())} rectangles compared; AMR free twin: theta bins "
                "compared " + ", ".join(f"{int(free.keep[R].sum())} at R = {R:g} m" for R in free.case.sphere_radii_m))
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "07-amr"))
