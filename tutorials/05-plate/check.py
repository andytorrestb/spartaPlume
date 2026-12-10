#!/usr/bin/env python3
"""Tutorial 05 check: the loads on a diffuse plate are Cai's collisionless plate loads.

SPARTA's ``read_surf ... clip`` renumbers the plate's triangles, so nothing here
uses an element ID to mean a place on the plate: each triangle is placed by its
dumped corners (``classify_rectangles``). IDs only line up the 20 batch snapshots
of one run with each other.
"""
from __future__ import annotations

import dataclasses
import sys
import time
from pathlib import Path

import numpy as np

from spartaplume import cai, checking, inputs, params, readers, stats

HERE = Path(__file__).resolve().parent
FILL = 600            # steps before sampling starts (in.plate)
BATCH_STEPS = 100     # steps per batch: fix ave/surf ... 1 100 100
N_BATCHES = 20
MIN_HITS = 100        # a rectangle is compared if it averages this many hits per batch
FACE_TOLERANCE = 1e-9  # m
# f_ave[1..7], in the order of `compute loads surf ...` in in.plate
COLUMNS = ("n", "nflux_incident", "mflux_incident", "press", "shy", "shz", "ke")
# rectangle quantities compared with Cai: dump column, Cai key, label
LOADS = (("press", "pressure", "p [Pa]"), ("shy", "shear_y", "tau_y [Pa]"),
         ("shz", "shear_z", "tau_z [Pa]"), ("ke", "heat_flux", "q [W/m^2]"))
TOTALS = {  # key: (label, unit, dump column, Cai key, x4 for the whole plate)
    "Fx": ("Fx, whole plate", "N", "press", "pressure", True),
    "mdot_inc": ("incident mass rate, whole plate", "kg/s", "mflux_incident", "mass_flux", True),
    "Q": ("heat load Q, whole plate", "W", "ke", "heat_flux", True),
    "Sy": ("shear force y, quarter face", "N", "shy", "shear_y", False),
    "Sz": ("shear force z, quarter face", "N", "shz", "shear_z", False),
}


@dataclasses.dataclass
class PlateResult:
    case: params.Case
    H: float
    rect_lo: np.ndarray           # (R, 2) y, z of each band rectangle's low corner
    rect_hi: np.ndarray           # (R, 2)
    mean: dict[str, np.ndarray]   # dump column -> (R,) batch mean per rectangle
    se: dict[str, np.ndarray]     # its standard error
    hits: np.ndarray              # (R,) mean hits per batch
    keep: np.ndarray              # (R,) the rectangles compared
    cai: dict[str, np.ndarray]    # Cai key -> (R,) rectangle averages
    totals: dict[str, tuple[float, float]]   # (mean, SE)
    cai_totals: dict[str, float]
    face_error: float             # max |x - H| of the triangles facing -x
    n_upstream: int
    other_hits: float             # all hits, all batches, on the back and side faces
    injected: float               # Cai's injected mass rate, whole exit [kg/s]
    cai_seconds: float


def classify_rectangles(centroids: np.ndarray, normals: np.ndarray, case: params.Case) -> np.ndarray:
    """The band rectangle ``iy * nz + iz`` of each upstream-face triangle, -1 for any other.

    Geometry only: a triangle is on the upstream face if its centroid is at the
    stand-off and its normal points upstream (-x); its rectangle is the band its
    centroid falls in.
    """
    by, bz = case.bands_y, case.bands_z
    up = (np.abs(centroids[:, 0] - case.plate.standoff_m) < FACE_TOLERANCE) & (normals[:, 0] < -0.5)
    iy = np.floor((centroids[:, 1] - by.lo_m) / (by.hi_m - by.lo_m) * by.n).astype(int)
    iz = np.floor((centroids[:, 2] - bz.lo_m) / (bz.hi_m - bz.lo_m) * bz.n).astype(int)
    inside = up & (iy >= 0) & (iy < by.n) & (iz >= 0) & (iz < bz.n)
    out = np.full(len(centroids), -1)
    out[inside] = iy[inside] * bz.n + iz[inside]
    return out


def _ordered_batches(run_dir: Path) -> list[readers.Snapshot]:
    """The 20 batch snapshots, each with its rows sorted by element ID."""
    snaps = readers.batches(readers.read_dump(str(run_dir / "dump.plate.*")), FILL, N_BATCHES)
    out = []
    for snap in snaps:
        order = np.argsort(snap.columns["id"])
        out.append(dataclasses.replace(snap, columns={k: v[order] for k, v in snap.columns.items()}))
    ids = out[0].columns["id"]
    if any(not np.array_equal(s.columns["id"], ids) for s in out):
        raise readers.IncompleteRun(f"{run_dir}: the batch snapshots do not hold the same elements")
    return out


def analyse_plate(run_dir: Path, input_path: Path) -> PlateResult:
    var = inputs.read_variables(input_path)
    case = params.load_case(inputs.read_strings(input_path)["case"])
    study = params.load_study()
    n0, T0, S0, D = (float(var[k]) for k in ("n0", "T0", "S0", "D"))
    H, Tw = float(var["H"]), float(var["Tw"])
    exit_flow = cai.exit_flow(n0, T0, S0, D, study.gas.mass_kg)

    snaps = _ordered_batches(run_dir)
    centroids, normals, areas = readers.triangles(snaps[0])
    rect = classify_rectangles(centroids, normals, case)
    upstream = rect >= 0
    facing = normals[:, 0] < -0.5
    face_error = float(np.max(np.abs(centroids[facing, 0] - H))) if facing.any() else np.inf

    names = {f"f_ave[{k}]": name for k, name in enumerate(COLUMNS, 1)}
    values = {names[c]: np.stack([s.columns[c] for s in snaps]) for c in names}  # (20, M)
    n_rect = case.bands_y.n * case.bands_z.n
    r = rect[upstream]
    a = areas[upstream]
    rect_area = np.bincount(r, weights=a, minlength=n_rect)

    def per_rect(column):  # area-weighted mean over each rectangle's triangles, per batch
        return np.stack([np.bincount(r, weights=row[upstream] * a, minlength=n_rect) / rect_area
                         for row in values[column]])

    mean, se = {}, {}
    for column, _, _ in LOADS:
        mean[column], se[column] = stats.batch_mean(per_rect(column), N_BATCHES)
    hits = np.stack([np.bincount(r, weights=row[upstream], minlength=n_rect)
                     for row in values["n"]]).mean(axis=0) * BATCH_STEPS
    keep = hits >= MIN_HITS

    by, bz = case.bands_y, case.bands_z
    dy, dz = (by.hi_m - by.lo_m) / by.n, (bz.hi_m - bz.lo_m) / bz.n
    iy, iz = np.divmod(np.arange(n_rect), bz.n)
    rect_lo = np.column_stack([by.lo_m + iy * dy, bz.lo_m + iz * dz])
    rect_hi = rect_lo + [dy, dz]
    started = time.perf_counter()
    reference = cai.plate_rectangle_averages(rect_lo, rect_hi, H, Tw, exit_flow)
    cai_seconds = time.perf_counter() - started

    totals, cai_totals = {}, {}
    for key, (_, _, column, cai_key, whole) in TOTALS.items():
        factor = 4.0 if whole else 1.0
        series = factor * (values[column][:, upstream] * a).sum(axis=1)
        totals[key] = stats.batch_mean(series, N_BATCHES)
        cai_totals[key] = float(factor * np.sum(reference[cai_key] * dy * dz))

    other = float(sum(row[~upstream].sum() for row in values["n"]) * BATCH_STEPS)
    return PlateResult(case, H, rect_lo, rect_hi, mean, se, hits, keep, reference, totals, cai_totals,
                       face_error, int(upstream.sum()), other, cai.injected_mass_rate(exit_flow),
                       cai_seconds)


def add_plate_rows(report: checking.Report, result: PlateResult, prefix: str = "") -> None:
    """Every compared row of the plate case; ``prefix`` labels a rerun (tutorial 07)."""
    case = result.case
    expected = 2 * case.bands_y.n * case.bands_z.n
    report.add(f"{prefix}upstream face x - H [m]", result.face_error, 0.0, f"< {FACE_TOLERANCE:g}",
               result.face_error < FACE_TOLERANCE)
    report.add(f"{prefix}upstream triangles after clip", result.n_upstream, expected, "exact",
               result.n_upstream == expected)
    report.add(f"{prefix}hits on back and side faces", result.other_hits, 0.0,
               "exact: collisionless gas cannot reach them", result.other_hits == 0.0)
    keep = result.keep
    for column, cai_key, label in LOADS:
        with np.errstate(divide="ignore", invalid="ignore"):  # SE = 0 gives inf: a FAIL, as it should
            z = (result.mean[column][keep] - result.cai[cai_key][keep]) / result.se[column][keep]
        checking.add_z_rows(report, f"{prefix}{label} vs Cai", z)
    for key, (label, unit, _, _, _) in TOTALS.items():
        value, se = result.totals[key]
        checking.add_z_row(report, f"{prefix}{label} [{unit}]", value, result.cai_totals[key], se,
                           len(TOTALS))


def check(run_dir: Path) -> checking.Report:
    result = analyse_plate(run_dir, HERE / "in.plate")
    report = checking.Report("Tutorial 05: a diffuse plate (Kn 100, z/D 25) against Cai's collisionless loads")
    add_plate_rows(report, result)
    mdot, _ = result.totals["mdot_inc"]
    report.note(f"{int(result.keep.sum())} of {result.keep.size} rectangles compared "
                f"(averaging >= {MIN_HITS} hits per batch); 'cells' in the z rows means rectangles")
    report.note(f"capture fraction (incident / injected mass rate): SPARTA {mdot / result.injected:.4f}, "
                f"Cai {result.cai_totals['mdot_inc'] / result.injected:.4f}")
    report.note(f"Cai rectangle averages took {result.cai_seconds:.1f} s")
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "05-plate"))
