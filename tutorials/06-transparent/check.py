#!/usr/bin/env python3
"""Tutorial 06 check: transparent probes in the free twin measure Cai's plume.

As in tutorial 05, ``clip`` renumbers the elements, so each one is identified by its
dumped corners (``classify_probes``): which probe, which way it tallies, which theta bin.
"""
from __future__ import annotations

import dataclasses
import sys
import time
from pathlib import Path

import numpy as np

from spartaplume import cai, checking, inputs, params, readers, stats

HERE = Path(__file__).resolve().parent
FILL = 600            # steps before sampling starts (in.free)
BATCH_STEPS = 100     # fix ave/surf ... 1 100 100
N_BATCHES = 20
MIN_CROSSINGS = 100   # a theta bin is compared if it averages this many crossings per batch
PLANE_TOLERANCE = 1e-9  # m
RADIUS_TOLERANCE = 0.01  # relative: a flat triangle's centroid sits just inside its sphere
LEVELS = (0.5, 0.9)   # theta50 and theta90


@dataclasses.dataclass
class FreeResult:
    case: params.Case
    edges: np.ndarray                  # theta bin edges [deg]
    omega: np.ndarray                  # solid angle of each bin [sr]
    mean: dict[float, np.ndarray]      # R -> dm/dOmega per bin, whole plume [kg/(s sr)]
    se: dict[float, np.ndarray]
    crossings: dict[float, np.ndarray]  # R -> mean crossings per batch per bin (quarter)
    keep: dict[float, np.ndarray]
    cai: dict[float, np.ndarray]       # R -> Cai's bin-averaged dm/dOmega
    theta: dict[tuple[float, float], tuple[float, float, float]]  # (R, level) -> (mean, SE, Cai)
    totals: dict[str, tuple[float, float]]
    cai_totals: dict[str, float]
    inward_crossings: float            # all spheres, all batches
    backward_crossings: float          # the plane, all batches
    injected: float                    # Cai's injected mass rate, whole exit [kg/s]
    cai_seconds: float


def classify_probes(centroids: np.ndarray, normals: np.ndarray, case: params.Case):
    """Each element's ``(kind, radius_index, theta_bin)``, from geometry only.

    ``kind`` is ``"out"`` / ``"in"`` for a sphere element that tallies outward / inward
    crossings (normal towards / away from the exit centre), ``"fwd"`` / ``"bwd"`` for a
    plane element tallying +x / -x crossings, and ``""`` for anything else.
    ``radius_index`` and ``theta_bin`` are -1 for the plane.
    """
    n = len(centroids)
    kind = np.full(n, "", dtype="<U3")
    radius_index = np.full(n, -1)
    theta_bin = np.full(n, -1)
    x = centroids[:, 0]
    plane = np.zeros(n, dtype=bool)
    for p in case.planes:
        plane |= (np.abs(x - p.x_m) < PLANE_TOLERANCE) & (np.abs(normals[:, 0]) > 0.5)
    kind[plane & (normals[:, 0] < 0)] = "fwd"
    kind[plane & (normals[:, 0] > 0)] = "bwd"

    radii = np.asarray(case.sphere_radii_m)
    rad = np.linalg.norm(centroids, axis=1)
    nearest = np.argmin(np.abs(rad[:, None] - radii[None, :]), axis=1)
    sphere = ~plane & (np.abs(rad - radii[nearest]) < RADIUS_TOLERANCE * radii[nearest])
    towards_exit = np.einsum("ij,ij->i", normals, centroids) < 0
    kind[sphere & towards_exit] = "out"
    kind[sphere & ~towards_exit] = "in"
    radius_index[sphere] = nearest[sphere]
    width = case.theta_max_deg / case.n_theta_bins
    theta = np.degrees(np.arccos(np.clip(x[sphere] / rad[sphere], -1.0, 1.0)))
    theta_bin[sphere] = np.minimum(np.floor(theta / width).astype(int), case.n_theta_bins - 1)
    return kind, radius_index, theta_bin


def _angle(edges: np.ndarray, per_bin: np.ndarray, level: float) -> float:
    """The angle where the cumulative flow reaches ``level`` (as plumetools' _interp_angle)."""
    cumulative = np.concatenate([[0.0], np.cumsum(per_bin)])
    if cumulative[-1] <= 0:
        return np.nan
    return float(np.interp(level, cumulative / cumulative[-1], edges))


def _ordered_batches(run_dir: Path) -> list[readers.Snapshot]:
    snaps = readers.batches(readers.read_dump(str(run_dir / "dump.probe.*")), FILL, N_BATCHES)
    out = []
    for snap in snaps:
        order = np.argsort(snap.columns["id"])
        out.append(dataclasses.replace(snap, columns={k: v[order] for k, v in snap.columns.items()}))
    ids = out[0].columns["id"]
    if any(not np.array_equal(s.columns["id"], ids) for s in out):
        raise readers.IncompleteRun(f"{run_dir}: the batch snapshots do not hold the same elements")
    return out


def analyse_free(run_dir: Path, input_path: Path) -> FreeResult:
    var = inputs.read_variables(input_path)
    case = params.load_case(inputs.read_strings(input_path)["case"])
    study = params.load_study()
    n0, T0, S0, D = (float(var[k]) for k in ("n0", "T0", "S0", "D"))
    exit_flow = cai.exit_flow(n0, T0, S0, D, study.gas.mass_kg)
    injected = cai.injected_mass_rate(exit_flow)

    snaps = _ordered_batches(run_dir)
    centroids, normals, _ = readers.triangles(snaps[0])
    kind, radius_index, theta_bin = classify_probes(centroids, normals, case)
    if np.any(kind == ""):
        raise ValueError(f"{np.sum(kind == '')} probe elements are on no sphere and not on the plane")
    count = np.stack([s.columns["f_ave[1]"] for s in snaps])   # crossings per step, (20, M)
    flow = np.stack([s.columns["f_ave[2]"] for s in snaps])    # kg/s, (20, M)

    edges = np.linspace(0.0, case.theta_max_deg, case.n_theta_bins + 1)
    omega = 2 * np.pi * (np.cos(np.radians(edges[:-1])) - np.cos(np.radians(edges[1:])))
    nb = case.n_theta_bins
    mean, se, crossings, keep, reference, theta = {}, {}, {}, {}, {}, {}
    totals, cai_totals = {}, {}
    started = time.perf_counter()
    for i, R in enumerate(case.sphere_radii_m):
        sel = (kind == "out") & (radius_index == i)
        per_bin = 4.0 * np.stack([np.bincount(theta_bin[sel], weights=row[sel], minlength=nb)
                                  for row in flow])                  # whole plume, kg/s per bin
        mean[R], se[R] = stats.batch_mean(per_bin / omega, N_BATCHES)
        crossings[R] = np.stack([np.bincount(theta_bin[sel], weights=row[sel], minlength=nb)
                                 for row in count]).mean(axis=0) * BATCH_STEPS
        keep[R] = crossings[R] >= MIN_CROSSINGS
        reference[R] = cai.angular_mass_flow(R, edges, exit_flow)
        totals[f"mdot_out_R{R:g}"] = stats.batch_mean(per_bin.sum(axis=1), N_BATCHES)
        cai_totals[f"mdot_out_R{R:g}"] = injected
        for level in LEVELS:
            batch = np.array([_angle(edges, row, level) for row in per_bin])
            m, s = stats.batch_mean(batch, N_BATCHES)
            theta[(R, level)] = (m, s, _angle(edges, reference[R] * omega, level))

    # The virtual plate: Cai's mass flux averaged over the same band rectangles as tutorial
    # 05's plate. The wall temperature does not enter the incident mass flux.
    plane = case.planes[0]
    by, bz = case.bands_y, case.bands_z
    dy, dz = (by.hi_m - by.lo_m) / by.n, (bz.hi_m - bz.lo_m) / bz.n
    iy, iz = np.divmod(np.arange(by.n * bz.n), bz.n)
    lo = np.column_stack([by.lo_m + iy * dy, bz.lo_m + iz * dz])
    plane_cai = cai.plate_rectangle_averages(lo, lo + [dy, dz], plane.x_m, T0, exit_flow)
    cai_totals["capture"] = float(4.0 * np.sum(plane_cai["mass_flux"]) * dy * dz / injected)
    totals["capture"] = stats.batch_mean(4.0 * flow[:, kind == "fwd"].sum(axis=1) / injected, N_BATCHES)
    cai_seconds = time.perf_counter() - started

    return FreeResult(case, edges, omega, mean, se, crossings, keep, reference, theta, totals, cai_totals,
                      float(count[:, kind == "in"].sum() * BATCH_STEPS),
                      float(count[:, kind == "bwd"].sum() * BATCH_STEPS), injected, cai_seconds)


def add_free_rows(report: checking.Report, result: FreeResult, prefix: str = "") -> None:
    """Every compared row of the free twin; ``prefix`` labels a rerun (tutorial 07)."""
    report.add(f"{prefix}inward crossings, all spheres", result.inward_crossings, 0.0,
               "exact: every molecule crosses each sphere once, outward", result.inward_crossings == 0)
    report.add(f"{prefix}backward crossings, virtual plate", result.backward_crossings, 0.0,
               "exact: every molecule has v_x > 0", result.backward_crossings == 0)
    radii = result.case.sphere_radii_m
    for R in radii:
        key = f"mdot_out_R{R:g}"
        value, se = result.totals[key]
        checking.add_z_row(report, f"{prefix}outward mass rate, R = {R:g} m [kg/s]", value,
                           result.cai_totals[key], se, len(radii))
    for R in radii:
        k = result.keep[R]
        z = (result.mean[R][k] - result.cai[R][k]) / result.se[R][k]
        checking.add_z_rows(report, f"{prefix}dm/dOmega, R = {R:g} m, vs Cai", z)
    for R in radii:
        for level in LEVELS:
            m, s, ref = result.theta[(R, level)]
            checking.add_z_row(report, f"{prefix}theta{round(100 * level)}, R = {R:g} m [deg]", m, ref, s,
                               len(radii) * len(LEVELS))
    value, se = result.totals["capture"]
    checking.add_z_row(report, f"{prefix}capture fraction, virtual plate", value,
                       result.cai_totals["capture"], se, 1)


def check(run_dir: Path) -> checking.Report:
    result = analyse_free(run_dir, HERE / "in.free")
    report = checking.Report("Tutorial 06: transparent probes in the free twin (Kn 100) against Cai")
    add_free_rows(report, result)
    compared = ", ".join(f"{int(result.keep[R].sum())} at R = {R:g} m" for R in result.case.sphere_radii_m)
    report.note(f"theta bins compared (averaging >= {MIN_CROSSINGS} crossings per batch): {compared}; "
                "'cells' in the z rows means theta bins")
    report.note(f"Cai's injected mass rate {result.injected:.6g} kg/s; Cai took {result.cai_seconds:.1f} s")
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "06-transparent"))
