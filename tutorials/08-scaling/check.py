#!/usr/bin/env python3
"""Tutorial 08 check: the four pilots, each run as segments that resume from restarts.

For every case (``$RUNS_DIR/08-scaling/<case>/``):

- **The grid.** Tutorial 07's rows, redone on the grid as sampling ended
  (``dump.grid.<S_end>``), plus: no cell at ``maxlevel`` is still larger than its target.
- **The restarts.** Each resumed segment starts with exactly the particles the one
  before it wrote; over the sampling window Np changed by exactly the particles
  inserted minus those that left; every segment collided particles (a restart does not
  carry the collision model, so a segment that forgot it would show none).
- **Stationarity.** Each batch series' second half against its first.
- **Cost.** Throughput, core-hours and memory, as notes: on the laptop they only
  exercise the code; the cluster's runs are what count.

A smoke run (``mode smoke`` in run.vars, the laptop's coarsened copy) cannot meet the
rows that need full resolution or a steady state, so it reports them as notes.
"""
from __future__ import annotations

import dataclasses
import sys
from pathlib import Path

import numpy as np

from spartaplume import amr, checking, cost, inputs, params, readers, stats

HERE = Path(__file__).resolve().parent
CASES = ("Kn100_zD25", "Kn100_free", "Kn0p1_zD25", "Kn0p1_free")
#: spec section 7.5, option 1: the particle-steps of the Kn 0.01 plate run, low and high
KN001_PARTICLE_STEPS = (1.9e14, 3.7e14)
PROJECTION_CASE = "Kn0p1_zD25"
PROJECTION_RANKS = 384
RATE_LINE = 1.0e6             # spec section 7.5: particle-moves per core-second
#: the sphere whose outward flow the free twins' stationarity follows [m]
FREE_SPHERE_M = 4.0

T05 = checking.tutorial_module("05-plate")
T06 = checking.tutorial_module("06-transparent")
T07 = checking.tutorial_module("07-amr")


@dataclasses.dataclass
class Segment:
    log: str                              # e.g. "log.seg02"
    blocks: list[dict[str, np.ndarray]]   # one per run, as read_log_stats gives them
    loops: list[cost.Loop]                # paired one to one with blocks
    memory_mb: float

    @property
    def first_step(self) -> int:
        return int(self.blocks[0]["Step"][0])


@dataclasses.dataclass
class CaseResult:
    name: str
    kind: str                             # "plate" or "free"
    mode: str                             # "full" or "smoke"
    n_batches: int
    B: int
    S_start: int
    S_end: int
    t_startup_end: float
    segments: list[Segment]
    grid: object                          # tutorial 07's GridResult
    capped: int                           # cells at maxlevel still larger than their target
    resume_steps: list[int]
    resume_gaps: list[int]                # Np read at each resume minus Np written there
    np_change: int                        # Np(S_end) - Np(S_start)
    net_flow: int                         # sum over batches of round(net * B)
    silent: list[str]                     # segments whose stats rows sum to zero ncoll
    series: dict[str, np.ndarray]         # stationarity series, one value per batch
    history: tuple[np.ndarray, np.ndarray, np.ndarray]  # (step, time, Np) of every stats row
    rate_startup: float
    rate_sampling: float
    core_hours: float
    memory_mb: float

    @property
    def resumes_in_startup(self) -> int:
        return sum(step < self.S_start for step in self.resume_steps)

    @property
    def resumes_in_sampling(self) -> int:
        return sum(step >= self.S_start for step in self.resume_steps)


def _require(path: Path) -> Path:
    if not path.exists():
        raise readers.IncompleteRun(f"{path} is missing")
    return path


def read_segments(case_dir: Path) -> list[Segment]:
    """Every log.seg* of a case, in order, each run's stats paired with its Loop line."""
    logs = sorted(case_dir.glob("log.seg*"))
    if not logs:
        raise readers.IncompleteRun(f"{case_dir}: no log.seg* file")
    segments = []
    for log in logs:
        blocks, loops = readers.read_log_stats(log), cost.read_loops(log)
        if not blocks or len(blocks) != len(loops):
            raise readers.IncompleteRun(f"{log}: {len(blocks)} stats blocks but {len(loops)} 'Loop time' lines")
        for block, loop in zip(blocks, loops):
            if int(block["Step"][-1] - block["Step"][0]) != loop.steps:
                raise readers.IncompleteRun(f"{log}: a run of {loop.steps} steps printed stats from step "
                                            f"{int(block['Step'][0])} to {int(block['Step'][-1])}")
        segments.append(Segment(log.name, blocks, loops, cost.read_memory(log)))
    return segments


def rows_by_step(segments: list[Segment]) -> dict[int, dict[str, float]]:
    """Every stats row by its step; a step printed more than once keeps its latest row."""
    rows: dict[int, dict[str, float]] = {}
    for seg in segments:
        for block in seg.blocks:
            for k, step in enumerate(block["Step"]):
                rows[int(step)] = {name: float(col[k]) for name, col in block.items()}
    return rows


def resume_gaps(segments: list[Segment]) -> tuple[list[int], list[int]]:
    """Each resume's step, and the particles it read minus those the segment before held there."""
    steps, gaps = [], []
    for before, after in zip(segments, segments[1:]):
        step = after.first_step
        written = [float(b["Np"][k]) for b in before.blocks for k in np.flatnonzero(b["Step"] == step)]
        if not written:
            raise readers.IncompleteRun(f"{before.log} has no stats row at step {step}, "
                                        f"where {after.log} resumed")
        steps.append(step)
        gaps.append(int(round(float(after.blocks[0]["Np"][0]) - written[-1])))
    return steps, gaps


def batch_series(case_dir: Path, case: params.Case, kind: str, s_start: int, b: int, n: int,
                 rows: dict[int, dict[str, float]]) -> dict[str, np.ndarray]:
    """The stationarity series: one whole-plate (or whole-plume) total per batch, and Np."""
    out: dict[str, list[float]] = {}
    if kind == "plate":
        name = {col: f"f_ave[{k}]" for k, col in enumerate(T05.COLUMNS, 1)}
        labels = {"F_x [N]": "press", "Q [W]": "ke", "mdot_inc [kg/s]": "mflux_incident"}
        for snap in readers.sampled_batches(case_dir, "dump.plate", s_start, b, n):
            centroids, normals, areas = readers.triangles(snap)
            up = T05.classify_rectangles(centroids, normals, case) >= 0
            for label, col in labels.items():
                out.setdefault(label, []).append(4.0 * float(np.sum(snap.columns[name[col]][up] * areas[up])))
    else:
        sphere = list(case.sphere_radii_m).index(FREE_SPHERE_M)
        for snap in readers.sampled_batches(case_dir, "dump.probe", s_start, b, n):
            centroids, normals, _ = readers.triangles(snap)
            kind_, radius, _ = T06.classify_probes(centroids, normals, case)
            flow = snap.columns["f_ave[2]"]
            out.setdefault(f"outward flow, {FREE_SPHERE_M:g} m sphere [kg/s]", []).append(
                4.0 * float(flow[(kind_ == "out") & (radius == sphere)].sum()))
            out.setdefault("forward flow, plane [kg/s]", []).append(4.0 * float(flow[kind_ == "fwd"].sum()))
    ends = [s_start + k * b for k in range(1, n + 1)]
    missing = [s for s in ends if s not in rows]
    if missing:
        raise readers.IncompleteRun(f"{case_dir}: no stats row at step {missing[0]}, a batch end")
    out["Np"] = [rows[s]["Np"] for s in ends]
    return {k: np.array(v) for k, v in out.items()}


def analyse_case(case_dir: Path) -> CaseResult:
    case_dir = _require(case_dir)
    for name in ("finished", "legs.in", "run.vars"):
        _require(case_dir / name)
    inputs_found = sorted(case_dir.glob("in.*"))
    if len(inputs_found) != 1:
        raise readers.IncompleteRun(f"{case_dir}: expected one in.* file, found {len(inputs_found)}")
    case = params.load_case(inputs.read_strings(inputs_found[0])["case"])
    kind = "plate" if case.plate is not None else "free"
    body = inputs.read_variables(_require(case_dir / f"{kind}.body"))
    run_vars = {**inputs.read_variables(case_dir / "run.vars"), **inputs.read_strings(case_dir / "run.vars")}
    legs = inputs.read_variables(case_dir / "legs.in")
    mode = run_vars["mode"]
    n, b, s_start = int(float(run_vars["n_batches"])), int(float(legs["B"])), int(float(legs["S_start"]))
    s_end = s_start + n * b

    segments = read_segments(case_dir)
    rows = rows_by_step(segments)
    for step in (s_start, s_end):
        if step not in rows:
            raise readers.IncompleteRun(f"{case_dir}: no stats row at step {step}")
    sampled = [s for s in sorted(rows) if s >= s_start]

    rule = amr.Rule(*(float(body[k]) for k in ("lam_div", "r_div", "floor", "face_m")))
    maxlevel = int(float(run_vars["maxlevel"]))
    snap = readers.read_dump(str(_require(case_dir / f"dump.grid.{s_end}")))[-1]
    grid = T07.grid_from_columns(rule, maxlevel, float(body["lam_n"]), case.plate, rows[s_end]["Dt"],
                                 np.array([rows[s]["Ngrid"] for s in sampled]), snap.columns)
    capped = int(np.sum((grid.ratio > 1.0) & (grid.level >= grid.maxlevel)))

    steps, gaps = resume_gaps(segments)
    flows = readers.sampled_rows(case_dir, "flows", s_start, b, n)       # columns: inj, out, net
    net_flow = int(sum(round(net * b) for net in flows[:, 2]))
    silent = [seg.log for seg in segments if sum(float(blk["Ncoll"].sum()) for blk in seg.blocks) == 0]

    startup = [lp for seg in segments for blk, lp in zip(seg.blocks, seg.loops) if blk["Step"][0] < s_start]
    sampling = [lp for seg in segments for blk, lp in zip(seg.blocks, seg.loops) if blk["Step"][0] >= s_start]
    loops = startup + sampling
    order = sorted(rows)
    return CaseResult(
        name=case_dir.name, kind=kind, mode=mode, n_batches=n, B=b, S_start=s_start, S_end=s_end,
        t_startup_end=float(legs["t_startup_end"]), segments=segments, grid=grid, capped=capped,
        resume_steps=steps, resume_gaps=gaps,
        np_change=int(round(rows[s_end]["Np"] - rows[s_start]["Np"])), net_flow=net_flow, silent=silent,
        series=batch_series(case_dir, case, kind, s_start, b, n, rows),
        history=(np.array(order), np.array([rows[s]["Time"] for s in order]),
                 np.array([rows[s]["Np"] for s in order])),
        rate_startup=cost.throughput(startup), rate_sampling=cost.throughput(sampling),
        core_hours=sum(lp.seconds * lp.procs for lp in loops) / 3600.0,
        memory_mb=max(seg.memory_mb for seg in segments))


def add_case_rows(report: checking.Report, r: CaseResult, z_limit: float) -> None:
    p = f"{r.name}: "
    T07.add_grid_rows(report, r.grid, prefix=p)
    report.add(f"{p}cells at maxlevel still larger than their target", r.capped, 0, "exact", r.capped == 0)
    if r.resume_gaps:
        worst = max(abs(g) for g in r.resume_gaps)
        report.add(f"{p}particles read at each resume minus particles written there", worst, 0,
                   f"exact ({len(r.resume_gaps)} resumes)", worst == 0)
    report.add(f"{p}Np(S_end) - Np(S_start) vs inserted - left", r.np_change, r.net_flow,
               "exact", r.np_change == r.net_flow)
    report.add(f"{p}segments whose stats rows sum to zero ncoll", len(r.silent), 0,
               "exact: a resumed segment that lost collide shows none", not r.silent)
    for label, series in r.series.items():
        z = stats.halves_z(series)
        report.add(f"{p}stationarity z, {label}", z, 0.0, f"|z| <= {z_limit:.2f}", abs(z) <= z_limit)
    if r.mode == "smoke":
        both = min(r.resumes_in_startup, r.resumes_in_sampling)
        report.add(f"{p}resumes in startup and in sampling (the fewer)", both, 1, ">= 1", both >= 1)


def add_case_notes(report: checking.Report, r: CaseResult) -> None:
    p = f"{r.name}: "
    starts = ", ".join(f"{s.log} from step {s.first_step}" for s in r.segments)
    report.note(f"{p}{r.mode} run in {len(r.segments)} segments ({starts}); {r.n_batches} batches "
                f"of {r.B} steps from step {r.S_start} to {r.S_end}")
    T07.grid_notes(report, r.grid, prefix=p)
    report.note(f"{p}throughput {r.rate_startup:.3g} particle-moves per core-second in startup, "
                f"{r.rate_sampling:.3g} in sampling: {'above' if r.rate_sampling >= RATE_LINE else 'below'} "
                f"section 7.5's line of {RATE_LINE:.0e}")
    report.note(f"{p}{r.core_hours:.3g} core-hours; at most {r.memory_mb:.4g} MB on one rank")
    if r.name == PROJECTION_CASE:
        for steps in KN001_PARTICLE_STEPS:
            hours = cost.core_hours(steps, r.rate_sampling)
            report.note(f"{p}Kn 0.01 option 1 at {steps:.2g} particle-steps and this rate: "
                        f"{hours:.3g} core-hours, {hours / PROJECTION_RANKS / 24:.3g} days on "
                        f"{PROJECTION_RANKS} ranks")


def check(run_dir: Path) -> checking.Report:
    results = [analyse_case(run_dir / name) for name in CASES]
    report = checking.Report("Tutorial 08: the pilots resume exactly, sample one grid, "
                             "reach a steady state, and what they cost")
    n_series = sum(len(r.series) for r in results)
    for r in results:
        even = r.n_batches - r.n_batches % 2
        add_case_rows(report, r, checking.max_z_limit(n_series, dof=even - 2))
    for r in results:
        add_case_notes(report, r)
    for r in results:
        if r.mode == "smoke":
            reason = f"smoke run (maxlevel {r.grid.maxlevel}, {r.n_batches} batches)"
            for prefix in ("collisional cells", "cells at maxlevel", "stationarity z"):
                report.demote(f"{r.name}: {prefix}", reason)
    if any(r.mode == "smoke" for r in results):
        report.note("smoke runs only exercise this check and the cost notes: the cluster's runs are "
                    "what count")
    return report


if __name__ == "__main__":
    sys.exit(checking.main_for(check, "08-scaling"))
