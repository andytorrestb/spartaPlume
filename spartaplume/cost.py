"""What a SPARTA run cost, from its log: time, particle moves, memory, scaling.

SPARTA ends every ``run`` with a "Loop time of X on P procs for N steps with M
particles" line and, a few lines later, "Particle moves = N". Together they give the
throughput that sizes every later run: particle-moves per core-second.
"""
from __future__ import annotations

import dataclasses
import re
from pathlib import Path

from spartaplume.readers import IncompleteRun

_LOOP = re.compile(r"^Loop time of (\S+) on (\d+) procs for (\d+) steps with (\d+) particles")
_MOVES = re.compile(r"^Particle moves\s+=\s+(\d+)")
_TOTAL = re.compile(r"^\s*total\s+\(ave,min,max\)\s+=\s+(\S+)\s+(\S+)\s+(\S+)")


@dataclasses.dataclass(frozen=True)
class Loop:
    """One ``run`` of a log: its wall time, ranks, steps, final particle count and moves."""

    seconds: float
    procs: int
    steps: int
    particles: int
    moves: int


def read_loops(path) -> list[Loop]:
    """Every run of the log, in order, zero-step runs included."""
    loops: list[Loop] = []
    pending: tuple[float, int, int, int] | None = None
    for line in Path(path).read_text().splitlines():
        loop = _LOOP.match(line)
        if loop:
            if pending is not None:
                raise IncompleteRun(f"{path}: a 'Loop time' line has no 'Particle moves' line")
            pending = (float(loop[1]), int(loop[2]), int(loop[3]), int(loop[4]))
            continue
        moves = _MOVES.match(line)
        if moves and pending is not None:
            loops.append(Loop(*pending, int(moves[1])))
            pending = None
    if pending is not None:
        raise IncompleteRun(f"{path}: the last 'Loop time' line has no 'Particle moves' line")
    return loops


def read_memory(path) -> float:
    """The largest memory any rank held in any run of the log [MB]."""
    peaks = [float(m[3]) for m in map(_TOTAL.match, Path(path).read_text().splitlines()) if m]
    if not peaks:
        raise IncompleteRun(f"{path}: no 'Memory usage per proc' block")
    return max(peaks)


def throughput(loops: list[Loop]) -> float:
    """Particle-moves per core-second over the runs that took steps."""
    timed = [lp for lp in loops if lp.steps > 0]
    if not timed:
        raise ValueError("no run with steps to time")
    return sum(lp.moves for lp in timed) / sum(lp.seconds * lp.procs for lp in timed)


def core_hours(particle_steps: float, rate: float) -> float:
    """Core-hours for ``particle_steps`` at ``rate`` particle-moves per core-second."""
    return particle_steps / rate / 3600.0


@dataclasses.dataclass(frozen=True)
class ScalingRow:
    procs: int
    rate: float        # particle-moves per core-second
    speedup: float     # against the fewest ranks measured
    efficiency: float  # speedup per added rank: 1 is perfect scaling


def scaling_table(rates: dict[int, float]) -> list[ScalingRow]:
    """Strong scaling from per-core rates measured on the same problem at several rank counts."""
    p0 = min(rates)
    base = rates[p0] * p0
    rows = []
    for p in sorted(rates):
        speedup = rates[p] * p / base
        rows.append(ScalingRow(p, rates[p], speedup, speedup * p0 / p))
    return rows
