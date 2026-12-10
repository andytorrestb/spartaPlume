"""Read SPARTA's log file statistics and its text dump files."""
from __future__ import annotations

import dataclasses
import glob
import re
from pathlib import Path

import numpy as np


class IncompleteRun(RuntimeError):
    """A run's output ends early: the run is still going, crashed, or was killed."""


def _numbers(line: str) -> list[float] | None:
    """The line's tokens as floats, or None if any token is not a number."""
    tokens = line.split()
    if not tokens:
        return None
    try:
        return [float(t) for t in tokens]
    except ValueError:
        return None


def read_log_stats(path, partial: bool = False) -> list[dict[str, np.ndarray]]:
    """One dict per ``run`` block of a SPARTA log, keyed by the stats header words.

    A header is the line right before the first numeric row, with as many words as
    the row has numbers. The block runs until its ``Loop time`` line; warnings and
    other non-numeric lines inside it are skipped.

    A log that ends inside a run, or holds no finished run, is incomplete. With
    ``partial`` it is read anyway: a last block without its ``Loop time`` line is kept
    with the rows it has, and a log with no stats at all gives an empty list (a killed
    or failed job's log, which a later job's segment has replaced).
    """
    blocks: list[dict[str, np.ndarray]] = []
    header: list[str] | None = None
    rows: list[list[float]] = []
    previous = ""
    for line in Path(path).read_text().splitlines():
        if header is not None:
            if line.startswith("Loop time"):
                blocks.append({h: np.array(col) for h, col in zip(header, zip(*rows))})
                header, rows = None, []
            else:
                values = _numbers(line)
                if values is not None and len(values) == len(header):
                    rows.append(values)
        else:
            values = _numbers(line)
            words = previous.split()
            if values is not None and words and len(words) == len(values) \
                    and _numbers(previous) is None:
                header, rows = words, [values]
        previous = line
    if header is not None:
        if partial:
            return blocks + [{h: np.array(col) for h, col in zip(header, zip(*rows))}]
        raise IncompleteRun(f"{path}: the last stats block has no 'Loop time' line, "
                            "so the run did not finish")
    if not blocks and not partial:
        raise IncompleteRun(f"{path}: no finished run (no stats block ending in 'Loop time')")
    return blocks


@dataclasses.dataclass(frozen=True)
class Snapshot:
    """One snapshot of a dump file."""

    step: int
    kind: str  # "ATOMS", "CELLS" or "SURFS"
    box: np.ndarray  # (3, 2): lo, hi per dimension
    columns: dict[str, np.ndarray]  # in file order


_INTEGER_COLUMNS = {"id", "type", "proc"}


def _column(name: str, text: np.ndarray) -> np.ndarray:
    if name in _INTEGER_COLUMNS:
        return text.astype(np.int64)  # 64-bit cell IDs lose digits as floats
    if name == "idstr":
        return text
    return text.astype(float)


def _read_dump_file(path: str) -> list[Snapshot]:
    lines = Path(path).read_text().splitlines()
    snaps = []
    i = 0
    try:
        while i < len(lines):
            if not lines[i].strip():
                i += 1
                continue
            if lines[i].strip() != "ITEM: TIMESTEP":
                raise IncompleteRun(f"{path}: expected 'ITEM: TIMESTEP' at line {i + 1}")
            step = int(lines[i + 1])
            kind = lines[i + 2].split()[-1]
            count = int(lines[i + 3])
            box = np.array([[float(v) for v in lines[i + 5 + d].split()[:2]] for d in range(3)])
            names = lines[i + 8].split()[2:]
            body = lines[i + 9:i + 9 + count]
            i += 9 + count
            if len(body) < count:
                raise IncompleteRun(f"{path}: the snapshot at step {step} has {len(body)} "
                                    f"of its {count} rows")
            rows = [row.split() for row in body]
            for k, fields in enumerate(rows):
                if len(fields) != len(names):  # a row cut off mid-line by a dump still being written
                    raise IncompleteRun(f"{path}: row {k + 1} of the snapshot at step {step} has "
                                        f"{len(fields)} of its {len(names)} fields")
            table = np.array(rows, dtype=str).reshape(count, len(names))
            columns = {name: _column(name, table[:, j]) for j, name in enumerate(names)}
            snaps.append(Snapshot(step=step, kind=kind, box=box, columns=columns))
    except IndexError:
        raise IncompleteRun(f"{path}: ends inside a snapshot header") from None
    return snaps


def read_dump(pattern: str) -> list[Snapshot]:
    """Every snapshot of every file matching the glob ``pattern``, sorted by step."""
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"no dump files match {pattern}")
    snaps = [snap for f in files for snap in _read_dump_file(f)]
    return sorted(snaps, key=lambda s: s.step)


def batches(snaps: list[Snapshot], after_step: int, n: int = 20) -> list[Snapshot]:
    """The snapshots written after ``after_step``, which must number exactly ``n``.

    A dump writes once at the step it is defined, before any averaging: that
    snapshot (at ``after_step``, the end of the fill) is all zeros and is not a batch.
    """
    kept = [s for s in snaps if s.step > after_step]
    if len(kept) != n:
        raise IncompleteRun(f"expected {n} batches after step {after_step}, found {len(kept)}")
    return kept


def triangles(snap: Snapshot) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centroids (M, 3), unit normals (M, 3) and areas (M,) from a ``dump surf`` snapshot.

    The normal is SPARTA's, (v2 - v1) x (v3 - v1), from the dumped corners.
    """
    c = snap.columns
    v = [np.column_stack([c[f"v{k}{a}"] for a in "xyz"]) for k in (1, 2, 3)]
    normal = np.cross(v[1] - v[0], v[2] - v[0])
    return (v[0] + v[1] + v[2]) / 3.0, normal / np.linalg.norm(normal, axis=1)[:, None], c["area"]


# --- Batches written by a run in several job segments (tutorial 08). Each segment
# names its outputs after the step it started on: <stem>.s<segment>.<step> for a dump,
# <stem>.s<segment>.txt for a fix ave/time file.

_SEGMENT_DUMP = re.compile(r"\.s(\d+)\.(\d+)$")
_SEGMENT_TEXT = re.compile(r"\.s(\d+)\.txt$")


def _pick_batches(items: list[tuple[int, int, str, object]], s0: int, b: int, n: int) -> list:
    """The batch payloads at s0 + b ... s0 + n*b, from (segment, step, source, payload) items.

    Everything at or before s0 is ignored, and so is each segment's own first step
    (a dump writes once where it is defined, before any averaging). A step off the
    batch grid is an error; a step written by several segments is taken from the
    latest one, which resumed from a restart and superseded what a killed job wrote.
    """
    chosen: dict[int, tuple[int, object]] = {}
    for seg, step, source, payload in items:
        if step <= s0 or step == seg:
            continue
        if (step - s0) % b:
            raise IncompleteRun(f"{source}: step {step} is not on the batch grid {s0} + k*{b}")
        if step not in chosen or seg > chosen[step][0]:
            chosen[step] = (seg, payload)
    wanted = [s0 + k * b for k in range(1, n + 1)]
    missing = [s for s in wanted if s not in chosen]
    if missing:
        raise IncompleteRun(f"no batch at step {missing[0]} ({len(chosen)} of {n} batches "
                            f"of {b} steps after step {s0})")
    extra = sorted(set(chosen) - set(wanted))
    if extra:
        raise IncompleteRun(f"a batch at step {extra[0]}, after the last of {n} batches")
    return [chosen[s][1] for s in wanted]


def sampled_batches(run_dir, stem: str, s0: int, b: int, n: int) -> list[Snapshot]:
    """The n batch snapshots of a segmented run's ``<stem>.s<seg>.<step>`` dumps, in step order."""
    items = []
    for path in sorted(Path(run_dir).glob(f"{stem}.s*.*")):
        match = _SEGMENT_DUMP.search(path.name)
        if match is None or not path.name.startswith(f"{stem}.s"):
            continue
        for snap in _read_dump_file(str(path)):
            items.append((int(match.group(1)), snap.step, path.name, snap))
    return _pick_batches(items, s0, b, n)


def sampled_rows(run_dir, stem: str, s0: int, b: int, n: int) -> np.ndarray:
    """The n batch rows of a segmented run's ``<stem>.s<seg>.txt`` (fix ave/time) files.

    Returns an (n, columns) array, without the step column.
    """
    items = []
    for path in sorted(Path(run_dir).glob(f"{stem}.s*.txt")):
        match = _SEGMENT_TEXT.search(path.name)
        if match is None:
            continue
        for line in path.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            values = _numbers(line)
            if values is None or len(values) < 2:
                raise IncompleteRun(f"{path.name}: unreadable row {line!r}")
            items.append((int(match.group(1)), int(values[0]), path.name, values[1:]))
    rows = _pick_batches(items, s0, b, n)
    if len({len(r) for r in rows}) != 1:
        raise IncompleteRun(f"{stem}: the batch rows do not all have the same columns")
    return np.array(rows, dtype=float)
