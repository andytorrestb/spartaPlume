"""The study's resolution rule (spec section 7.4) and step limits, from cell data alone.

Tutorial 07 adapts the grid with SPARTA's own computes. This module computes the same
targets and limits independently, from the dumped cell corners and flow fields, so the
check can tell whether the adapted grid meets the rule:

    target = min( lambda / 3,  max( r / 20, 10 mm ),  0.08 m on the plate's face )

- **lambda / 3**: the DSMC collision criterion. ``lambda`` is SPARTA's local mean free
  path; an empty cell reports 1e20, which never binds. It counts only in cells that
  averaged at least ``LAMBDA_MIN_COUNT`` particles per step (``trusted_lambda``): a cell
  that saw one molecule has a "temperature" of roundoff, ~1e-14 K, and since lambda
  grows as T^(omega - 1/2) its lambda collapses towards 0.
- **r / 20**: the gradient term, with r the cell centre's distance from the exit centre.
  Its 10 mm floor applies to this term only, never to the lambda term.
- **0.08 m on the face**: cells that straddle the plate's upstream face (x = H) inside
  its quarter are held to uniGasFoam's plate-face size.

A cell's size is the mean of its three edge lengths, as ``compute lambda/grid`` uses
for ``knall``.
"""
from __future__ import annotations

import dataclasses

import numpy as np

from spartaplume import params
from spartaplume.cai import BOLTZMANN


@dataclasses.dataclass(frozen=True)
class Rule:
    lambda_divisor: float
    radius_divisor: float
    floor_m: float
    face_m: float


RULE = Rule(3.0, 20.0, 0.01, 0.08)
LAMBDA_MIN_COUNT = 1.0  # particles per step, averaged over the window, for lambda to count
BIG = 1.0e20            # SPARTA's lambda for an empty cell


def trusted_lambda(lam: np.ndarray, count: np.ndarray, min_count: float = LAMBDA_MIN_COUNT) -> np.ndarray:
    """``lam`` where the cell averaged at least ``min_count`` particles per step, else ``BIG``."""
    return np.where(np.asarray(count, dtype=float) >= min_count, np.asarray(lam, dtype=float), BIG)


def collisional_lambda(lam: np.ndarray, lam_ref: np.ndarray, count: np.ndarray,
                       min_count: float = LAMBDA_MIN_COUNT) -> np.ndarray:
    """The lambda that decides whether a cell is collisional (lambda < r/2).

    ``lam`` where the cell averaged at least ``min_count`` particles per step. Elsewhere
    trusted_lambda sets SPARTA's lambda aside, but the cell may still be dense: ``lam_ref``,
    lambda from the density alone at the gas's reference temperature, decides there.
    """
    return np.where(np.asarray(count, dtype=float) >= min_count, np.asarray(lam, dtype=float),
                    np.asarray(lam_ref, dtype=float))


def cell_size(lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """The mean of each cell's three edge lengths [m]."""
    return np.mean(np.asarray(hi, dtype=float) - np.asarray(lo, dtype=float), axis=1)


def target_size(lo: np.ndarray, hi: np.ndarray, lam: np.ndarray, plate: params.Plate | None,
                rule: Rule = RULE) -> np.ndarray:
    """Each cell's target size [m] under ``rule``."""
    lo = np.asarray(lo, dtype=float)
    hi = np.asarray(hi, dtype=float)
    r = np.linalg.norm((lo + hi) / 2, axis=1)
    geometric = np.maximum(r / rule.radius_divisor, rule.floor_m)
    face = np.full(len(lo), np.inf)
    if plate is not None:
        on_face = ((lo[:, 0] <= plate.standoff_m) & (plate.standoff_m <= hi[:, 0])
                   & (lo[:, 1] <= plate.size_y_m / 2) & (lo[:, 2] <= plate.size_z_m / 2))
        face[on_face] = rule.face_m
    return np.minimum(np.minimum(np.asarray(lam, dtype=float) / rule.lambda_divisor, geometric), face)


def level(idstr: np.ndarray) -> np.ndarray:
    """Each cell's refinement level from its SPARTA id string: ``create_grid`` cells are 1."""
    return np.char.count(np.asarray(idstr, dtype=str), "-") + 1


def step_limits(dt: float, lo: np.ndarray, hi: np.ndarray, tau: np.ndarray, temp: np.ndarray,
                usq: np.ndarray, vsq: np.ndarray, wsq: np.ndarray,
                mass_kg: float) -> tuple[np.ndarray, np.ndarray]:
    """``(dt / tau, dt / transit)`` per cell, as ``compute dt/grid`` with a transit fraction of 1.

    The transit time is the shortest over the three axes of the edge length divided by
    the mean speed along that axis, ``sqrt(<v_k^2>)``, or by the most probable thermal
    speed ``sqrt(2kT/m)``, whichever is faster.
    """
    d = np.asarray(hi, dtype=float) - np.asarray(lo, dtype=float)
    # A near-empty cell's temperature can be a roundoff negative (-1e-14 K): read it as 0.
    thermal = np.sqrt(2.0 * BOLTZMANN * np.maximum(np.asarray(temp, dtype=float), 0.0) / mass_kg)
    speed = np.sqrt(np.column_stack([usq, vsq, wsq]).astype(float))
    fastest = np.maximum(speed, thermal[:, None])
    with np.errstate(divide="ignore"):
        transit = np.min(d / fastest, axis=1)
        return dt / np.asarray(tau, dtype=float), dt / transit


# --- The particle weight of the full-resolution runs (tutorial 08)

#: particles in the finest exit cell: twice the rule's 10 per collisional cell (spec
#: section 7.4), because the cells at the disk's edge are only partly inside it
EXIT_PARTICLES = 20.0


def exit_level(lam0_m: float, background_m: float, rule: Rule = RULE) -> int:
    """The level of the cells the rule asks for at the exit.

    The smallest L >= 1 with ``background_m / 2**(L-1) <= min(lam0 / lambda_divisor, floor)``.
    On the exit disk r <= 0.1 m, so r / radius_divisor is under the floor and the floor
    sets the geometric term.
    """
    target = min(lam0_m / rule.lambda_divisor, rule.floor_m)
    level = 1
    while background_m / 2 ** (level - 1) > target:
        level += 1
    return level


def exit_fnum(n0: float, lam0_m: float, edges_m, rule: Rule = RULE,
              per_cell: float = EXIT_PARTICLES) -> float:
    """The weight that puts ``per_cell`` particles at density n0 in a finest exit cell.

    ``edges_m`` are the background cell's three edges; the exit cell is that cell
    divided ``exit_level - 1`` times into eight.
    """
    edges = np.asarray(edges_m, dtype=float)
    level = exit_level(lam0_m, float(edges.mean()), rule)
    return n0 * float(np.prod(edges)) / 8.0 ** (level - 1) / per_cell
