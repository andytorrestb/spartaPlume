"""The study's resolution rule (spec section 7.4) and step limits, from cell data alone.

Tutorial 07 adapts the grid with SPARTA's own computes. This module computes the same
targets and limits independently, from the dumped cell corners and flow fields, so the
check can tell whether the adapted grid meets the rule:

    target = min( lambda / 3,  max( r / 20, 10 mm ),  0.08 m on the plate's face )

- **lambda / 3**: the DSMC collision criterion. ``lambda`` is SPARTA's local mean free
  path; an empty cell reports 1e20, which never binds.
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
    thermal = np.sqrt(2.0 * BOLTZMANN * np.asarray(temp, dtype=float) / mass_kg)
    speed = np.sqrt(np.column_stack([usq, vsq, wsq]).astype(float))
    fastest = np.maximum(speed, thermal[:, None])
    with np.errstate(divide="ignore"):
        transit = np.min(d / fastest, axis=1)
        return dt / np.asarray(tau, dtype=float), dt / transit
