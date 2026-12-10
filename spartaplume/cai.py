"""Cai's collisionless plume: the exit inflow rate and densities averaged over cells.

The plume from a uniform drifting Maxwellian on a disk has a closed-form density
(Cai 2012), implemented in ``plumetools.cai2012.analytical``. DSMC cells report the
density averaged over their volume, so comparing cell by cell needs the same
average of the analytical field, not its value at the cell centre.
"""
from __future__ import annotations

import math

import numpy as np

from . import params

BOLTZMANN = 1.380649e-23  # J/K
CHUNK = 2000
N_RADIAL, N_AZIMUTHAL = 32, 64


def inflow_rate(n: float, T: float, S: float, mass_kg: float, area_m2: float) -> float:
    """Molecules per second entering through a face from a drifting Maxwellian.

    ``n F A``, with ``F = sqrt(kT / 2 pi m) [exp(-S^2) + sqrt(pi) S (1 + erf S)]``
    the one-sided number flux per unit density, ``S`` the speed ratio normal to
    the face. ``S = 0`` gives effusion, ``n c_bar / 4``.
    """
    root = math.sqrt(BOLTZMANN * T / (2.0 * math.pi * mass_kg))
    flux = root * (math.exp(-S * S) + math.sqrt(math.pi) * S * (1.0 + math.erf(S)))
    return n * flux * area_m2


def cell_average_density_ratio(lo, hi, nozzle_radius_m: float, speed_ratio: float,
                               order: int = 3) -> np.ndarray:
    """``n / n0`` of Cai's plume averaged over each box ``[lo, hi]``.

    ``lo`` and ``hi`` are ``(N, 3)`` (or one ``(3,)`` box), with x along the plume
    axis and the exit disk in the plane x = 0. Gauss-Legendre with ``order`` nodes
    per axis; the result has shape ``(N,)``.
    """
    params.rarefiedplume_dir()
    from plumetools.cai2012 import analytical

    lo = np.atleast_2d(np.asarray(lo, dtype=float))
    hi = np.atleast_2d(np.asarray(hi, dtype=float))
    if lo.shape != hi.shape or lo.shape[1] != 3:
        raise ValueError(f"lo and hi must both be (N, 3), got {lo.shape} and {hi.shape}")
    if np.any(lo[:, 0] <= 0.0):
        raise ValueError("every box needs lo[x] > 0: Cai's density is singular in the exit plane x = 0")

    nodes, weights = np.polynomial.legendre.leggauss(order)
    grid = np.stack(np.meshgrid(nodes, nodes, nodes, indexing="ij"), axis=-1).reshape(-1, 3)
    w = np.einsum("i,j,k->ijk", weights, weights, weights).ravel() / 8.0  # sums to 1
    mid, half = (lo + hi) / 2.0, (hi - lo) / 2.0
    points = (mid[:, None, :] + half[:, None, :] * grid[None, :, :]).reshape(-1, 3)

    # density_ratio raises its quadrature order for a whole call when x is small,
    # so evaluate in chunks of similar x.
    values = np.empty(len(points))
    by_x = np.argsort(points[:, 0], kind="stable")
    for start in range(0, len(points), CHUNK):
        idx = by_x[start:start + CHUNK]
        values[idx] = analytical.density_ratio(
            points[idx, 0], points[idx, 1], points[idx, 2], nozzle_radius_m, speed_ratio,
            n_radial=N_RADIAL, n_azimuthal=N_AZIMUTHAL)
    return (values.reshape(len(lo), -1) * w).sum(axis=1)


# --------------------------------------------------------------------------- #
# Surface elements: plate rectangles and theta bins (tutorials 05 to 07).
# The point values come from plumetools.plateugf.caiplate; a DSMC element reports
# the average over its area, so the reference is averaged the same way.
# --------------------------------------------------------------------------- #

def exit_flow(n0: float, T0: float, S0: float, D: float, mass_kg: float) -> dict:
    """The exit-state keywords ``caiplate``'s functions take, from an input's values."""
    return {"radius_m": 0.5 * D, "number_density": n0,
            "speed": S0 * math.sqrt(2.0 * BOLTZMANN * T0 / mass_kg),
            "temperature_K": T0, "mass_kg": mass_kg}


def plate_rectangle_averages(lo, hi, standoff_m: float, wall_temperature_K: float, exit: dict,
                             order: int = 4) -> dict[str, np.ndarray]:
    """Cai's collisionless plate loads averaged over each rectangle ``[lo, hi]`` of (y, z).

    ``lo`` and ``hi`` are ``(N, 2)``; Gauss-Legendre with ``order`` x ``order`` nodes.
    Keys: ``pressure`` and ``shear_y``, ``shear_z`` [Pa]; ``heat_flux`` [W/m^2];
    ``mass_flux`` [kg/(m^2 s)], incident.
    """
    params.rarefiedplume_dir()
    from plumetools.plateugf import caiplate

    lo = np.atleast_2d(np.asarray(lo, dtype=float))
    hi = np.atleast_2d(np.asarray(hi, dtype=float))
    if lo.shape != hi.shape or lo.shape[1] != 2:
        raise ValueError(f"lo and hi must both be (N, 2), got {lo.shape} and {hi.shape}")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    grid = np.stack(np.meshgrid(nodes, nodes, indexing="ij"), axis=-1).reshape(-1, 2)
    w = np.outer(weights, weights).ravel() / 4.0  # sums to 1
    mid, half = (lo + hi) / 2.0, (hi - lo) / 2.0
    yz = (mid[:, None, :] + half[:, None, :] * grid[None, :, :]).reshape(-1, 2)
    points = np.column_stack([np.full(len(yz), standoff_m), yz])
    loads = caiplate.plate_loads(points, wall_temperature_K=wall_temperature_K, **exit)

    def average(values):
        return (values.reshape(len(lo), -1) * w[None, :]).sum(axis=1)

    return {"pressure": average(loads.pressure), "shear_y": average(loads.shear[:, 0]),
            "shear_z": average(loads.shear[:, 1]), "heat_flux": average(loads.heat_flux),
            "mass_flux": average(exit["mass_kg"] * loads.flux)}


def angular_mass_flow(radius_m: float, edges_deg, exit: dict, order: int = 4) -> np.ndarray:
    """The whole plume's dm/dOmega [kg/(s sr)] averaged over each theta bin.

    The integral of ``sphere_mass_flux * R^2`` over the bin's solid angle, divided by
    that solid angle; Gauss-Legendre in theta, weighted by sin(theta).
    """
    params.rarefiedplume_dir()
    from plumetools.plateugf import caiplate

    edges = np.radians(np.asarray(edges_deg, dtype=float))
    a, b = edges[:-1], edges[1:]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    theta = (0.5 * (a + b))[:, None] + (0.5 * (b - a))[:, None] * nodes[None, :]
    flux = caiplate.sphere_mass_flux(radius_m, np.degrees(theta.ravel()), **exit).reshape(theta.shape)
    integral = 0.5 * (b - a) * ((flux * np.sin(theta)) * weights[None, :]).sum(axis=1)
    return radius_m ** 2 * integral / (np.cos(a) - np.cos(b))


def injected_mass_rate(exit: dict) -> float:
    """Mass emitted per second by the whole exit disk [kg/s]."""
    params.rarefiedplume_dir()
    from plumetools.plateugf import caiplate

    return float(caiplate.injected_mass_rate(**exit))
