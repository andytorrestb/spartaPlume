"""Surface files for SPARTA: the plate, the transparent hemispheres and the virtual plate.

Every object is written whole, centred on the x axis, and SPARTA clips it to the
quarter domain (``read_surf ... clip``). Three choices make that, and the checks,
exact:

- **Element edges lie on y = 0 and z = 0.** Every tiling has an even number of
  segments across the axis, with the middle vertex exactly 0, so clipping only
  removes whole triangles and never cuts one.
- **The hemisphere's rings sit at the theta-bin edges** (every 90/n_theta degrees
  from +x), so every triangle lies in exactly one theta bin.
- **Meridians every 5 degrees** (``N_PHI = 72``, a multiple of 4 so that y = 0 and
  z = 0 are meridians) keep the chord sag under 0.03 degrees of theta.

Points come from structured index grids, so a vertex shared by two faces is the
same point, bit for bit: SPARTA's watertight check for the plate needs that.

SPARTA's normal is (p2 - p1) x (p3 - p1). A solid surface's outer side is the side
the normal points to. A transparent surface tallies only particles that arrive on
that side, so a sphere that counts *outward* crossings has normals pointing *in*.
"""
from __future__ import annotations

import argparse
import dataclasses
from pathlib import Path

import numpy as np

from spartaplume import params

N_PHI = 72


@dataclasses.dataclass(frozen=True)
class Surface:
    """Points (N, 3) and triangles (M, 3) of 0-based point indices."""

    points: np.ndarray
    triangles: np.ndarray

    def _corners(self):
        p = self.points[self.triangles]
        return p[:, 0], p[:, 1], p[:, 2]

    def _cross(self) -> np.ndarray:
        p1, p2, p3 = self._corners()
        return np.cross(p2 - p1, p3 - p1)

    def normals(self) -> np.ndarray:
        """Unit normals by SPARTA's right-hand rule, (p2 - p1) x (p3 - p1)."""
        c = self._cross()
        return c / np.linalg.norm(c, axis=1)[:, None]

    def centroids(self) -> np.ndarray:
        return self.points[self.triangles].mean(axis=1)

    def areas(self) -> np.ndarray:
        return 0.5 * np.linalg.norm(self._cross(), axis=1)


def _symmetric(half: float, n: int) -> np.ndarray:
    """n + 1 vertices from -half to half, symmetric, with the middle one exactly 0."""
    if n % 2:
        raise ValueError(f"{n} segments: need an even number so that an edge lies on the axis")
    side = np.linspace(0.0, half, n // 2 + 1)
    return np.concatenate([-side[::-1], side[1:]])


def _snap(values: np.ndarray) -> np.ndarray:
    """cos and sin at multiples of 90 degrees made exactly 0 (cos(pi/2) is 6e-17, not 0).

    Without this a triangle beside y = 0 would straddle the clip plane by 1e-17 m
    and SPARTA would cut a sliver from it. (The +-1 values are already exact.)
    """
    values = values.copy()
    values[np.abs(values) < 1e-12] = 0.0
    return values


def _quads(a, b, c, d) -> np.ndarray:
    """Two triangles per quad, from corner index arrays in cyclic order."""
    a, b, c, d = (np.ravel(x) for x in (a, b, c, d))
    return np.concatenate([np.stack([a, b, c], axis=1), np.stack([a, c, d], axis=1)])


def _orient(points: np.ndarray, triangles: np.ndarray, want: np.ndarray) -> np.ndarray:
    """Swap p2 and p3 of every triangle whose normal points against ``want`` (one per triangle)."""
    p = points[triangles]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    flip = np.einsum("ij,ij->i", normal, want) < 0
    out = triangles.copy()
    out[flip] = out[flip][:, [0, 2, 1]]
    return out


def plate(p: params.Plate, n_y: int, n_z: int) -> Surface:
    """The whole closed plate box with outward normals.

    The upstream face (x = standoff) is tiled by n_y x n_z rectangles over the full
    span; the back face the same; the sides share those edge vertices, with one
    segment through the thickness.
    """
    ys = _symmetric(p.size_y_m / 2, n_y)
    zs = _symmetric(p.size_z_m / 2, n_z)
    xs = np.array([p.standoff_m, p.standoff_m + p.thickness_m])
    K, I, J = np.meshgrid(np.arange(2), np.arange(n_y + 1), np.arange(n_z + 1), indexing="ij")
    points = np.stack([xs[K], ys[I], zs[J]], axis=-1).reshape(-1, 3)

    def idx(k, i, j):
        return (k * (n_y + 1) + i) * (n_z + 1) + j

    i, j = np.meshgrid(np.arange(n_y), np.arange(n_z), indexing="ij")
    faces, wants = [], []
    for k, sign in ((0, -1.0), (1, 1.0)):                       # upstream and back faces
        faces.append(_quads(idx(k, i, j), idx(k, i + 1, j), idx(k, i + 1, j + 1), idx(k, i, j + 1)))
        wants.append([sign, 0.0, 0.0])
    j1 = np.arange(n_z)
    for i0, sign in ((0, -1.0), (n_y, 1.0)):                    # y = -Y and y = +Y
        faces.append(_quads(idx(0, i0, j1), idx(0, i0, j1 + 1), idx(1, i0, j1 + 1), idx(1, i0, j1)))
        wants.append([0.0, sign, 0.0])
    i1 = np.arange(n_y)
    for j0, sign in ((0, -1.0), (n_z, 1.0)):                    # z = -Z and z = +Z
        faces.append(_quads(idx(0, i1, j0), idx(0, i1 + 1, j0), idx(1, i1 + 1, j0), idx(1, i1, j0)))
        wants.append([0.0, 0.0, sign])
    triangles = np.concatenate([_orient(points, f, np.tile(w, (len(f), 1))) for f, w in zip(faces, wants)])
    return Surface(points, triangles)


def hemisphere(radius_m: float, n_theta: int, n_phi: int, tally: str) -> Surface:
    """The transparent half-sphere x >= 0 about the origin.

    Rings every 90/n_theta degrees from +x, the same n_phi meridians on each, and a
    fan of n_phi triangles at the pole. ``tally="outward"`` points the normals at the
    origin (so outward crossings are counted); ``"inward"`` points them away.
    """
    if n_phi % 4:
        raise ValueError(f"n_phi = {n_phi}: must be a multiple of 4, so y = 0 and z = 0 are meridians")
    if tally not in ("outward", "inward"):
        raise ValueError(f"tally must be 'outward' or 'inward', got {tally!r}")
    theta = np.radians(np.arange(1, n_theta + 1) * (90.0 / n_theta))
    phi = np.radians(np.arange(n_phi) * (360.0 / n_phi))
    ct, st = _snap(np.cos(theta)), _snap(np.sin(theta))
    cp, sp = _snap(np.cos(phi)), _snap(np.sin(phi))
    ring = np.stack([np.repeat(ct, n_phi), np.outer(st, cp).ravel(), np.outer(st, sp).ravel()], axis=1)
    points = radius_m * np.vstack([[1.0, 0.0, 0.0], ring])

    def idx(k, m):          # ring k = 1..n_theta, meridian m (wraps)
        return 1 + (k - 1) * n_phi + np.mod(m, n_phi)

    m = np.arange(n_phi)
    fan = np.stack([np.zeros(n_phi, dtype=int), idx(1, m), idx(1, m + 1)], axis=1)
    k, mm = np.meshgrid(np.arange(1, n_theta), m, indexing="ij")
    bands = _quads(idx(k, mm), idx(k + 1, mm), idx(k + 1, mm + 1), idx(k, mm + 1))
    triangles = np.concatenate([fan, bands])
    centroid = points[triangles].mean(axis=1)
    want = -centroid if tally == "outward" else centroid
    return Surface(points, _orient(points, triangles, want))


def rectangle(plane: params.Plane, n_y: int, n_z: int, tally: str) -> Surface:
    """The whole transparent rectangle at x = plane.x_m, tiled n_y x n_z.

    ``tally="forward"`` (normals along -x) counts crossings in +x; ``"backward"`` the reverse.
    """
    if tally not in ("forward", "backward"):
        raise ValueError(f"tally must be 'forward' or 'backward', got {tally!r}")
    ys = _symmetric(plane.half_y_m, n_y)
    zs = _symmetric(plane.half_z_m, n_z)
    I, J = np.meshgrid(np.arange(n_y + 1), np.arange(n_z + 1), indexing="ij")
    points = np.stack([np.full(I.shape, plane.x_m), ys[I], zs[J]], axis=-1).reshape(-1, 3)

    def idx(i, j):
        return i * (n_z + 1) + j

    i, j = np.meshgrid(np.arange(n_y), np.arange(n_z), indexing="ij")
    triangles = _quads(idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1))
    want = [-1.0 if tally == "forward" else 1.0, 0.0, 0.0]
    return Surface(points, _orient(points, triangles, np.tile(want, (len(triangles), 1))))


def write(surface: Surface, path, title: str) -> None:
    """Write a SPARTA 3d surface file: 1-based indices, coordinates as %.17g."""
    out = [title, "", f"{len(surface.points)} points", f"{len(surface.triangles)} triangles",
           "", "Points", ""]
    out += [f"{n} {x:.17g} {y:.17g} {z:.17g}" for n, (x, y, z) in enumerate(surface.points, 1)]
    out += ["", "Triangles", ""]
    out += [f"{n} {a} {b} {c}" for n, (a, b, c) in enumerate(surface.triangles + 1, 1)]
    Path(path).write_text("\n".join(out) + "\n")


def case_files(case: params.Case) -> dict[str, Surface]:
    """Every surface file the case needs, keyed by file name."""
    if case.theta_max_deg != 90.0:
        raise ValueError(f"case {case.name}: theta_max_deg {case.theta_max_deg}; the hemispheres span 90")
    if len(case.planes) > 1:
        raise ValueError(f"case {case.name}: {len(case.planes)} planes; the tutorials expect at most one")
    n_y, n_z = 2 * case.bands_y.n, 2 * case.bands_z.n
    files = {}
    if case.plate is not None:
        files["plate.surf"] = plate(case.plate, n_y, n_z)
    for r in case.sphere_radii_m:
        for tally in ("outward", "inward"):
            files[f"sphere{r:g}m_{tally}.surf"] = hemisphere(r, case.n_theta_bins, N_PHI, tally)
    for plane in case.planes:
        for tally in ("forward", "backward"):
            files[f"plane_{tally}.surf"] = rectangle(plane, n_y, n_z, tally)
    return files


def write_case(case: params.Case, out_dir) -> list[Path]:
    """Write every surface file of ``case`` into ``out_dir``; return their paths."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, surface in case_files(case).items():
        path = out_dir / name
        write(surface, path, f"{name} for case {case.name}, written by spartaplume.surfaces")
        paths.append(path)
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", help="a generated plate-unigas-2 case, e.g. Kn100_zD25")
    parser.add_argument("out_dir")
    args = parser.parse_args(argv)
    for path in write_case(params.load_case(args.case), args.out_dir):
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
