"""The study's physical values, read from rarefiedPlume's plate-unigas-2 case files.

rarefiedPlume is the single source of truth for the gas, the exit state and the
Knudsen sweep. This module only reads it: nothing here writes into rarefiedPlume,
and it is reached through ``sys.path`` rather than installed.
"""
from __future__ import annotations

import dataclasses
import os
import subprocess
import sys
from pathlib import Path

ENV_VAR = "RAREFIEDPLUME_DIR"
STUDY = Path("cases") / "plate-unigas-2"
TESTED_COMMIT_FILE = Path(__file__).resolve().parents[1] / "data" / "rarefiedplume-commit"


class RarefiedPlumeNotFound(FileNotFoundError):
    """The rarefiedPlume checkout that defines the study is not where we looked."""


def rarefiedplume_dir() -> Path:
    """The rarefiedPlume checkout, with its directory put on ``sys.path[0]``.

    ``$RAREFIEDPLUME_DIR`` if set, else ``rarefiedPlume`` beside this repository.
    """
    override = os.environ.get(ENV_VAR)
    root = Path(override) if override else Path(__file__).resolve().parents[2] / "rarefiedPlume"
    case_yaml = root / STUDY / "baseCase" / "case.yaml"
    if not case_yaml.is_file():
        raise RarefiedPlumeNotFound(
            f"{case_yaml} does not exist. Put the rarefiedPlume repository beside "
            f"spartaPlume, or set {ENV_VAR} to the directory that holds it.")
    if sys.path[:1] != [str(root)]:
        sys.path.insert(0, str(root))
    return root


def tested_commit() -> str:
    """The rarefiedPlume commit the tutorials were last tested against (data/rarefiedplume-commit)."""
    return TESTED_COMMIT_FILE.read_text(encoding="utf-8").split()[0]


def rarefiedplume_commit() -> str | None:
    """The rarefiedPlume checkout's HEAD commit, or None if it cannot be read.

    Uncommitted changes are not detected: from WSL, git reports every file of a
    Windows checkout as modified (line endings and file modes) and takes ~30 s.
    """
    try:
        root = rarefiedplume_dir()
        head = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
                              capture_output=True, text=True, check=True, timeout=30)
    except (RarefiedPlumeNotFound, OSError, subprocess.SubprocessError):
        return None
    return head.stdout.strip() or None


@dataclasses.dataclass(frozen=True)
class Study:
    """The values every tutorial takes from plate-unigas-2."""

    gas: object  # plumetools.nozzleplume.gas.VhsSpecies
    exit_diameter_m: float
    exit_temperature_K: float
    speed_ratio: float
    exit_speed_m_per_s: float
    knudsens: tuple[float, ...]
    standoffs_over_D: tuple[int, ...]
    case_config: object = dataclasses.field(repr=False, compare=False, default=None)

    def exit_number_density(self, kn: float) -> float:
        """Exit number density [1/m^3] of the study's case with exit Knudsen ``kn``."""
        if kn not in self.knudsens:
            raise ValueError(
                f"Kn = {kn!r} is not one of the study's exit Knudsen numbers {self.knudsens}")
        from plumetools.nozzleplume import exitstate

        cfg = self.case_config
        cfg = dataclasses.replace(cfg, exit=dataclasses.replace(cfg.exit, knudsen=float(kn)))
        return exitstate.from_config(cfg).number_density_per_m3

    def mean_free_path(self, n: float, T: float) -> float:
        """VHS equilibrium mean free path [m] at number density ``n`` and temperature ``T``."""
        from plumetools.nozzleplume import gas

        return gas.mean_free_path(n, self.gas, T, convention="vhs")

    def collision_time(self, n: float, T: float) -> float:
        """Mean collision time [s], mean free path over mean thermal speed."""
        from plumetools.nozzleplume import gas

        return gas.collision_time(n, self.gas, T, convention="vhs")


def load_study() -> Study:
    """Read the study from rarefiedPlume, fresh on every call."""
    import yaml

    case_dir = rarefiedplume_dir() / STUDY
    from plumetools.nozzleplume import config, exitstate

    cfg = config.load_case_config(case_dir / "baseCase")
    sweep = yaml.safe_load((case_dir / "study.yaml").read_text())
    return Study(
        gas=cfg.species(),
        exit_diameter_m=float(cfg.nozzle.exit_diameter_m),
        exit_temperature_K=float(cfg.exit.temperature_K),
        speed_ratio=float(cfg.exit.speed_ratio),
        exit_speed_m_per_s=exitstate.from_config(cfg).speed_m_per_s,
        knudsens=tuple(float(case["Kn"]) for case in sweep["kn_cases"]),
        standoffs_over_D=tuple(int(z) for z in sweep["standoffs_over_D"]),
        case_config=cfg,
    )


CASES = STUDY / "Cases"


class CaseNotFound(FileNotFoundError):
    """A generated plate-unigas-2 case is not where we looked."""


@dataclasses.dataclass(frozen=True)
class Plate:
    """The whole plate, centred on the x axis; its upstream face is at ``standoff_m``."""

    standoff_m: float
    size_y_m: float
    size_z_m: float
    thickness_m: float
    temperature_K: float


@dataclasses.dataclass(frozen=True)
class Plane:
    """A virtual plate (free twins): the rectangle |y| <= half_y_m, |z| <= half_z_m at x = x_m."""

    x_m: float
    half_y_m: float
    half_z_m: float


@dataclasses.dataclass(frozen=True)
class Bands:
    """``n`` equal bands from ``lo_m`` to ``hi_m``: the plate maps' tiling in one direction."""

    lo_m: float
    hi_m: float
    n: int


@dataclasses.dataclass(frozen=True)
class Case:
    """One generated plate-unigas-2 case: its exit Knudsen number and its geometry."""

    name: str
    knudsen: float
    plate: Plate | None
    x_max_m: float
    half_span_m: float
    sphere_radii_m: tuple[float, ...]
    n_theta_bins: int
    theta_max_deg: float
    planes: tuple[Plane, ...]
    bands_y: Bands
    bands_z: Bands

    @property
    def standoff_m(self) -> float:
        """The plate's stand-off, or the virtual plate's for a free twin."""
        return self.plate.standoff_m if self.plate is not None else self.planes[0].x_m


def load_case(name: str) -> Case:
    """Read ``Cases/<name>/case.yaml``, written by rarefiedPlume's ``generate_cases.py``."""
    import yaml

    path = rarefiedplume_dir() / CASES / name / "case.yaml"
    if not path.is_file():
        raise CaseNotFound(
            f"{path} does not exist: case {name!r} has not been generated. Run "
            f"generate_cases.py in {path.parents[2]} (rarefiedPlume is read-only to "
            f"spartaPlume: generate the cases there yourself).")
    cfg = yaml.safe_load(path.read_text())
    domain, diag = cfg["domain"], cfg["plate_diagnostics"]
    if float(domain["y_half_m"]) != float(domain["z_half_m"]):
        raise ValueError(f"{path}: y_half_m {domain['y_half_m']} != z_half_m {domain['z_half_m']}; "
                         f"the tutorials assume a square cross-section")
    p = cfg.get("plate")
    plate = None if p is None else Plate(
        float(p["standoff_m"]), float(p["size_y_m"]), float(p["size_z_m"]),
        float(p["thickness_m"]), float(p["temperature_K"]))

    def bands(b) -> Bands:
        return Bands(float(b[0]), float(b[1]), int(b[2]))

    return Case(
        name=name,
        knudsen=float(cfg["exit"]["knudsen"]),
        plate=plate,
        x_max_m=float(domain["x_max_m"]),
        half_span_m=float(domain["y_half_m"]),
        sphere_radii_m=tuple(float(r) for r in diag["sphere_radii_m"]),
        n_theta_bins=int(diag["n_theta_bins"]),
        theta_max_deg=float(diag["theta_max_deg"]),
        planes=tuple(Plane(float(q["x_m"]), float(q["half_y_m"]), float(q["half_z_m"]))
                     for q in diag.get("planes") or ()),
        bands_y=bands(diag["bands_y"]),
        bands_z=bands(diag["bands_z"]),
    )
