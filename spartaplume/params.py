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
