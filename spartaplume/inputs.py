"""Read SPARTA input and data files, and hold tutorial inputs to the study's physics.

Every tutorial input defines the exit state as ``variable NAME equal VALUE`` lines.
The guarded ones must be literal numbers that agree with plate-unigas-2, so a typo
in a tutorial cannot silently change the gas or the plume.
"""
from __future__ import annotations

import re
from pathlib import Path

GUARDED = ("Kn", "n0", "T0", "S0", "U0", "D")
# Geometry held to the generated case the input names with `variable case string <name>`.
CASE_GUARDED = ("H", "Lx", "Ls", "Tw", "Py", "Pz")
TOLERANCE = 1e-4

_VARIABLE = re.compile(r"^\s*variable\s+(\S+)\s+equal\s+(.+?)\s*$")
_ANY_STYLE = re.compile(r"^\s*variable\s+(\S+)\s+(\S+)")
_STRING = re.compile(r"^\s*variable\s+(\S+)\s+string\s+(.+?)\s*$")
_INDEX = re.compile(r"^\s*variable\s+(\S+)\s+index\s+(\S+)\s*$")
_LITERAL = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")


def _lines(path) -> list[str]:
    """The file's lines with ``#`` comments and blank lines removed."""
    out = []
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.append(line)
    return out


def read_variables(path) -> dict[str, str]:
    """Name to raw value text, for every ``variable NAME equal VALUE`` line."""
    found = {}
    for line in _lines(path):
        match = _VARIABLE.match(line)
        if match:
            found[match.group(1)] = match.group(2)
    return found


def read_strings(path) -> dict[str, str]:
    """Name to value, for every ``variable NAME string VALUE`` line (quotes removed)."""
    found = {}
    for line in _lines(path):
        match = _STRING.match(line)
        if match:
            found[match.group(1)] = match.group(2).strip("\"'")
    return found


def read_index(path) -> dict[str, str]:
    """Name to value, for every ``variable NAME index VALUE`` line with one value.

    An index variable keeps its first definition, so ``-var NAME VALUE`` on SPARTA's
    command line overrides the value written here.
    """
    found = {}
    for line in _lines(path):
        match = _INDEX.match(line)
        if match:
            found[match.group(1)] = match.group(2).strip("\"'")
    return found


def _mismatch(name: str, got: float, want: float, source: str = "plate-unigas-2") -> str | None:
    rel = abs(got - want) / abs(want)
    if rel <= TOLERANCE:
        return None
    return (f"{name}: {got:.6g} in the input, {want:.6g} from {source} "
            f"(relative difference {rel:.1e} > 1e-4)")


def check_physics(path, study) -> list[str]:
    """The problems with the input's guarded variables; empty when it agrees with the study."""
    raw = read_variables(path)
    problems: list[str] = []
    # A guarded name defined with another style (index, string, ...) would escape the
    # checks below, which read only equal-style lines.
    for line in _lines(path):
        match = _ANY_STYLE.match(line)
        if match and match.group(1) in GUARDED + CASE_GUARDED and match.group(2) != "equal":
            name, style = match.groups()
            problems.append(f"{name}: guarded value must be defined as "
                            f"'variable {name} equal <number>', got style {style!r}")
    values: dict[str, float] = {}
    for name in GUARDED + CASE_GUARDED:
        if name not in raw:
            continue
        if _LITERAL.match(raw[name]):
            values[name] = float(raw[name])
        else:
            problems.append(f"{name}: guarded value must be a literal number, got {raw[name]!r}")

    fixed = {"T0": study.exit_temperature_K, "S0": study.speed_ratio,
             "U0": study.exit_speed_m_per_s, "D": study.exit_diameter_m}
    kn = None
    for name in GUARDED:
        if name not in values:
            continue
        got = values[name]
        if name == "Kn":
            nearest = min(study.knudsens, key=lambda k: abs(got - k) / k)
            problem = _mismatch(name, got, nearest)
            kn = None if problem else nearest
        elif name == "n0":
            if "Kn" not in raw:
                problems.append("n0: defined without Kn, so its expected value is unknown")
                continue
            if kn is None:
                continue  # Kn is already reported; n0 cannot be checked against it
            problem = _mismatch(name, got, study.exit_number_density(kn))
        else:
            problem = _mismatch(name, got, fixed[name])
        if problem:
            problems.append(problem)
    return problems + _case_problems(path, values)


def _case_problems(path, values: dict[str, float]) -> list[str]:
    """The named case's rules: geometry, and Kn, must equal the generated case's."""
    from spartaplume import params

    name = read_strings(path).get("case")
    if name is None:
        return [f"{var}: defined without 'variable case string <name>'"
                for var in CASE_GUARDED if var in values]
    try:
        case = params.load_case(name)
    except params.CaseNotFound as err:
        return [f"case: {err}"]
    source = f"case {name}"
    want = {"H": case.standoff_m, "Lx": case.x_max_m, "Ls": case.half_span_m}
    if case.plate is not None:
        want.update(Tw=case.plate.temperature_K, Py=case.plate.size_y_m / 2,
                    Pz=case.plate.size_z_m / 2)
    problems = []
    for var in CASE_GUARDED:
        if var not in values:
            continue
        if var not in want:
            problems.append(f"{var}: {source} is a free twin and has no plate")
            continue
        problem = _mismatch(var, values[var], want[var], source)
        if problem:
            problems.append(problem)
    if "Kn" in values:
        problem = _mismatch("Kn", values["Kn"], case.knudsen, source)
        if problem:
            problems.append(problem)
    return problems


def read_vss(path) -> dict[str, tuple[float, float, float, float]]:
    """Species to ``(diameter, omega, tref, alpha)`` from a SPARTA ``.vss`` file."""
    table = {}
    for line in _lines(path):
        name, *numbers = line.split()
        table[name] = tuple(float(x) for x in numbers[:4])
    return table


def read_species(path) -> dict[str, float]:
    """Species to molecular mass [kg] (the third column) from a SPARTA ``.species`` file."""
    table = {}
    for line in _lines(path):
        fields = line.split()
        table[fields[0]] = float(fields[2])
    return table
