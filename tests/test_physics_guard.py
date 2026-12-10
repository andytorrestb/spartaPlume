from pathlib import Path

import pytest

from spartaplume import inputs, params

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("path", sorted(ROOT.glob("tutorials/*/in.*")),
                         ids=lambda p: p.parent.name + "/" + p.name)
def test_tutorial_inputs_carry_the_study_physics(path):
    assert inputs.check_physics(path, params.load_study()) == []


EXIT_INPUTS = [p for p in sorted([*ROOT.glob("tutorials/*/in.*"), *ROOT.glob("tutorials/*/*.body")])
               if "region" in p.read_text(encoding="utf-8")]


def including(body):
    """The case inputs beside a shared body that include it (tutorial 08)."""
    return [p for p in sorted(body.parent.glob("in.*"))
            if f"include {body.name}" in [" ".join(line.split()) for line in inputs._lines(p)]]


@pytest.mark.parametrize("path", EXIT_INPUTS, ids=lambda p: p.parent.name + "/" + p.name)
def test_the_exit_radius_comes_from_the_guarded_diameter(path):
    # A hand-typed radius would escape the guard: it must be derived from D.
    regions = [line for line in path.read_text(encoding="utf-8").splitlines()
               if line.split("#")[0].split()[:2] == ["region", "exit"]]
    assert regions, "no exit region"
    assert all("v_D" in line or "${D}" in line for line in regions), regions
    if path.suffix == ".body":   # a shared body takes D from every case input that includes it
        cases = including(path)
        assert cases and all("D" in inputs.read_variables(c) for c in cases), cases
    else:
        assert "D" in inputs.read_variables(path)
