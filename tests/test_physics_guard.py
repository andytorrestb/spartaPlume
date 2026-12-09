from pathlib import Path

import pytest

from spartaplume import inputs, params

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("path", sorted(ROOT.glob("tutorials/*/in.*")),
                         ids=lambda p: p.parent.name + "/" + p.name)
def test_tutorial_inputs_carry_the_study_physics(path):
    assert inputs.check_physics(path, params.load_study()) == []
