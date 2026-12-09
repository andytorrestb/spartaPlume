import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.needs_sparta
ROOT = Path(__file__).resolve().parents[1]
TUTORIALS = ["00-build-and-run", "01-box-of-argon", "02-collisions", "03-plume", "04-sampling-restart"]          # each later task appends its folder, in order


@pytest.mark.parametrize("name", TUTORIALS)
def test_tutorial_runs_and_its_check_passes(name):
    if not os.access(os.environ.get("SPA", ""), os.X_OK):
        pytest.skip("SPARTA not built (sparta/build.sh)")
    folder = ROOT / "tutorials" / name
    subprocess.run(["bash", str(folder / "run.sh")], check=True)
    r = subprocess.run([sys.executable, str(folder / "check.py")], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
