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


#: each tutorial's plot.py and the figures it must write into <run dir>/figures
PLOTS = {
    "01-box-of-argon": ["speeds.png"],
    "02-collisions": ["collisions.png"],
    "03-plume": ["axis_and_profiles.png", "field.png", "statistics.png"],
}


@pytest.mark.parametrize("name", PLOTS)
def test_plot_writes_its_figures(name):
    if not os.access(os.environ.get("SPA", ""), os.X_OK):
        pytest.skip("SPARTA not built (sparta/build.sh)")
    run_dir = Path(os.environ["RUNS_DIR"]) / name
    if not run_dir.is_dir():
        pytest.skip(f"run tutorial {name} first")
    r = subprocess.run([sys.executable, str(ROOT / "tutorials" / name / "plot.py")],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    for png in PLOTS[name]:
        assert (run_dir / "figures" / png).stat().st_size > 10_000, png
