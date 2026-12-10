import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from spartaplume import checking, inputs, readers

pytestmark = pytest.mark.needs_sparta
ROOT = Path(__file__).resolve().parents[1]
TUTORIALS = ["00-build-and-run", "01-box-of-argon", "02-collisions", "03-plume", "04-sampling-restart",
             "05-plate",
             "06-transparent",
             "07-amr",
             "08-scaling"]              # each later task appends its folder, in order


#: the user's own runs, as sparta/env.sh set them before any test ran
USER_RUNS = Path(os.environ.get("RUNS_DIR") or Path.home() / "spartaPlume-runs")


@pytest.fixture(scope="module", autouse=True)
def scratch_runs_dir(tmp_path_factory):
    """Run every tutorial in a scratch folder. run.sh empties $RUNS_DIR/<tutorial>, so
    pointed at the user's runs a test session would delete them."""
    saved = os.environ.get("RUNS_DIR")
    os.environ["RUNS_DIR"] = str(tmp_path_factory.mktemp("runs"))
    yield
    if saved is None:
        os.environ.pop("RUNS_DIR", None)
    else:
        os.environ["RUNS_DIR"] = saved


def test_tests_run_the_tutorials_in_a_scratch_folder_not_the_users():
    assert Path(os.environ["RUNS_DIR"]).resolve() != USER_RUNS.resolve()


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
    "05-plate": ["plate_maps.png", "plate_profiles.png"],
    "06-transparent": ["angular.png"],
    "07-amr": ["grid.png", "amr_vs_static.png"],
    "08-scaling": ["history.png"],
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


# --- checks that must catch a wrong run: each reruns a check on a real run with one input changed

def load_check(name):
    return checking.tutorial_module(name)


def run_dir_or_skip(name):
    run_dir = Path(os.environ["RUNS_DIR"]) / name
    if not run_dir.is_dir():
        pytest.skip(f"needs tutorial {name} run in this session")
    return run_dir


def row(report, quantity):
    [found] = [r for r in report.rows if r.quantity == quantity]
    return found


def test_tutorial_01_particle_count_allows_only_rounding(monkeypatch):
    # SPARTA creates exactly (bigint)(n V / fnum) particles: 10 too few is a real error.
    run_dir = run_dir_or_skip("01-box-of-argon")
    module = load_check("01-box-of-argon")
    real = module.inputs.read_variables

    def ten_more(path):
        var = dict(real(path))
        var["Np_target"] = str(float(var["Np_target"]) + 10)
        return var

    monkeypatch.setattr(module.inputs, "read_variables", ten_more)
    assert not row(module.check(run_dir), "Np at step 0").ok


def test_tutorial_03_takes_the_exit_radius_from_D(monkeypatch):
    # A 10 % wider exit puts about 20 % more gas on the axis: the check must see it.
    run_dir = run_dir_or_skip("03-plume")
    module = load_check("03-plume")
    real = module.inputs.read_variables

    def wider(path):
        var = dict(real(path))
        var["D"] = str(1.1 * float(var["D"]))
        return var

    monkeypatch.setattr(module.inputs, "read_variables", wider)
    assert not module.check(run_dir).ok


def test_tutorial_05_uses_the_wall_temperature(monkeypatch):
    # q = E_in - 2 k Tw Gamma: a check that ignored Tw would pass a wrong wall.
    run_dir = run_dir_or_skip("05-plate")
    module = load_check("05-plate")
    real = module.inputs.read_variables
    monkeypatch.setattr(module.inputs, "read_variables", lambda p: {**real(p), "Tw": "600.0"})
    assert not module.check(run_dir).ok


def test_tutorial_06_takes_the_exit_radius_from_D(monkeypatch):
    run_dir = run_dir_or_skip("06-transparent")
    module = load_check("06-transparent")
    real = module.inputs.read_variables
    monkeypatch.setattr(module.inputs, "read_variables", lambda p: {**real(p), "D": str(1.1 * float(real(p)["D"]))})
    assert not module.check(run_dir).ok


def test_tutorial_07_catches_a_rule_it_did_not_run(monkeypatch):
    # SPARTA adapted to r/20; a check computing r/30 must disagree with SPARTA's ratio.
    run_dir = run_dir_or_skip("07-amr")
    module = load_check("07-amr")
    real = module.inputs.read_variables
    monkeypatch.setattr(module.inputs, "read_variables", lambda p: {**real(p), "r_div": "30.0"})
    assert not module.check(run_dir).ok


@pytest.mark.parametrize("limit, last, warned", [("-1", 10, True), ("1", 1, False)])
def test_tutorial_07_adapt_loop_ends_cleanly_settled_or_not(tmp_path, limit, last, warned):
    # in.adapt's hand loop with the threshold changed. Never settling, all ten passes run
    # and the loop says so, rather than stopping SPARTA on a loop variable 'next' has
    # already deleted; settling at once, it stops after pass 1 without a warning.
    if not os.access(os.environ.get("SPA", ""), os.X_OK):
        pytest.skip("SPARTA not built (sparta/build.sh)")
    text = (ROOT / "tutorials" / "07-amr" / "in.adapt").read_text(encoding="utf-8")
    block = text.split("# --- Adapt by hand")[1].split("# --- Startup")[0]
    skip = {"run", "fix", "unfix", "balance_grid", "adapt_grid"}
    lines = [ln for ln in block.splitlines()[1:] if ln.split()[:1] and ln.split()[0] not in skip]
    loop = re.sub(r"f_adp\[\d\]", "0", "\n".join(lines).replace('< 0.01"', f'< {limit}"'))
    (tmp_path / "in.loop").write_text("dimension 3\ncreate_box 0 1 0 1 0 1\ncreate_grid 2 2 2\n"
                                      + loop + "\n", encoding="utf-8")
    r = subprocess.run([os.environ["SPA"], "-in", "in.loop", "-log", "log.loop"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr
    assert f"adapt pass {last}:" in r.stdout and f"adapt pass {last + 1}:" not in r.stdout
    assert f"after pass {last}\n" in r.stdout
    assert ("did not settle" in r.stdout) == warned


def test_tutorial_08_smoke_resumes_in_startup_and_in_sampling():
    if not os.access(os.environ.get("SPA", ""), os.X_OK):
        pytest.skip("SPARTA not built (sparta/build.sh)")
    env = dict(os.environ, CASES="Kn100_free")
    subprocess.run(["bash", str(ROOT / "tutorials" / "08-scaling" / "run.sh")], env=env, check=True)
    case = Path(os.environ["RUNS_DIR"]) / "08-scaling" / "Kn100_free"
    starts = [int(readers.read_log_stats(case / f"log.seg0{k}")[0]["Step"][0]) for k in (1, 2, 3)]
    s_start = int(float(inputs.read_variables(case / "legs.in")["S_start"]))
    assert (case / "finished").exists() and starts[0] == 0 and starts[1] < s_start <= starts[2]


def copy_08(tmp_path):
    """The session's tutorial 08 run, copied so a test can damage it."""
    src = run_dir_or_skip("08-scaling")
    return Path(shutil.copytree(src, tmp_path / "08-scaling"))


def shift_first_np(log, delta):
    """Add delta to Np in the log's first stats row, as if a resume read other particles."""
    lines = log.read_text().splitlines(keepends=True)
    head = next(k for k, line in enumerate(lines) if line.split()[:1] == ["Step"])
    column = lines[head].split().index("Np")
    words = lines[head + 1].split()
    words[column] = str(int(words[column]) + delta)
    lines[head + 1] = " ".join(words) + "\n"
    log.write_text("".join(lines))


def test_tutorial_08_catches_particles_lost_at_a_resume(tmp_path):
    run = copy_08(tmp_path)
    shift_first_np(run / "Kn100_free" / "log.seg02", -1)
    report = load_check("08-scaling").check(run)
    assert not row(report, "Kn100_free: particles read at each resume minus particles written there").ok


def test_tutorial_08_refuses_a_missing_batch(tmp_path):
    run = copy_08(tmp_path)
    v = inputs.read_variables(run / "Kn100_free" / "legs.in")
    victim = next((run / "Kn100_free").glob(f"dump.probe.s*.{int(float(v['S_start']) + 2 * float(v['B']))}"))
    victim.unlink()
    with pytest.raises(readers.IncompleteRun):
        load_check("08-scaling").check(run)


def test_tutorial_08_full_mode_judges_what_smoke_mode_notes(tmp_path):
    run = copy_08(tmp_path)
    vars_ = run / "Kn100_zD25" / "run.vars"
    vars_.write_text(vars_.read_text().replace("string smoke", "string full"))
    report = load_check("08-scaling").check(run)
    assert any(r.quantity == "Kn100_zD25: cells at maxlevel still larger than their target" for r in report.rows)
