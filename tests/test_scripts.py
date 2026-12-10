import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_no_carriage_returns_in_scripts_inputs_or_data():
    files = [*ROOT.glob("**/*.sh"), *ROOT.glob("tutorials/*/in.*"), *ROOT.glob("tutorials/*/*.body"),
             *ROOT.glob("data/*")]
    assert [str(p) for p in files if b"\r" in p.read_bytes()] == []


def test_run_sh_without_sparta_fails_fast(tmp_path):
    env = {**os.environ, "SPA": str(tmp_path / "no-spa"), "RUNS_DIR": str(tmp_path / "runs")}
    r = subprocess.run(["bash", str(ROOT / "tutorials/00-build-and-run/run.sh")],
                       env=env, capture_output=True, text=True)
    assert r.returncode == 2 and "sparta/build.sh" in r.stderr


def test_prepare_run_dir_removes_stale_outputs(tmp_path):
    runs = tmp_path / "runs"
    (runs / "x").mkdir(parents=True)
    (runs / "x" / "dump.grid.9").write_text("old")
    r = subprocess.run(["bash", "-c", f'source "{ROOT}/tutorials/_lib.sh"; prepare_run_dir x; ls -A "$RUN"'],
                       env={**os.environ, "RUNS_DIR": str(runs)}, capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == ""


def test_check_on_an_empty_run_dir_reports_incomplete(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / "tutorials/00-build-and-run/check.py"), str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 1 and "run incomplete" in r.stderr
