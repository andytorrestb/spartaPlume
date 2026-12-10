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


# --- Tutorial 08: preparing case folders, passing arguments to SPARTA, and segments

def prepare_full(tmp_path, cases="Kn100_free"):
    env = dict(os.environ, RUNS_DIR=str(tmp_path), CASES=cases)
    return subprocess.run(["bash", "tutorials/08-scaling/run.sh", "--prepare-full"], cwd=ROOT, env=env,
                          capture_output=True, text=True)


def test_prepare_full_writes_a_complete_case_folder(tmp_path):
    assert prepare_full(tmp_path).returncode == 0
    case = tmp_path / "08-scaling" / "Kn100_free"
    assert {"in.Kn100_free", "free.body", "ar.species", "ar.vss", "run.args"} <= {p.name for p in case.iterdir()}
    assert (case / "run.args").read_text().strip() == ""


def test_prepare_refuses_a_case_that_has_started(tmp_path):
    assert prepare_full(tmp_path).returncode == 0
    (tmp_path / "08-scaling" / "Kn100_free" / "restart.1200").write_text("")
    r = prepare_full(tmp_path)
    assert r.returncode != 0 and "restart" in r.stderr


def fake_mpirun(tmp_path, action=""):
    """A bin folder whose mpirun prints its arguments, then runs ACTION in the case folder."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    mpirun = bin_dir / "mpirun"
    mpirun.write_text(f'#!/bin/sh\necho "$@"\n{action}\n')
    mpirun.chmod(0o755)
    return dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", SPA="/bin/true")


def test_run_sparta_passes_extra_arguments_on(tmp_path):
    env = fake_mpirun(tmp_path)
    r = subprocess.run(["bash", "-c", f'source tutorials/_lib.sh; RUN="{tmp_path}"; run_sparta in.x log.x -var a 1'],
                       cwd=ROOT, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert r.stdout.split()[-7:] == ["-in", "in.x", "-log", "log.x", "-var", "a", "1"]


def segment(case, env, *args):
    return subprocess.run(["bash", str(ROOT / "tutorials/08-scaling/segment.sh"), str(case), *args],
                          env=env, capture_output=True, text=True)


def case_folder(tmp_path):
    case = tmp_path / "case"
    case.mkdir()
    (case / "in.x").write_text("")
    (case / "run.args").write_text("-var mode smoke\n")
    return case


def test_segment_numbers_its_logs_and_resumes_once_a_restart_exists(tmp_path):
    case = case_folder(tmp_path)
    env = fake_mpirun(tmp_path, 'touch restart.$((100 * $(ls log.seg* 2>/dev/null | wc -l) + 100)) "$7"')
    first, second = segment(case, env, "-var", "stop_s", "1"), segment(case, env)
    assert (first.returncode, second.returncode) == (3, 3), first.stderr + second.stderr
    assert first.stdout.splitlines()[0].split()[3:] == ["-in", "in.x", "-log", "log.seg01", "-var", "mode", "smoke",
                                       "-var", "resume", "0", "-var", "stop_s", "1"]
    assert second.stdout.splitlines()[0].split()[3:9] == ["-in", "in.x", "-log", "log.seg02", "-var", "mode"]
    assert "-var resume 1" in second.stdout.splitlines()[0]


def test_segment_exits_0_once_finished(tmp_path):
    case = case_folder(tmp_path)
    r = segment(case, fake_mpirun(tmp_path, 'touch finished "$7"'))
    assert r.returncode == 0, r.stderr


def test_segment_does_not_rerun_a_finished_case(tmp_path):
    # A chain of jobs queued past the end: resuming a finished run would redo batches and
    # could rewrite dump.grid.<S_end> from fresh, empty averages.
    case = case_folder(tmp_path)
    (case / "finished").write_text("finished at step 2100\n")
    (case / "restart.2100").write_text("")
    r = segment(case, fake_mpirun(tmp_path, "touch ran"))
    assert r.returncode == 0, r.stderr
    assert not (case / "ran").exists() and not list(case.glob("log.seg*"))


def test_smoke_refuses_to_delete_a_full_run_that_has_begun(tmp_path):
    assert prepare_full(tmp_path).returncode == 0
    restart = tmp_path / "08-scaling" / "Kn100_free" / "restart.5000"
    restart.write_text("")
    env = dict(fake_mpirun(tmp_path), RUNS_DIR=str(tmp_path), CASES="Kn100_free")
    r = subprocess.run(["bash", "tutorials/08-scaling/run.sh"], cwd=ROOT, env=env, capture_output=True, text=True)
    assert r.returncode != 0 and "full-resolution run" in r.stderr
    assert restart.exists()


def test_segment_that_makes_no_progress_fails(tmp_path):
    case = case_folder(tmp_path)
    (case / "restart.500").write_text("")
    r = segment(case, fake_mpirun(tmp_path, 'touch "$7"; exit 1'))
    assert r.returncode == 1 and "the segment made no progress" in r.stderr


def test_segment_refuses_a_fresh_start_after_a_failed_first_segment(tmp_path):
    case = case_folder(tmp_path)
    (case / "log.seg01").write_text("ERROR: something\n")
    r = segment(case, fake_mpirun(tmp_path))
    assert r.returncode == 1 and "prepare the case again" in r.stderr
