"""Tutorial 08's check on synthetic segment logs: what a killed or failed job leaves."""
import numpy as np
import pytest

from spartaplume import checking, readers

T08 = checking.tutorial_module("08-scaling")


def write_log(path, steps, np_of=lambda s: 10 * s, finished=True):
    """A segment log in SPARTA's format: memory, one stats block and, if it finished, its Loop lines."""
    lines = ["Memory usage per proc in Mbytes:", "  total     (ave,min,max) = 3.1 3.0 5.0",
             "Step CPU Dt Time Np Ngrid Maxlevel Ncoll"]
    for s in steps:
        lines.append(f"{s} 0.1 1e-05 {s * 1e-5:g} {np_of(s)} 1000 4 {0 if s == steps[0] else 7}")
    if finished:
        n = steps[-1] - steps[0]
        lines += [f"Loop time of 1.5 on 4 procs for {n} steps with {np_of(steps[-1])} particles", "",
                  f"Particle moves    = {1000 * n} (1M)"]
    path.write_text("\n".join(lines) + "\n")


def test_a_killed_segment_counts_up_to_the_next_resume(tmp_path):
    # seg02 was killed at step 1300 with its last restart at 1000; seg03 resumed there and
    # redid 1000-1300, so its rows replace seg02's and its resume is checked against seg02's.
    write_log(tmp_path / "log.seg01", range(0, 801, 100))
    write_log(tmp_path / "log.seg02", range(800, 1301, 100), finished=False)
    write_log(tmp_path / "log.seg03", range(1000, 2001, 100), lambda s: 10 * s + (5 if s > 1000 else 0))
    segments = T08.read_segments(tmp_path)
    assert [s.complete for s in segments] == [True, False, True]
    assert segments[1].loops == []                         # its time is left out of the cost
    assert T08.resume_gaps(segments) == ([800, 1000], [0, 0])
    assert T08.rows_by_step(segments)[1200]["Np"] == 12005
    assert T08.silent_segments(segments) == []


def test_a_segment_that_printed_no_stats_is_skipped(tmp_path):
    # seg02 failed before its first step (e.g. a restart file it could not read); seg03
    # resumed from the same restart as seg02 tried to.
    write_log(tmp_path / "log.seg01", range(0, 801, 100))
    (tmp_path / "log.seg02").write_text("ERROR: Cannot open restart file restart.800\n")
    write_log(tmp_path / "log.seg03", range(800, 1601, 100))
    segments = T08.read_segments(tmp_path)
    assert [s.complete for s in segments] == [True, False, True]
    assert T08.resume_gaps(segments) == ([800], [0])
    assert T08.silent_segments(segments) == []


def test_the_last_segment_must_have_finished_its_run(tmp_path):
    write_log(tmp_path / "log.seg01", range(0, 801, 100))
    write_log(tmp_path / "log.seg02", range(800, 1301, 100), finished=False)
    with pytest.raises(readers.IncompleteRun):
        T08.read_segments(tmp_path)


def test_a_segment_that_stepped_without_colliding_is_silent(tmp_path):
    write_log(tmp_path / "log.seg01", range(0, 801, 100))
    write_log(tmp_path / "log.seg02", range(800, 1601, 100))
    (tmp_path / "log.seg02").write_text((tmp_path / "log.seg02").read_text().replace(" 4 7\n", " 4 0\n"))
    assert T08.silent_segments(T08.read_segments(tmp_path)) == ["log.seg02"]


def test_np_is_shown_but_not_judged():
    # Np at a batch's end is one instant of a slowly changing count: neighbouring batches
    # are correlated, so the halves test (independent batches) would fail steady runs.
    report = checking.Report("t")
    series = {"F_x [N]": np.random.default_rng(1).normal(1.0, 0.01, 20), "Np": np.linspace(1e3, 2e3, 20)}
    assert T08.judged_series(series) == ["F_x [N]"]
    T08.add_stationarity(report, "c: ", series, z_limit=5.0)
    assert [r.quantity for r in report.rows] == ["c: stationarity z, F_x [N]"]
    assert any(n.startswith("c: stationarity z, Np") and "not judged" in n for n in report.notes)
