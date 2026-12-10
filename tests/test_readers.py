from pathlib import Path

import numpy as np
import pytest

from spartaplume import readers

FIX = Path(__file__).parent / "fixtures"


def test_read_log_stats_free_example():
    [run] = readers.read_log_stats(FIX / "log.free.mpi_1")
    assert list(run["Step"]) == list(range(0, 1001, 100))
    assert set(run["Np"]) == {10000}
    assert np.all(run["c_temp"] == 273.86304)


def test_truncated_log_is_incomplete(tmp_path):
    (tmp_path / "log").write_text((FIX / "log.free.mpi_1").read_text().split("Loop time")[0])
    with pytest.raises(readers.IncompleteRun, match="Loop time"):
        readers.read_log_stats(tmp_path / "log")


def test_partial_read_keeps_the_rows_of_an_unfinished_run(tmp_path):
    # A killed job's log: its finished runs, then rows with no Loop time line.
    text = (FIX / "log.free.mpi_1").read_text()
    (tmp_path / "log").write_text(text + text.split("Loop time")[0])
    first, unfinished = readers.read_log_stats(tmp_path / "log", partial=True)
    assert list(unfinished["Step"]) == list(first["Step"])
    (tmp_path / "error").write_text("ERROR: Cannot open restart file\n")
    assert readers.read_log_stats(tmp_path / "error", partial=True) == []


def test_read_dump_grid():
    snaps = readers.read_dump(str(FIX / "dump.grid.*"))
    assert [s.step for s in snaps] == [500, 1000] and snaps[0].kind == "CELLS"
    assert list(snaps[0].columns) == ["id", "xlo", "xhi", "f_avg[1]"]
    np.testing.assert_allclose(snaps[1].columns["f_avg[1]"], [3.0, 4.0, 5.0])


def test_truncated_dump_is_incomplete(tmp_path):
    lines = (FIX / "dump.grid.500").read_text().splitlines()[:-1]
    (tmp_path / "dump.grid.500").write_text("\n".join(lines) + "\n")
    with pytest.raises(readers.IncompleteRun):
        readers.read_dump(str(tmp_path / "dump.grid.*"))


def test_dump_cut_off_mid_row_is_incomplete(tmp_path):
    text = (FIX / "dump.grid.500").read_text().rstrip("\n")
    (tmp_path / "dump.grid.500").write_text(text[: text.rfind(" ")] + "\n")  # last row loses a field
    with pytest.raises(readers.IncompleteRun, match="row"):
        readers.read_dump(str(tmp_path / "dump.grid.*"))


def test_batches_skips_the_snapshot_written_before_averaging():
    snaps = [readers.Snapshot(s, "SURFS", np.zeros((3, 2)), {"x": np.zeros(1)}) for s in range(600, 2700, 100)]
    assert [s.step for s in readers.batches(snaps, 600)] == list(range(700, 2700, 100))


def test_batches_refuses_a_short_run():
    snaps = [readers.Snapshot(s, "SURFS", np.zeros((3, 2)), {}) for s in range(600, 1500, 100)]
    with pytest.raises(readers.IncompleteRun, match="20"):
        readers.batches(snaps, 600)


# --- batches written by a run in several job segments (tutorial 08)

def write_surf_dump(path, step, value):
    """A minimal one-element `dump surf` snapshot holding f_ave[1] = value."""
    path.write_text(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF SURFS\n1\n"
                    "ITEM: BOX BOUNDS oo oo oo\n0 1\n0 1\n0 1\n"
                    f"ITEM: SURFS id f_ave[1]\n1 {value}\n")


def test_sampled_batches_drop_each_segments_first_snapshot(tmp_path):
    for seg, step, value in [(500, 500, 0.0), (500, 600, 1.0), (500, 700, 2.0), (700, 700, 0.0), (700, 800, 3.0)]:
        write_surf_dump(tmp_path / f"dump.plate.s{seg}.{step}", step, value)
    got = readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)
    assert [s.step for s in got] == [600, 700, 800]
    assert [s.columns["f_ave[1]"][0] for s in got] == [1.0, 2.0, 3.0]


def test_a_later_segment_supersedes_batches_a_killed_job_wrote(tmp_path):
    for seg, step, value in [(500, 600, 1.0), (500, 700, 2.0), (500, 800, 3.0),
                             (600, 600, 0.0), (600, 700, 20.0), (600, 800, 30.0)]:
        write_surf_dump(tmp_path / f"dump.plate.s{seg}.{step}", step, value)
    got = readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)
    assert [s.columns["f_ave[1]"][0] for s in got] == [1.0, 20.0, 30.0]


def test_a_missing_batch_is_named(tmp_path):
    for step in (600, 800):
        write_surf_dump(tmp_path / f"dump.plate.s500.{step}", step, 1.0)
    with pytest.raises(readers.IncompleteRun, match="700"):
        readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)


def test_a_batch_off_the_grid_is_refused(tmp_path):
    for step in (600, 650, 700, 800):
        write_surf_dump(tmp_path / f"dump.plate.s500.{step}", step, 1.0)
    with pytest.raises(readers.IncompleteRun, match=r"dump\.plate\.s500\.650"):
        readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)


def test_sampled_rows_follow_the_same_rules(tmp_path):
    (tmp_path / "flows.s500.txt").write_text("# header\n# step v_inj v_out\n600 10.0 9.0\n700 11.0 10.0\n")
    (tmp_path / "flows.s700.txt").write_text("# header\n800 12.0 12.5\n")
    assert readers.sampled_rows(tmp_path, "flows", 500, 100, 3).tolist() == [[10, 9], [11, 10], [12, 12.5]]
