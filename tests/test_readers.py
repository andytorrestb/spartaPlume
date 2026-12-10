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
