import pytest

from spartaplume import cost, readers

# A log in SPARTA's format, written inline: real logs carry the user's paths.
LOG = """Memory usage per proc in Mbytes:
  particles (ave,min,max) = 1.5625 1.5625 1.5625
  total     (ave,min,max) = 3.36517 3.36517 3.36517
Step CPU Np
       0            0     6200
     300    0.0247076     6283
Loop time of 0.0247076 on 2 procs for 300 steps with 6283 particles

Particle moves    = 1890772 (1.89M)
Particle-moves/CPUsec/proc: 3.8263e+07
Memory usage per proc in Mbytes:
  total     (ave,min,max) = 3.1 3.0 5.0
Step CPU Np
     300            0     6283
Loop time of 6.665e-07 on 2 procs for 0 steps with 6283 particles

Particle moves    = 0 (0K)
"""


def test_read_loops_pairs_each_loop_with_its_moves(tmp_path):
    (tmp_path / "log").write_text(LOG)
    assert cost.read_loops(tmp_path / "log") == [cost.Loop(0.0247076, 2, 300, 6283, 1890772),
                                                 cost.Loop(6.665e-07, 2, 0, 6283, 0)]


def test_throughput_is_sparta_s_and_skips_empty_loops(tmp_path):
    (tmp_path / "log").write_text(LOG)
    assert cost.throughput(cost.read_loops(tmp_path / "log")) == pytest.approx(3.8263e7, rel=1e-4)


def test_read_memory_takes_the_largest_total(tmp_path):
    (tmp_path / "log").write_text(LOG)
    assert cost.read_memory(tmp_path / "log") == 5.0


def test_a_loop_without_its_moves_line_is_incomplete(tmp_path):
    (tmp_path / "log").write_text(LOG.split("Particle moves")[0])
    with pytest.raises(readers.IncompleteRun):
        cost.read_loops(tmp_path / "log")


def test_throughput_needs_a_loop_with_steps():
    with pytest.raises(ValueError):
        cost.throughput([cost.Loop(1e-6, 2, 0, 10, 0)])


def test_core_hours():
    assert cost.core_hours(3.6e9, 1.0e6) == pytest.approx(1.0)


def test_scaling_table():
    rows = cost.scaling_table({384: 1.5e6, 48: 2.0e6, 96: 1.9e6})
    assert [r.procs for r in rows] == [48, 96, 384]
    assert [r.speedup for r in rows] == pytest.approx([1.0, 1.9, 6.0])
    assert [r.efficiency for r in rows] == pytest.approx([1.0, 0.95, 0.75])
