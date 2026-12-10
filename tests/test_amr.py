import numpy as np
import pytest

from spartaplume import amr, checking, params

PLATE = params.Plate(5.0, 34.14, 11.88, 0.25, 300.0)
BIG = 1.0e20  # SPARTA's lambda for an empty cell


def cell(lo, size):
    lo = np.atleast_2d(np.asarray(lo, dtype=float))
    return lo, lo + size


def test_far_from_the_exit_the_target_is_r_over_20():
    lo, hi = cell([3.0, 0.0, 0.0], 0.1)
    r = np.linalg.norm((lo + hi) / 2)
    assert amr.target_size(lo, hi, np.array([BIG]), None)[0] == pytest.approx(r / 20)


def test_near_the_exit_the_floor_holds_but_lambda_can_go_below_it():
    lo, hi = cell([0.0, 0.0, 0.0], 0.004)
    assert amr.target_size(lo, hi, np.array([BIG]), None)[0] == 0.01
    assert amr.target_size(lo, hi, np.array([0.006]), None)[0] == pytest.approx(0.002)


def test_a_cell_straddling_the_upstream_face_is_held_to_the_face_size():
    lo, hi = cell([4.95, 1.0, 1.0], 0.12)
    assert amr.target_size(lo, hi, np.array([BIG]), PLATE)[0] == 0.08
    lo, hi = cell([5.30, 1.0, 1.0], 0.12)          # behind the plate: the face rule does not apply
    assert amr.target_size(lo, hi, np.array([BIG]), PLATE)[0] > 0.08


def test_level_counts_the_id_string_generations():
    assert amr.level(np.array(["33", "33-4", "33-4-6"])).tolist() == [1, 2, 3]


def test_step_limits_match_the_formula():
    lo, hi = cell([1.0, 0.0, 0.0], 0.02)
    by_tau, by_transit = amr.step_limits(1e-5, lo, hi, np.array([1e-4]), np.array([300.0]),
                                         np.array([700.0**2]), np.array([10.0**2]), np.array([10.0**2]),
                                         6.63e-26)
    assert by_tau[0] == pytest.approx(0.1)
    assert by_transit[0] == pytest.approx(1e-5 / (0.02 / 700.0))


def test_lambda_from_too_few_particles_never_binds():
    # One molecule has a "temperature" of roundoff, ~1e-14 K, and lambda ~ T^0.24 collapses.
    lam = amr.trusted_lambda(np.array([0.003, 0.003, 0.003]), np.array([0.5, 1.0, 2.0]), 1.0)
    assert lam.tolist() == [BIG, 0.003, 0.003]


def test_step_limits_survive_a_roundoff_negative_temperature():
    # SPARTA's thermal temperature of a near-empty cell can come out as -1e-14 K.
    lo, hi = cell([1.0, 0.0, 0.0], 0.02)
    _, by_transit = amr.step_limits(1e-5, lo, hi, np.array([1e-4]), np.array([-1e-14]),
                                    np.array([700.0**2]), np.array([0.0]), np.array([0.0]), 6.63e-26)
    assert by_transit[0] == pytest.approx(1e-5 / (0.02 / 700.0))


def test_collisional_lambda_falls_back_to_density_alone_where_lambda_is_gated():
    # Where too few particles make SPARTA's lambda untrustworthy, the density-only lambda
    # (at the reference temperature) still says whether the cell is collisional.
    lam = np.array([0.003, 0.003, 0.003])
    lam_ref = np.array([0.05, 0.05, 0.05])
    got = amr.collisional_lambda(lam, lam_ref, np.array([0.5, 1.0, 2.0]), 1.0)
    assert got.tolist() == [0.05, 0.003, 0.003]


def grid_result(**changes):
    """Tutorial 07's check module and a four-cell GridResult in which every row passes."""
    t07 = checking.tutorial_module("07-amr")
    n = 4
    lo = np.array([[0.95, 0.3, 0.0]] * n)
    base = dict(rule=amr.RULE, maxlevel=5, lam_n=1.0, dt=1e-5, ngrid=np.array([4, 4]),
                lo=lo, hi=lo + 0.02, level=np.full(n, 3), size=np.full(n, 0.02),
                r=np.full(n, 1.0), count=np.full(n, 50.0), lam=np.full(n, 5.0),
                lam_ref=np.full(n, 5.0), target=np.full(n, 0.05), ratio=np.full(n, 0.4),
                ratio_sparta=np.full(n, 0.4), on_face=np.ones(n, bool),
                by_tau=np.full(n, 0.01), by_transit=np.full(n, 0.5), has_plate=True)
    base.update(changes)
    return t07, t07.GridResult(**base)


def collisional_row(t07, g):
    report = checking.Report("t")
    t07.add_grid_rows(report, g)
    [row] = [r for r in report.rows if r.quantity.startswith("collisional cells")]
    return row


def test_07_check_passes_when_every_collisional_cell_is_well_sampled():
    t07, g = grid_result(lam=np.array([5.0, 5.0, 5.0, 0.1]), lam_ref=np.array([5.0, 5.0, 5.0, 0.1]))
    row = collisional_row(t07, g)
    assert row.ok and row.sparta == 0


def test_07_check_fails_a_collisional_cell_the_lambda_gate_hid():
    # Half a particle a step: the gate sets its lambda aside, but its density alone
    # makes it collisional (0.01 m < r/2), and 10 particles a step is the spec's floor.
    t07, g = grid_result(count=np.array([50.0, 50.0, 50.0, 0.5]),
                         lam=np.array([5.0, 5.0, 5.0, 1e-6]),
                         lam_ref=np.array([5.0, 5.0, 5.0, 0.01]))
    row = collisional_row(t07, g)
    assert not row.ok and row.sparta == 1


# --- the particle weight of tutorial 08's full-resolution pilots

def test_exit_level_is_set_by_the_floor_at_kn_100():
    assert amr.exit_level(20.0, 0.4657) == 7


def test_exit_level_is_set_by_lambda_at_kn_0p1():
    assert amr.exit_level(0.02, 0.4657) == 8


def test_exit_fnum_counts_twenty_particles_in_that_cell():
    assert amr.exit_fnum(1.0e20, 1.0e3, (0.4, 0.4, 0.4)) == pytest.approx(1.0e20 * 0.064 / 8**6 / 20)


def test_a_free_twin_has_no_plate_face_row():
    t07, g = grid_result(has_plate=False, on_face=np.zeros(4, bool))
    report = checking.Report("t")
    t07.add_grid_rows(report, g)
    assert report.rows and not any("plate's upstream face" in row.quantity for row in report.rows)


def test_grid_rows_and_notes_carry_their_prefix():
    t07, g = grid_result()
    report = checking.Report("t")
    t07.add_grid_rows(report, g, prefix="Kn1_zD25: ")
    t07.grid_notes(report, g, prefix="Kn1_zD25: ")
    assert all(row.quantity.startswith("Kn1_zD25: ") for row in report.rows)
    assert all(note.startswith("Kn1_zD25: ") for note in report.notes)


def test_grid_from_columns_is_the_rule_redone_on_dumped_columns():
    # One cell 2 cm across at r = 1 m, far from any plate: target r/20 = 5 cm.
    t07 = checking.tutorial_module("07-amr")
    columns = {"xlo": np.array([0.99]), "ylo": np.array([0.0]), "zlo": np.array([0.0]),
               "xhi": np.array([1.01]), "yhi": np.array([0.02]), "zhi": np.array([0.02]),
               "vol": np.array([8e-6]), "idstr": np.array(["1-2-3"]),
               "f_avg[1]": np.array([50.0]), "f_avg[3]": np.array([300.0]), "f_avg[4]": np.array([300.0]),
               "f_avg[5]": np.array([300.0]), "f_avg[6]": np.array([300.0]),
               "c_lam[1]": np.array([5.0]), "c_lam[2]": np.array([1e-3]), "c_lamref": np.array([5.0]),
               "f_rule": np.array([0.4])}
    g = t07.grid_from_columns(amr.RULE, 5, 1.0, None, 1e-6, np.array([1, 1]), columns)
    assert not g.has_plate and not g.on_face.any()
    assert g.target[0] == pytest.approx(np.linalg.norm([1.0, 0.01, 0.01]) / 20)
    assert g.level[0] == 3 and g.dt == 1e-6
