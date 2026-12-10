import numpy as np
import pytest

from spartaplume import amr, params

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
