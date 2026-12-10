import math
import numpy as np
import pytest

from spartaplume import stats


def test_constant_series_has_zero_error():
    assert stats.batch_mean(np.full(100, 2.5), 10) == (2.5, 0.0)


def test_iid_normal_error_is_sigma_over_root_n():
    x = np.random.default_rng(1).normal(10.0, 2.0, 100_000)
    m, se = stats.batch_mean(x, 20)
    assert abs(m - 10.0) < 4 * se and se == pytest.approx(2.0 / np.sqrt(100_000), rel=0.4)


def test_leading_remainder_is_dropped():
    assert stats.batch_mean(np.r_[1000.0, np.ones(20)], 4)[0] == 1.0


def test_two_dimensional_along_axis_0():
    m, se = stats.batch_mean(np.tile([1.0, 2.0, 3.0], (100, 1)), 10)
    np.testing.assert_array_equal(m, [1.0, 2.0, 3.0])
    np.testing.assert_array_equal(se, [0.0, 0.0, 0.0])


@pytest.mark.parametrize("n, b", [(3, 5), (10, 1)])
def test_too_few_values_or_batches(n, b):
    with pytest.raises(ValueError):
        stats.batch_mean(np.ones(n), b)


def test_halves_z_of_a_step_change():
    series = [1.0, 3.0] * 5 + [3.0, 5.0] * 5          # half means 2 and 4, each half's var 10/9
    assert stats.halves_z(series) == pytest.approx(2.0 / math.sqrt(2 * (10 / 9) / 10))


def test_halves_z_drops_the_oldest_value_of_an_odd_series():
    s = [1.0, 2.0, 4.0, 3.0, 5.0, 7.0]
    assert stats.halves_z([99.0] + s) == stats.halves_z(s)


def test_halves_z_needs_four_values():
    with pytest.raises(ValueError):
        stats.halves_z([1.0, 2.0, 3.0])
