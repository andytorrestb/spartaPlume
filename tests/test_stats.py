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
