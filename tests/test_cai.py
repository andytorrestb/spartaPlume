import numpy as np
import pytest

from spartaplume import cai, params

params.rarefiedplume_dir()
from plumetools.cai2012 import analytical  # noqa: E402  (needs rarefiedPlume on sys.path)

M = 6.63e-26


def test_inflow_rate_effusion_limit_is_n_cbar_over_4():
    assert cai.inflow_rate(1.0, 300.0, 0.0, M, 1.0) == pytest.approx(99.713870, rel=1e-6)


def test_inflow_rate_at_cai_exit():
    assert cai.inflow_rate(1.0, 300.0, 2.0, M, 1.0) == pytest.approx(707.125783, rel=1e-6)


def test_inflow_rate_is_linear_in_density_and_area():
    assert cai.inflow_rate(2.0, 300.0, 2.0, M, 3.0) == pytest.approx(6 * 707.125783, rel=1e-6)


def test_tiny_cell_average_equals_the_point_value():
    point = analytical.density_ratio(1.00005, 0.10005, 0.10005, 0.1, 2.0, n_radial=32, n_azimuthal=64)
    got = cai.cell_average_density_ratio([1.0, 0.1, 0.1], [1.0001, 0.1001, 0.1001], 0.1, 2.0)
    assert got[0] == pytest.approx(float(point), rel=1e-6)


def test_order_3_is_converged_for_a_0p05_m_cell_at_x_0p5():
    lo, hi = [0.5, 0.05, 0.0], [0.55, 0.1, 0.05]
    a = cai.cell_average_density_ratio(lo, hi, 0.1, 2.0, order=3)
    b = cai.cell_average_density_ratio(lo, hi, 0.1, 2.0, order=8)
    assert a[0] == pytest.approx(b[0], rel=1e-3)


def test_vectorised_shape_and_exit_plane_refused():
    lo = np.array([[0.5, 0, 0], [1.0, 0, 0]])
    hi = lo + 0.05
    assert cai.cell_average_density_ratio(lo, hi, 0.1, 2.0).shape == (2,)
    with pytest.raises(ValueError):
        cai.cell_average_density_ratio([0.0, 0, 0], [0.05, 0.05, 0.05], 0.1, 2.0)


@pytest.fixture
def exit_flow():
    return cai.exit_flow(6.62008e16, 300.0, 2.0, 0.2, 6.63e-26)   # the Kn 100 exit


def test_angular_mass_flow_carries_the_whole_injected_rate(exit_flow):
    edges = np.linspace(0.0, 90.0, 91)
    omega = 2 * np.pi * (np.cos(np.radians(edges[:-1])) - np.cos(np.radians(edges[1:])))
    total = np.sum(cai.angular_mass_flow(1.0, edges, exit_flow) * omega)
    assert total == pytest.approx(cai.injected_mass_rate(exit_flow), rel=1e-3)


def test_a_tiny_rectangle_averages_to_the_point_value(exit_flow):
    from plumetools.plateugf import caiplate
    point = caiplate.plate_loads(np.array([[5.0, 1.0, 0.5]]), wall_temperature_K=300.0, **exit_flow)
    avg = cai.plate_rectangle_averages(np.array([[1.0 - 1e-4, 0.5 - 1e-4]]),
                                       np.array([[1.0 + 1e-4, 0.5 + 1e-4]]), 5.0, 300.0, exit_flow)
    assert avg["pressure"][0] == pytest.approx(point.pressure[0], rel=1e-7)
    assert avg["shear_y"][0] == pytest.approx(point.shear[0, 0], rel=1e-7)


def test_a_rectangle_symmetric_about_the_axis_has_no_net_shear(exit_flow):
    avg = cai.plate_rectangle_averages(np.array([[-1.0, -0.5]]), np.array([[1.0, 0.5]]), 5.0, 300.0, exit_flow)
    assert abs(avg["shear_y"][0]) < 1e-9 * avg["pressure"][0]
