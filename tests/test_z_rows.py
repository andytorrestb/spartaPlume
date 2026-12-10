"""The shared z-score rows (from tutorial 03, now in spartaplume.checking)."""
import numpy as np
from scipy import stats as sps

from spartaplume import checking


def z_rows(z):
    report = checking.Report("z")
    checking.add_z_rows(report, "density", z)
    return {r.quantity: r for r in report.rows}


def student_t_cells(n, seed=1):
    return sps.t(df=19).rvs(size=n, random_state=np.random.default_rng(seed))


def test_one_chance_outlier_among_2000_cells_passes():
    # With 2000 Student-t(19) cells, |z| = 6.5 somewhere happens in about 1 % of correct runs.
    z = student_t_cells(2000)
    z[0] = 6.5
    assert z_rows(z)["density: max |z|"].ok


def test_a_far_outlier_still_fails():
    z = student_t_cells(2000)
    z[0] = 9.0
    assert not z_rows(z)["density: max |z|"].ok


def test_the_limit_is_shown_and_grows_with_the_number_of_cells():
    small = z_rows(student_t_cells(20))["density: max |z|"].allowed
    large = z_rows(student_t_cells(2000))["density: max |z|"].allowed
    limit = lambda text: float(text.split("<")[1].split()[0])
    assert 4.0 < limit(small) < limit(large) < 8.0


def test_add_z_row_passes_inside_and_fails_outside_the_limit():
    r = checking.Report("t")
    checking.add_z_row(r, "a", 1.0 + 3.0 * 0.1, 1.0, 0.1, 5)
    checking.add_z_row(r, "b", 1.0 + 9.0 * 0.1, 1.0, 0.1, 5)
    assert [row.ok for row in r.rows] == [True, False]


def test_add_z_row_with_zero_error_fails_unless_exact():
    # A specular wall gives exactly zero heat flux in every batch: SE = 0 must FAIL, not crash.
    r = checking.Report("t")
    checking.add_z_row(r, "differs", 0.0, 1.0, 0.0, 5)
    checking.add_z_row(r, "equal", 1.0, 1.0, 0.0, 5)
    assert [row.ok for row in r.rows] == [False, True]


def test_add_z_rows_with_nothing_to_compare_fails_instead_of_crashing():
    r = checking.Report("t")
    checking.add_z_rows(r, "density", np.array([]))
    assert r.rows and not any(row.ok for row in r.rows)


def test_rms_row_fails_correct_runs_no_more_than_the_false_alarm_rate_at_63_cells():
    # 63 cells, as on tutorial 06's hemispheres: a fixed 0.8-1.3 band fails about 1.5 %
    # of correct runs there, fifteen times FALSE_ALARM. Expected now: 20 in 20000.
    families = sps.t(df=19).rvs(size=(20000, 63), random_state=np.random.default_rng(7))
    fails = sum(not z_rows(z)["density: rms z"].ok for z in families)
    assert fails < 60


def test_rms_band_is_the_fixed_one_where_that_is_already_safe():
    # From 200 cells the fixed band fails fewer than FALSE_ALARM of correct runs.
    assert checking.rms_z_band(2000) == (0.8, 1.3)
    assert z_rows(student_t_cells(2000))["density: rms z"].allowed == "0.8 to 1.3"
