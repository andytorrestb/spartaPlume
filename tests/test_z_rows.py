"""Tutorial 03's z-score rows, which tutorials 04 onward reuse."""
import importlib.util
from pathlib import Path

import numpy as np
from scipy import stats as sps

from spartaplume import checking

ROOT = Path(__file__).resolve().parents[1]


def tutorial_03_check():
    spec = importlib.util.spec_from_file_location("t03_check", ROOT / "tutorials" / "03-plume" / "check.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def z_rows(z):
    report = checking.Report("z")
    tutorial_03_check().add_z_rows(report, "density", z)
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
