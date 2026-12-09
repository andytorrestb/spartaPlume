from pathlib import Path

import numpy as np
import pytest

from spartaplume import pizza, readers

FIX = Path(__file__).parent / "fixtures"


def test_pizza_dump_reads_a_sparta_grid_dump_like_our_reader():
    try:
        dump = pizza.load("dump").dump
    except FileNotFoundError as e:
        pytest.skip(str(e))
    d = dump(str(FIX / "dump.grid.1000"))
    d.tselect.all()
    t = d.time()[0]
    col = d.vecs(t, "f_avg[1]")
    np.testing.assert_allclose(col, readers.read_dump(str(FIX / "dump.grid.1000"))[0].columns["f_avg[1]"])


def test_loading_pizza_raises_no_warnings():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        try:
            pizza.load("dump")
        except FileNotFoundError as e:
            pytest.skip(str(e))
