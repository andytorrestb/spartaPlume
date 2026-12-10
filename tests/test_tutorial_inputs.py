"""Unit tests of the tutorials' own code and inputs: no SPARTA run needed."""
from pathlib import Path

import numpy as np
import pytest

from spartaplume import amr, checking, inputs, params, surfaces

ROOT = Path(__file__).resolve().parents[1]


def test_rectangles_are_classified_by_geometry_not_by_order():
    t05 = checking.tutorial_module("05-plate")
    case = params.load_case("Kn100_zD25")
    up = surfaces.plate(case.plate, 80, 40)
    keep = np.all(up.points[up.triangles][..., 1:] >= -1e-12, axis=(1, 2))     # the quarter
    c, n = up.centroids()[keep], up.normals()[keep]
    order = np.random.default_rng(1).permutation(len(c))
    a, b = t05.classify_rectangles(c, n, case), t05.classify_rectangles(c[order], n[order], case)
    assert np.array_equal(a[order], b) and np.bincount(a[a >= 0]).tolist() == [2] * 800


def test_probe_elements_are_classified_by_geometry():
    t06 = checking.tutorial_module("06-transparent")
    case = params.load_case("Kn100_free")
    files = surfaces.case_files(case)
    parts = []
    for name, s in files.items():
        keep = np.all(s.points[s.triangles][..., 1:] >= -1e-12, axis=(1, 2))
        parts.append((name, s.centroids()[keep], s.normals()[keep]))
    c = np.vstack([p[1] for p in parts])
    n = np.vstack([p[2] for p in parts])
    kind, r, b = t06.classify_probes(c, n, case)
    expect = np.concatenate([[("out" if "outward" in nm else "in" if "inward" in nm else
                               "fwd" if "forward" in nm else "bwd")] * len(p) for nm, p, _ in parts])
    assert np.array_equal(kind, expect)
    sphere = (kind == "out") & (r == 0)
    assert np.bincount(b[sphere]).tolist() == [18] + [36] * 89


GRID_LINES = ("create_grid", "read_grid", "seed")


def significant(path):
    return [line.split("#")[0].split() for line in path.read_text(encoding="utf-8").splitlines()
            if line.split("#")[0].strip() and line.split()[0] not in GRID_LINES]


@pytest.mark.parametrize("ours, static", [("07-amr/in.plate", "05-plate/in.plate"),
                                          ("07-amr/in.free", "06-transparent/in.free")])
def test_amr_inputs_change_only_the_grid(ours, static):
    assert significant(ROOT / "tutorials" / ours) == significant(ROOT / "tutorials" / static)


def test_the_adapt_input_uses_the_specs_starting_constants():
    var = inputs.read_variables(ROOT / "tutorials/07-amr/in.adapt")
    got = amr.Rule(*(float(var[k]) for k in ("lam_div", "r_div", "floor", "face_m")))
    assert got == amr.RULE
    assert float(var["lam_n"]) == amr.LAMBDA_MIN_COUNT
