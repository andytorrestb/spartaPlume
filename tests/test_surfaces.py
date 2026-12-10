from collections import Counter

import numpy as np
import pytest

from spartaplume import params, surfaces

P = params.Plate(5.0, 34.14, 11.88, 0.25, 300.0)


def test_plate_is_watertight_with_outward_normals():
    s = surfaces.plate(P, 80, 40)
    edges = Counter(tuple(t[[i, (i + 1) % 3]]) for t in s.triangles for i in range(3))
    assert all(edges[(b, a)] == 1 for (a, b), n in edges.items() if n == 1) and max(edges.values()) == 1
    volume = np.sum(np.einsum("ij,ij->i", s.centroids(), s.normals()) * s.areas()) / 3.0
    assert volume == pytest.approx(34.14 * 11.88 * 0.25, rel=1e-12)


def test_plate_upstream_face_is_tiled_by_the_bands():
    s = surfaces.plate(P, 80, 40)
    up = np.isclose(s.centroids()[:, 0], 5.0)
    assert up.sum() == 2 * 80 * 40 and np.allclose(s.normals()[up], [-1, 0, 0])
    assert len(s.triangles) == 13280


@pytest.mark.parametrize("tally, sign", [("outward", -1), ("inward", 1)])
def test_hemisphere_normals_face_against_the_tallied_crossing(tally, sign):
    s = surfaces.hemisphere(2.0, 90, 72, tally)
    assert np.all(sign * np.einsum("ij,ij->i", s.normals(), s.centroids()) > 0)


def test_hemisphere_triangles_each_lie_in_one_theta_bin():
    s = surfaces.hemisphere(1.0, 90, 72, "outward")
    assert np.allclose(np.linalg.norm(s.points, axis=1), 1.0, rtol=0, atol=1e-12)
    theta = np.degrees(np.arccos(np.clip(s.points[s.triangles][..., 0], -1, 1)))
    assert np.all(theta.max(axis=1) - np.floor(theta.min(axis=1) + 1e-9) <= 1.0 + 1e-9)
    assert len(s.triangles) == 72 + 89 * 72 * 2
    assert s.areas().sum() == pytest.approx(2 * np.pi, rel=2e-3)


def test_hemisphere_rejects_meridians_off_the_symmetry_planes():
    with pytest.raises(ValueError, match="multiple of 4"):
        surfaces.hemisphere(1.0, 90, 70, "outward")


def test_forward_rectangle_faces_upstream():
    s = surfaces.rectangle(params.Plane(5.0, 17.07, 5.94), 80, 40, "forward")
    assert np.allclose(s.normals(), [-1, 0, 0]) and s.areas().sum() == pytest.approx(4 * 17.07 * 5.94)


def test_written_file_counts_match_its_body(tmp_path):
    surfaces.write(surfaces.plate(P, 4, 2), tmp_path / "p.surf", "plate")
    lines = (tmp_path / "p.surf").read_text().splitlines()
    n_pts, n_tri = int(lines[2].split()[0]), int(lines[3].split()[0])
    body = [l for l in lines if l and l[0].isdigit() and len(l.split()) == 4]
    assert len(body) == n_pts + n_tri


def test_case_files_name_what_each_case_needs():
    assert sorted(surfaces.case_files(params.load_case("Kn100_zD25"))) == [
        "plate.surf", "sphere1m_inward.surf", "sphere1m_outward.surf", "sphere2m_inward.surf",
        "sphere2m_outward.surf", "sphere4m_inward.surf", "sphere4m_outward.surf"]
    free = surfaces.case_files(params.load_case("Kn100_free"))
    assert "plate.surf" not in free and {"plane_forward.surf", "plane_backward.surf"} <= set(free)
