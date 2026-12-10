import pytest
from spartaplume import params


def test_study_matches_plate_unigas_2():
    s = params.load_study()
    assert (s.gas.name, s.gas.mass_kg, s.gas.diameter_m) == ("Ar", 6.63e-26, 4.17e-10)
    assert (s.gas.omega, s.gas.t_ref_K) == (0.74, 273.0)
    assert (s.exit_diameter_m, s.exit_temperature_K, s.speed_ratio) == (0.2, 300.0, 2.0)
    assert s.exit_speed_m_per_s == pytest.approx(706.9529287292854, rel=1e-12)
    assert s.knudsens == (100.0, 10.0, 1.0, 0.1, 0.01)
    assert s.standoffs_over_D == (25, 50, 100, 200, 400)


@pytest.mark.parametrize("kn, n0", [(100.0, 6.620077744383245e16), (0.01, 6.620077744383244e20)])
def test_exit_number_density(kn, n0):
    assert params.load_study().exit_number_density(kn) == pytest.approx(n0, rel=1e-12)


def test_exit_number_density_rejects_kn_outside_the_study():
    with pytest.raises(ValueError, match="0.001"):
        params.load_study().exit_number_density(0.001)


def test_mean_free_path_and_collision_time_at_the_kn001_exit():
    s = params.load_study()
    n0 = s.exit_number_density(0.01)
    assert s.mean_free_path(n0, 300.0) == pytest.approx(2.0e-3, rel=1e-9)
    assert s.collision_time(n0, 300.0) == pytest.approx(5.014348e-6, rel=1e-6)


def test_missing_rarefiedplume_names_the_path_and_the_variable(tmp_path, monkeypatch):
    monkeypatch.setenv("RAREFIEDPLUME_DIR", str(tmp_path / "nowhere"))
    with pytest.raises(params.RarefiedPlumeNotFound) as err:
        params.load_study()
    assert "nowhere" in str(err.value) and "RAREFIEDPLUME_DIR" in str(err.value)


def test_the_rarefiedplume_commit_the_tutorials_were_tested_against_is_recorded():
    commit = params.tested_commit()
    assert len(commit) == 40 and all(c in "0123456789abcdef" for c in commit)


def test_rarefiedplume_commit_is_the_checkouts_head():
    import subprocess
    head = subprocess.run(["git", "-C", str(params.rarefiedplume_dir()), "rev-parse", "HEAD"],
                          capture_output=True, text=True, check=True).stdout.strip()
    assert params.rarefiedplume_commit() == head


def test_load_case_reads_the_generated_plate_case():
    c = params.load_case("Kn100_zD25")
    assert (c.knudsen, c.x_max_m, c.half_span_m, c.standoff_m) == (100.0, 7.0, 19.07, 5.0)
    assert c.plate == params.Plate(5.0, 34.14, 11.88, 0.25, 300.0)
    assert (c.sphere_radii_m, c.n_theta_bins, c.theta_max_deg, c.planes) == ((1.0, 2.0, 4.0), 90, 90.0, ())
    assert (c.bands_y, c.bands_z) == (params.Bands(0.0, 17.07, 40), params.Bands(0.0, 5.94, 20))


def test_load_case_reads_the_free_twin():
    c = params.load_case("Kn100_free")
    assert c.plate is None and c.planes == (params.Plane(5.0, 17.07, 5.94),) and c.standoff_m == 5.0


def test_missing_case_names_the_path_and_the_generator():
    with pytest.raises(params.CaseNotFound) as err:
        params.load_case("Kn7_zD25")
    assert "Kn7_zD25" in str(err.value) and "generate_cases.py" in str(err.value)
