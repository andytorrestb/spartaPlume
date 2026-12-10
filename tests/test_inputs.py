from pathlib import Path

from spartaplume import inputs, params

FIX = Path(__file__).parent / "fixtures"
ROOT = Path(__file__).resolve().parents[1]


def test_read_variables_keeps_raw_text():
    assert inputs.read_variables(FIX / "in.guard_expr")["U0"] == "2*sqrt(2*1.380649e-23*300/6.63e-26)"


def test_good_input_has_no_problems():
    assert inputs.check_physics(FIX / "in.guard_good", params.load_study()) == []


def test_wrong_n0_is_caught():
    [problem] = inputs.check_physics(FIX / "in.guard_bad", params.load_study())
    assert problem.startswith("n0: 6.6e+16 in the input, 6.62008e+16 from plate-unigas-2")


def test_expression_in_a_guarded_variable_is_refused():
    assert inputs.check_physics(FIX / "in.guard_expr", params.load_study()) == [
        "U0: guarded value must be a literal number, got '2*sqrt(2*1.380649e-23*300/6.63e-26)'"]


def test_n0_without_kn_is_refused(tmp_path):
    f = tmp_path / "in.x"
    f.write_text("variable n0 equal 6.62008e16\n")
    assert inputs.check_physics(f, params.load_study()) == [
        "n0: defined without Kn, so its expected value is unknown"]


def test_data_files_match_the_study():
    assert inputs.read_vss(ROOT / "data/ar.vss") == {"Ar": (4.17e-10, 0.74, 273.0, 1.0)}
    assert inputs.read_species(ROOT / "data/ar.species") == {"Ar": 6.63e-26}


def test_guarded_variable_with_another_style_is_refused(tmp_path):
    f = tmp_path / "in.x"
    f.write_text("variable Kn equal 100.0\nvariable n0 index 6.6e16\n")
    assert inputs.check_physics(f, params.load_study()) == [
        "n0: guarded value must be defined as 'variable n0 equal <number>', got style 'index'"]


def test_named_case_with_matching_geometry_passes():
    assert inputs.check_physics(FIX / "in.guard_case_good", params.load_study()) == []


def test_named_case_with_wrong_geometry_lists_each_problem():
    problems = inputs.check_physics(FIX / "in.guard_case_bad", params.load_study())
    assert {p.split(":")[0] for p in problems} == {"Lx", "Tw", "Kn"}


def test_geometry_without_a_case_is_a_problem(tmp_path):
    path = tmp_path / "in.x"
    path.write_text("variable H equal 5.0\n")
    assert inputs.check_physics(path, params.load_study()) == ["H: defined without 'variable case string <name>'"]


def test_read_index_reads_index_variables(tmp_path):
    (tmp_path / "in.x").write_text("variable fnum index 1.593e11\nvariable n0 equal 1.0\n")
    assert inputs.read_index(tmp_path / "in.x") == {"fnum": "1.593e11"}
