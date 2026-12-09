from spartaplume import checking, readers


def test_report_fails_if_any_row_fails():
    r = checking.Report("t")
    r.add("a", 1.0, 1.0, "exact", True)
    r.add("b", 2.0, 1.0, "exact", False)
    assert not r.ok and "FAIL" in r.render() and "PASS" in r.render()


def test_main_for_turns_incomplete_runs_into_exit_1(tmp_path, capsys):
    def check(run_dir):
        raise readers.IncompleteRun("no Loop time in log.sparta")
    assert checking.main_for(check, "x", ["check.py", str(tmp_path)]) == 1
    assert "run incomplete: no Loop time" in capsys.readouterr().err
