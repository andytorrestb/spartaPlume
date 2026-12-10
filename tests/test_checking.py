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


def passing(run_dir):
    report = checking.Report("t")
    report.add("x", 1.0, 1.0, "exact", True)
    return report


def test_main_for_names_the_rarefiedplume_commit_it_ran_against(tmp_path, capsys, monkeypatch):
    from spartaplume import params
    monkeypatch.setattr(params, "rarefiedplume_commit", lambda: "a" * 40)
    checking.main_for(passing, "x", ["check.py", str(tmp_path)])
    out = capsys.readouterr().out
    assert f"rarefiedPlume aaaaaaa" in out
    assert f"tested against {params.tested_commit()[:7]}" in out
    assert "differs" in out


def test_main_for_says_when_rarefiedplume_is_the_tested_commit(tmp_path, capsys, monkeypatch):
    from spartaplume import params
    monkeypatch.setattr(params, "rarefiedplume_commit", params.tested_commit)
    checking.main_for(passing, "x", ["check.py", str(tmp_path)])
    out = capsys.readouterr().out
    assert f"rarefiedPlume {params.tested_commit()[:7]}" in out and "differs" not in out


def test_demote_moves_matching_rows_to_notes_and_keeps_the_rest():
    r = checking.Report("t")
    r.add("A: capped", 3, 0, "exact", False)
    r.add("B: kept", 1, 1, "exact", True)
    assert r.demote("A: capped", "smoke run at maxlevel 4") == 1
    assert [row.quantity for row in r.rows] == ["B: kept"] and r.ok
    assert "not judged: smoke run at maxlevel 4" in r.notes[-1]
    assert r.notes[-1].startswith("A: capped: 3 (reference 0, allowed exact)")
