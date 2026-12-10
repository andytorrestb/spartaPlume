from matplotlib.colors import to_hex

from spartaplume import figures, readers


def test_series_colors_are_the_validated_palette():
    assert (figures.SPARTA, figures.THEORY, figures.THIRD) == ("#257de0", "#f47230", "#00b894")


def test_diverging_map_runs_blue_through_gray_to_red():
    cmap = figures.diverging()
    assert [to_hex(cmap(v)) for v in (0.0, 0.5, 1.0)] == ["#257de0", "#efefef", "#ec4647"]


def test_sequential_map_runs_light_to_dark_blue():
    cmap = figures.sequential()
    assert [to_hex(cmap(v)) for v in (0.0, 1.0)] == ["#cce3fd", "#0e3d7e"]


def test_title_note_never_overlaps_the_title():
    # The title must sit above every line of the note, however many there are.
    import matplotlib.pyplot as plt
    figures.apply_style()
    fig, axes = plt.subplots(1, 3)
    for ax, note in zip(axes, (None, "one line", "first line\nsecond line")):
        figures.title(ax, "Title", note)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in axes[1:]:
        [note] = ax.texts
        assert ax.title.get_window_extent(renderer).y0 >= note.get_window_extent(renderer).y1
    plt.close(fig)


def test_main_for_turns_incomplete_runs_into_exit_1(tmp_path, capsys):
    def make(run_dir, out):
        raise readers.IncompleteRun("no Loop time in log.sparta")
    assert figures.main_for(make, "x", ["plot.py", str(tmp_path)]) == 1
    assert "run incomplete: no Loop time" in capsys.readouterr().err


def test_main_for_creates_the_figures_folder_and_lists_what_it_wrote(tmp_path, capsys):
    def make(run_dir, out):
        path = out / "a.png"
        path.write_bytes(b"png")
        return [path]
    assert figures.main_for(make, "x", ["plot.py", str(tmp_path)]) == 0
    assert str(tmp_path / "figures" / "a.png") in capsys.readouterr().out
