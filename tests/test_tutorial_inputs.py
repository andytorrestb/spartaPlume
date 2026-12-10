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


def test_the_adapt_loop_stops_on_cells_changed_not_on_the_net_count():
    # Refining 100 cells and coarsening 100 parents leaves ngrid where it was: the stop
    # must count both, from fix adapt's two counters, not compare ngrid before and after.
    text = (ROOT / "tutorials" / "07-amr" / "in.adapt").read_text(encoding="utf-8")
    loop = text.split("# --- Adapt by hand")[1].split("# --- Startup")[0]
    assert "f_adp[1]" in loop and "f_adp[2]" in loop
    assert "v_after-v_before" not in loop


def test_the_adapt_step_leaves_a_margin_under_the_checked_transit_limit():
    # dt/reset sets the step from one window's averages; the check judges it against a
    # later window's. A step set at exactly one transit would pass or fail on that noise.
    t07 = checking.tutorial_module("07-amr")
    text = (ROOT / "tutorials" / "07-amr" / "in.adapt").read_text(encoding="utf-8")
    [line] = [ln for ln in text.splitlines() if ln.split()[:3] == ["compute", "step", "dt/grid"]]
    assert float(line.split()[4]) <= 0.9 * t07.DT_TRANSIT_MAX


# --- tutorial 08: four case inputs, two shared bodies

T08 = ROOT / "tutorials" / "08-scaling"
CASES08 = {"Kn100_zD25": "plate", "Kn100_free": "free", "Kn0p1_zD25": "plate", "Kn0p1_free": "free"}
KINDS08 = ["plate", "free"]


def code_lines(path):
    """The file's lines without comments or blank lines, runs of spaces collapsed to one."""
    return [" ".join(line.split()) for line in inputs._lines(path)]


def unfenced(path):
    """The text with every '# --- begin X' ... '# --- end X' block removed."""
    out, inside = [], False
    for line in Path(path).read_text().splitlines():
        if line.startswith("# --- begin "):
            assert not inside, f"{path.name}: nested fence"
            inside = True
        elif line.startswith("# --- end "):
            assert inside, f"{path.name}: an end without a begin"
            inside = False
        elif not inside:
            out.append(line)
    assert not inside, f"{path.name}: a fence is never closed"
    return "\n".join(out)


def test_08_bodies_differ_only_inside_their_fences():
    assert unfenced(T08 / "plate.body") == unfenced(T08 / "free.body")


@pytest.mark.parametrize("kind", KINDS08)
def test_08_bodies_carry_tutorial_07s_rule(kind):
    v = inputs.read_variables(T08 / f"{kind}.body")
    assert amr.Rule(*(float(v[k]) for k in ("lam_div", "r_div", "floor", "face_m"))) == amr.RULE


@pytest.mark.parametrize("kind", KINDS08)
def test_08_trusts_lambda_only_where_cells_average_two_particles_a_step(kind):
    # One molecule that stays in a cell for a whole window averages exactly 1 particle a
    # step and has a temperature of roundoff, so its lambda collapses: 07's gate of 1
    # trusted it (tutorial 08's Kn = 0.1 smoke found 15 such cells per case).
    assert float(inputs.read_variables(T08 / f"{kind}.body")["lam_n"]) == 2.0


@pytest.mark.parametrize("kind", KINDS08)
def test_08_step_leaves_a_margin_under_both_checked_limits(kind):
    # As tutorial 07's transit margin: the step is set from one window and judged on a
    # later one. At Kn = 0.1 the collision time sets it, so it needs the margin too.
    t07 = checking.tutorial_module("07-amr")
    [line] = [l for l in code_lines(T08 / f"{kind}.body") if l.split()[:3] == ["compute", "step", "dt/grid"]]
    transit, collision = float(line.split()[4]), float(line.split()[5])
    assert transit <= 0.9 * t07.DT_TRANSIT_MAX and collision <= 0.9 * t07.DT_TAU_MAX


@pytest.mark.parametrize("kind", KINDS08)
def test_08_full_numerics_are_the_spec_values(kind):
    i = inputs.read_index(T08 / f"{kind}.body")
    assert (i["mode"], int(i["maxlevel"]), float(i["startup_transits"]), float(i["sample_transits"]),
            int(i["n_batches"])) == ("full", 10, 6.0, 3.0, 20)


@pytest.mark.parametrize("case,kind", CASES08.items())
def test_08_case_inputs_hold_only_the_case(case, kind):
    lines = code_lines(T08 / f"in.{case}")
    assert lines[-1] == f"include {kind}.body"
    assert all(line.split()[0] == "variable" for line in lines[:-1])
    assert inputs.read_strings(T08 / f"in.{case}")["case"] == case


@pytest.mark.parametrize("case", CASES08)
def test_08_fnum_puts_twenty_particles_in_the_finest_exit_cell(case):
    v, i = inputs.read_variables(T08 / f"in.{case}"), inputs.read_index(T08 / f"in.{case}")
    Kn, n0, D = (float(v[k]) for k in ("Kn", "n0", "D"))
    want = amr.exit_fnum(n0, Kn * D, (7.0 / 15, 19.07 / 41, 19.07 / 41))
    assert float(i["fnum"]) == pytest.approx(want, rel=1e-3)


def test_08_seeds_differ_between_cases():
    seeds = [inputs.read_index(T08 / f"in.{c}")["seed0"] for c in CASES08]
    assert len(set(seeds)) == len(seeds)


@pytest.mark.parametrize("kind", KINDS08)
def test_08_what_a_restart_does_not_carry_comes_after_setup(kind):
    lines = code_lines(T08 / f"{kind}.body")
    setup = lines.index("label setup")
    needed = ["collide vss", "surf_collide", "surf_modify", "region exit", "fix in emit/face",
              "compute g grid", "fix avg ave/grid"]          # free.body's probes need surf_collide too
    for start in needed:
        where = [k for k, line in enumerate(lines) if line.startswith(start)]
        assert where and min(where) > setup, start


@pytest.mark.parametrize("kind", KINDS08)
def test_08_the_sampling_window_is_decided_once(kind):
    lines = code_lines(T08 / f"{kind}.body")
    lo, hi = lines.index("label startup_done"), lines.index("label sampling")
    for name in ("B", "S_start"):
        where = [k for k, line in enumerate(lines) if line.split()[:2] == ["variable", name]]
        assert where and all(lo < k < hi for k in where), name


@pytest.mark.parametrize("kind", KINDS08)
def test_08_bodies_never_redefine_the_case_physics(kind):
    # The case input sets these (S0 is the speed ratio); a body that reused a name would
    # change the case for every line after it, and for a check that reads both files.
    case = next(c for c, k in CASES08.items() if k == kind)
    physics = set(inputs.read_variables(T08 / f"in.{case}"))
    defined = {line.split()[1] for line in code_lines(T08 / f"{kind}.body") if line.startswith("variable ")}
    assert physics & defined == set()


@pytest.mark.parametrize("kind", KINDS08)
def test_08_halts_on_the_wall_clock_never_tlimit(kind):
    lines = [" ".join(line.split()) for line in code_lines(T08 / f"{kind}.body")]
    assert not any("tlimit" in line for line in lines) and "variable wallnow equal wall" in lines


@pytest.mark.parametrize("kind", KINDS08)
def test_08_bodies_end_at_the_end_of_the_file_never_quit(kind):
    # SPARTA's quit exits with status 1 (Error::done), so a finished or halted
    # segment would look like a crash; every path jumps to the last line instead.
    lines = code_lines(T08 / f"{kind}.body")
    assert not any(line.split()[0] == "quit" for line in lines) and lines[-1] == "label end"


@pytest.mark.parametrize("kind", KINDS08)
def test_08_stats_reach_the_log_at_once_so_a_killed_job_keeps_its_rows(kind):
    # The check reads a killed segment's rows up to the next resume; SPARTA buffers the
    # log unless told to flush, and a restart does not carry the setting.
    lines = code_lines(T08 / f"{kind}.body")
    assert lines.index("stats_modify flush yes") > lines.index("label setup")


@pytest.mark.parametrize("kind", KINDS08)
def test_08_flows_records_the_net_change_a_step(kind):
    # fix ave/time writes %g (6 digits), so a batch mean of ~1e5 insertions a step cannot
    # give the batch's total to the particle; the net change, near zero, can.
    lines = code_lines(T08 / f"{kind}.body")
    assert "variable net equal v_inj-v_out" in lines
    [flows] = [line for line in lines if line.startswith("fix flows ave/time")]
    assert flows.split()[6:9] == ["v_inj", "v_out", "v_net"]


def test_08_plate_samples_tutorial_05s_columns():
    five = checking.tutorial_module("05-plate").COLUMNS
    [line] = [l for l in code_lines(T08 / "plate.body") if l.startswith("compute loads surf")]
    assert tuple(line.split()[5:]) == five
