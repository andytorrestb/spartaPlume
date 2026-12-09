# Plan 1: Foundations and Tutorials 00–04 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build the `spartaPlume` repository's foundations (environment, physics source of truth, readers, check toolkit, SPARTA build) and the first five tutorials. The tutorials take the owner from building SPARTA to a collisionless Cai plume with sampling and restarts, each checked against a known answer.

**Architecture:** Hand-written SPARTA inputs (`tutorials/NN-name/in.*`) are the teaching artifacts. A small Python package `spartaplume` holds everything the checks share: study values read from `rarefiedPlume`, a physics guard over the inputs, log and dump readers, batch statistics, Cai cell averages, and the Pizza loader. SPARTA is built and every tutorial runs in WSL's own filesystem; the repository stays on `C:`.

**Tech Stack:** SPARTA 24Sep2025 (CMake preset `mpi_big`, Open MPI 4.1.6); Python 3.12 venv (numpy ≥ 2.0, scipy, PyYAML, pytest); `plumetools` from `../rarefiedPlume` (read-only, put on `sys.path`, never installed); SPARTA's `tools/pizza` and `tools/paraview`; bash.

**Spec:** `docs/superpowers/specs/2026-12-09-sparta-plate-study-design.md` (approved 2026-12-09). This is plan 1 of 4: plan 2 covers tutorials 05–07, plan 3 covers 08–09, plan 4 covers 10–11. Each is written after the previous one is done.

## Global Constraints

- SPARTA 24Sep2025 from `MS_Thesis/sparta.tar.gz`. Built with `cmake/presets/mpi_big.cmake` (`-DSPARTA_BIGBIG`, 64-bit cell IDs); binary `spa_mpi_big`.
- Physics values come from `rarefiedPlume/cases/plate-unigas-2` (`baseCase/case.yaml`, `study.yaml`) through `spartaplume.params`. A hand-typed value in a tutorial input is held to them by the physics guard (relative tolerance 1e-4).
- `rarefiedPlume` is never modified: no `pip install -e` of it, no files written into it.
- Built and run in WSL's own filesystem: build in `~/spartaPlume-build`, runs in `~/spartaPlume-runs/<tutorial>`; the repository stays at `/mnt/c/Users/andy9/Dev/MS_Thesis/spartaPlume`.
- Tutorials 00–04 run on the laptop in minutes each, on `NP` ranks (default 4).
- Each tutorial folder is `README.md` (the lesson), `in.<name>`, `run.sh` and `check.py`. `check.py` exits non-zero on a wrong answer and prints what it compared; the README states what is and is not established.
- Tutorial inputs are hand-written SPARTA. No Python generates or wraps them.
- Post-processing uses SPARTA's own `tools/pizza` (Python 3), never the `pizza-9Oct15` download.
- No claim of physical validation anywhere; check tolerances are statistical and stated with their reason.
- All Python runs in the venv `~/spartaPlume-venv` (Python 3.12). Unit tests need no SPARTA; tests that run SPARTA are marked `needs_sparta`.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **`rarefiedPlume` missing or moved:** `params.load_study()` must raise `RarefiedPlumeNotFound` naming the path it tried and `RAREFIEDPLUME_DIR`, not an import error (Task 1).
2. **SPARTA not built:** any `run.sh` must stop at once with exit code 2 and "run sparta/build.sh" on stderr, not a confusing `mpirun` error (Task 4).
3. **`check.py` on an unfinished or missing run:** it must print "run incomplete: …" and exit 1. It must never pass on partial data or crash with a traceback (Tasks 3 and 4).
4. **Stale outputs from an earlier run:** `run.sh` must empty the run directory first, so dumps from an old run never mix with new ones (Task 4).
5. **Windows line endings:** shell scripts, inputs and data files edited on Windows get CRLF and then fail in bash or SPARTA. `.gitattributes` forces LF, and a test fails on any CR byte (Task 1).

---

## File structure

```
spartaPlume/
  .gitignore  .gitattributes  README.md  pyproject.toml
  sparta/VERSION  sparta/build.sh  sparta/env.sh
  setup/venv.sh
  data/ar.species  data/ar.vss
  spartaplume/__init__.py
  spartaplume/params.py      study values from rarefiedPlume; plumetools on sys.path
  spartaplume/inputs.py      SPARTA variable/data-file parsing; the physics guard
  spartaplume/readers.py     log stats and dump readers; IncompleteRun
  spartaplume/stats.py       batch means
  spartaplume/checking.py    Report table + main_for() used by every check.py
  spartaplume/cai.py         Cai inflow rate and cell-averaged density
  spartaplume/pizza.py       loads SPARTA's tools/pizza modules under numpy 2
  tutorials/_lib.sh          require_spa, prepare_run_dir
  tutorials/00-build-and-run/      README.md run.sh check.py
  tutorials/01-box-of-argon/       README.md in.box run.sh check.py
  tutorials/02-collisions/         README.md in.collide run.sh check.py
  tutorials/03-plume/              README.md in.plume run.sh check.py
  tutorials/04-sampling-restart/   README.md in.fill in.sample grid.desc run.sh check.py
  tests/  test_params.py test_scripts.py test_inputs.py test_physics_guard.py
          test_readers.py test_stats.py test_checking.py test_cai.py test_pizza.py
          test_tutorials.py   fixtures/
```

Every command below runs **in WSL**, from the repository root
(`cd /mnt/c/Users/andy9/Dev/MS_Thesis/spartaPlume`), after `source sparta/env.sh`.

---

### Task 1: Repository skeleton, environment, and study values

**Files:**
- Create: `.gitignore`, `.gitattributes`, `README.md`, `pyproject.toml`, `sparta/VERSION`, `sparta/env.sh`, `setup/venv.sh`, `spartaplume/__init__.py`, `spartaplume/params.py`
- Test: `tests/test_params.py`, `tests/test_scripts.py`

**Interfaces:**
- Produces:
  - `params.rarefiedplume_dir() -> pathlib.Path`: `$RAREFIEDPLUME_DIR` if set, else `<repo>/../rarefiedPlume`. Raises `RarefiedPlumeNotFound` (a `FileNotFoundError`) when `cases/plate-unigas-2/baseCase/case.yaml` is not under it. Puts the directory on `sys.path[0]` so `plumetools` imports.
  - `params.load_study() -> Study`: re-reads the files on every call (no cache), so a
    changed `RAREFIEDPLUME_DIR` takes effect.
  - `Study`, a frozen dataclass with:
    - `gas: plumetools.nozzleplume.gas.VhsSpecies`
    - `exit_diameter_m: float`, `exit_temperature_K: float`, `speed_ratio: float`, `exit_speed_m_per_s: float`
    - `knudsens: tuple[float, ...]`, `standoffs_over_D: tuple[int, ...]`
  - Methods on `Study`:
    - `exit_number_density(kn: float) -> float`: `ValueError` naming `kn` if it is not in `knudsens`.
    - `mean_free_path(n: float, T: float) -> float` and `collision_time(n: float, T: float) -> float`: delegate to `plumetools.nozzleplume.gas` with the VHS convention.
  - `sparta/env.sh` exports:

    | variable | value |
    |---|---|
    | `SPARTA_VERSION` | `24Sep2025` |
    | `SPARTA_BUILD` | `$HOME/spartaPlume-build` |
    | `SPARTA_SRC` | `$SPARTA_BUILD/sparta-24Sep2025` |
    | `SPA` | `$SPARTA_BUILD/bin/spa` |
    | `SPARTA_TOOLS` | `$SPARTA_SRC/tools` |
    | `RUNS_DIR` | `$HOME/spartaPlume-runs` |
    | `SPARTAPLUME_ROOT` | the repository |

    It also activates `~/spartaPlume-venv` if present. Every variable already set keeps its value.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_params.py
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
```

```python
# tests/test_scripts.py
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]

def test_no_carriage_returns_in_scripts_inputs_or_data():
    files = [*ROOT.glob("**/*.sh"), *ROOT.glob("tutorials/*/in.*"), *ROOT.glob("data/*")]
    assert [str(p) for p in files if b"\r" in p.read_bytes()] == []
```

- [ ] **Step 2: Create the venv and run the tests to verify they fail**

`setup/venv.sh` creates `~/spartaPlume-venv` with `python3 -m venv` and runs `pip install -e ".[test]"` from the repository root.

`pyproject.toml`:
- package `spartaplume` 0.1.0, `requires-python >= 3.10`;
- dependencies `numpy>=2.0`, `scipy>=1.11`, `pyyaml>=6`; extra `test = ["pytest>=8"]`;
- pytest marker `needs_sparta: runs SPARTA (build it with sparta/build.sh first)`.

Run: `bash setup/venv.sh && source sparta/env.sh && pytest tests/test_params.py tests/test_scripts.py -v`
Expected: `test_params.py` FAILS (no module `spartaplume.params`); `test_scripts.py` passes.

- [ ] **Step 3: Implement `spartaplume/params.py`; write `.gitattributes`, `.gitignore`, `README.md`**

`load_study()`:
- reads `baseCase/case.yaml` with `plumetools.nozzleplume.config.load_case_config`;
- reads `kn_cases[*].Kn` and `standoffs_over_D` from `study.yaml`;
- takes the speed from `exitstate.from_config(cfg)`.

`exit_number_density(kn)` rebuilds the config with `dataclasses.replace(cfg, exit=dataclasses.replace(cfg.exit, knudsen=kn))` (the config is frozen) and returns `from_config(...).number_density_per_m3`.

The other files:
- `.gitattributes`: `* text=auto eol=lf`.
- `.gitignore`: `__pycache__/`, `*.egg-info/`, `.pytest_cache/`, `*.restart`, `dump.*`, `log.*`. Plus `!tests/fixtures/**`, so the fixtures are kept.
- `README.md`:
  - what this repository is, in two sentences from spec §1;
  - setup: `bash sparta/build.sh`, `bash setup/venv.sh`, `source sparta/env.sh`;
  - how to run a tutorial: `bash tutorials/NN-…/run.sh && python tutorials/NN-…/check.py`;
  - a "Tutorials" table (`#`, title, concept), empty for now.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `pytest tests/test_params.py tests/test_scripts.py -v`
Expected: 7 passed.

- [ ] **Step 5: Commit**

```bash
git add .gitignore .gitattributes README.md pyproject.toml sparta/VERSION sparta/env.sh setup/venv.sh spartaplume tests docs
git commit -m "feat: repository skeleton and study values from plate-unigas-2"
```

---

### Task 2: The physics guard and the argon data files

**Files:**
- Create: `spartaplume/inputs.py`, `data/ar.species`, `data/ar.vss`, `tests/fixtures/in.guard_good`, `tests/fixtures/in.guard_bad`, `tests/fixtures/in.guard_expr`
- Test: `tests/test_inputs.py`, `tests/test_physics_guard.py`

**Interfaces:**
- Consumes: `params.load_study() -> Study`.
- Produces:
  - `inputs.GUARDED = ("Kn", "n0", "T0", "S0", "U0", "D")`
  - `inputs.read_variables(path) -> dict[str, str]`: name to raw value text for every `variable NAME equal VALUE` line. Comments after `#` are dropped.
  - `inputs.check_physics(path, study) -> list[str]`: the problems, empty when the input agrees with the study. Expected values:

    | variable | must equal |
    |---|---|
    | `T0` | `study.exit_temperature_K` |
    | `S0` | `study.speed_ratio` |
    | `U0` | `study.exit_speed_m_per_s` |
    | `D` | `study.exit_diameter_m` |
    | `Kn` | one of `study.knudsens` |
    | `n0` | `study.exit_number_density(Kn)` |

    Problem messages:
    - mismatch: `f"{name}: {got:.6g} in the input, {want:.6g} from plate-unigas-2 (relative difference {rel:.1e} > 1e-4)"`
    - not a number: `f"{name}: guarded value must be a literal number, got {raw!r}"`
    - `n0` without `Kn`: `"n0: defined without Kn, so its expected value is unknown"`
  - `inputs.read_vss(path) -> dict[str, tuple[float, float, float, float]]`: species to `(diam, omega, tref, alpha)`.
  - `inputs.read_species(path) -> dict[str, float]`: species to mass in kg (the third column).

- [ ] **Step 1: Write the fixtures and failing tests**

`in.guard_good` holds:
```
variable Kn equal 100.0
variable n0 equal 6.62008e16
variable T0 equal 300.0
variable S0 equal 2.0
variable U0 equal 706.953
variable D equal 0.2
```
`in.guard_bad` is the same with `n0` = `6.6e16`. `in.guard_expr` is the same with `U0` = `2*sqrt(2*1.380649e-23*300/6.63e-26)`.

```python
# tests/test_inputs.py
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
    f = tmp_path / "in.x"; f.write_text("variable n0 equal 6.62008e16\n")
    assert inputs.check_physics(f, params.load_study()) == [
        "n0: defined without Kn, so its expected value is unknown"]

def test_data_files_match_the_study():
    assert inputs.read_vss(ROOT / "data/ar.vss") == {"Ar": (4.17e-10, 0.74, 273.0, 1.0)}
    assert inputs.read_species(ROOT / "data/ar.species") == {"Ar": 6.63e-26}
```

```python
# tests/test_physics_guard.py
from pathlib import Path
import pytest
from spartaplume import inputs, params
ROOT = Path(__file__).resolve().parents[1]

@pytest.mark.parametrize("path", sorted(ROOT.glob("tutorials/*/in.*")), ids=lambda p: p.parent.name + "/" + p.name)
def test_tutorial_inputs_carry_the_study_physics(path):
    assert inputs.check_physics(path, params.load_study()) == []
```

- [ ] **Step 2: Run to verify failure**

Run: `pytest tests/test_inputs.py tests/test_physics_guard.py -v`
Expected: `test_inputs.py` FAILS (no module `spartaplume.inputs`); `test_physics_guard.py` is skipped (no tutorial inputs yet).

- [ ] **Step 3: Implement `spartaplume/inputs.py` and write the data files**

`data/ar.species`:
```
Ar 40.0 6.63e-26 0 0 0 0 0 1.0 0
```
`data/ar.vss`:
```
Ar 4.17e-10 0.74 273.0 1.0
```
Give each data file a `#` header line naming its source: `rarefiedPlume/cases/plate-unigas-2/baseCase/case.yaml` gas section, VHS (α = 1).

- [ ] **Step 4: Run to verify pass**

Run: `pytest tests/test_inputs.py tests/test_physics_guard.py -v`
Expected: 6 passed, 1 skipped.

- [ ] **Step 5: Commit**

```bash
git add spartaplume/inputs.py data tests
git commit -m "feat: physics guard holding tutorial inputs to the study values"
```

---

### Task 3: Readers, batch statistics and the check toolkit

**Files:**
- Create: `spartaplume/readers.py`, `spartaplume/stats.py`, `spartaplume/checking.py`
- Create fixtures:
  - `tests/fixtures/log.free.mpi_1`: a copy of `$SPARTA_SRC/examples/free/log.11Sep23.mpi_1.free`, or of `../sparta-24Sep2025/...` before the build exists.
  - `tests/fixtures/dump.grid.500` and `tests/fixtures/dump.grid.1000`.
- Test: `tests/test_readers.py`, `tests/test_stats.py`, `tests/test_checking.py`

**Interfaces:**
- Produces:
  - `readers.IncompleteRun(RuntimeError)`.
  - `readers.read_log_stats(path) -> list[dict[str, numpy.ndarray]]`: one dict per `run` block, keyed by the stats header words (`Step`, `CPU`, `Np`, `Ncoll`, `c_temp`, `f_in[2]`, …). Raises `IncompleteRun` if the last block has no `Loop time` line.
  - `readers.Snapshot`, a frozen dataclass:
    - `step: int`
    - `kind: str` (`"ATOMS"`, `"CELLS"` or `"SURFS"`)
    - `box: numpy.ndarray` of shape (3, 2)
    - `columns: dict[str, numpy.ndarray]`, in file order
  - `readers.read_dump(pattern: str) -> list[Snapshot]`: every file matching the glob, all snapshots, sorted by step. Raises `IncompleteRun` when a snapshot has fewer rows than its `NUMBER OF` line.
  - `stats.batch_mean(values, n_batches: int, axis: int = 0) -> tuple[ndarray | float, ndarray | float]`: the mean of batch means and the standard error `std(batch means, ddof=1) / sqrt(n_batches)`. Contiguous equal batches along `axis`; the leading remainder is dropped. `ValueError` if `n_batches < 2` or fewer values than batches.
  - `checking.Report(title: str)`:
    - `.add(quantity: str, sparta: float, reference: float, allowed: str, ok: bool)`
    - `.note(text: str)`
    - `.ok -> bool` (all rows ok)
    - `.render() -> str`: a fixed-width table with a PASS or FAIL column, then the notes.
  - `checking.main_for(check: Callable[[Path], Report], tutorial: str, argv: list[str] | None = None) -> int`:
    - The run directory is `argv[1]` if given, else `$RUNS_DIR/<tutorial>`.
    - Prints `report.render()`; returns 0 if `report.ok`, else 1.
    - On `IncompleteRun` or `FileNotFoundError`, prints `run incomplete: <message>` to stderr and returns 1.

- [ ] **Step 1: Write the fixtures and failing tests**

`dump.grid.500` (`dump.grid.1000` is the same with `1000`, and the last column `3.0 4.0 5.0`):
```
ITEM: TIMESTEP
500
ITEM: NUMBER OF CELLS
3
ITEM: BOX BOUNDS oo oo oo
0 1
0 1
0 1
ITEM: CELLS id xlo xhi f_avg[1]
1 0 0.5 1.0
2 0.5 1 2.0
3 0 1 3.0
```

```python
# tests/test_readers.py
from pathlib import Path
import numpy as np, pytest
from spartaplume import readers
FIX = Path(__file__).parent / "fixtures"

def test_read_log_stats_free_example():
    [run] = readers.read_log_stats(FIX / "log.free.mpi_1")
    assert list(run["Step"]) == list(range(0, 1001, 100))
    assert set(run["Np"]) == {10000}
    assert np.all(run["c_temp"] == 273.86304)

def test_truncated_log_is_incomplete(tmp_path):
    (tmp_path / "log").write_text((FIX / "log.free.mpi_1").read_text().split("Loop time")[0])
    with pytest.raises(readers.IncompleteRun, match="Loop time"):
        readers.read_log_stats(tmp_path / "log")

def test_read_dump_grid():
    snaps = readers.read_dump(str(FIX / "dump.grid.*"))
    assert [s.step for s in snaps] == [500, 1000] and snaps[0].kind == "CELLS"
    assert list(snaps[0].columns) == ["id", "xlo", "xhi", "f_avg[1]"]
    np.testing.assert_allclose(snaps[1].columns["f_avg[1]"], [3.0, 4.0, 5.0])

def test_truncated_dump_is_incomplete(tmp_path):
    lines = (FIX / "dump.grid.500").read_text().splitlines()[:-1]
    (tmp_path / "dump.grid.500").write_text("\n".join(lines) + "\n")
    with pytest.raises(readers.IncompleteRun):
        readers.read_dump(str(tmp_path / "dump.grid.*"))
```

```python
# tests/test_stats.py
import numpy as np, pytest
from spartaplume import stats

def test_constant_series_has_zero_error():
    assert stats.batch_mean(np.full(100, 2.5), 10) == (2.5, 0.0)

def test_iid_normal_error_is_sigma_over_root_n():
    x = np.random.default_rng(1).normal(10.0, 2.0, 100_000)
    m, se = stats.batch_mean(x, 20)
    assert abs(m - 10.0) < 4 * se and se == pytest.approx(2.0 / np.sqrt(100_000), rel=0.4)

def test_leading_remainder_is_dropped():
    assert stats.batch_mean(np.r_[1000.0, np.ones(20)], 4)[0] == 1.0

def test_two_dimensional_along_axis_0():
    m, se = stats.batch_mean(np.tile([1.0, 2.0, 3.0], (100, 1)), 10)
    np.testing.assert_array_equal(m, [1.0, 2.0, 3.0])
    np.testing.assert_array_equal(se, [0.0, 0.0, 0.0])

@pytest.mark.parametrize("n, b", [(3, 5), (10, 1)])
def test_too_few_values_or_batches(n, b):
    with pytest.raises(ValueError):
        stats.batch_mean(np.ones(n), b)
```

```python
# tests/test_checking.py
from spartaplume import checking, readers

def test_report_fails_if_any_row_fails():
    r = checking.Report("t"); r.add("a", 1.0, 1.0, "exact", True); r.add("b", 2.0, 1.0, "exact", False)
    assert not r.ok and "FAIL" in r.render() and "PASS" in r.render()

def test_main_for_turns_incomplete_runs_into_exit_1(tmp_path, capsys):
    def check(run_dir):
        raise readers.IncompleteRun("no Loop time in log.sparta")
    assert checking.main_for(check, "x", ["check.py", str(tmp_path)]) == 1
    assert "run incomplete: no Loop time" in capsys.readouterr().err
```

- [ ] **Step 2: Run to verify failure**

Run: `pytest tests/test_readers.py tests/test_stats.py tests/test_checking.py -v`
Expected: FAIL (modules missing).

- [ ] **Step 3: Implement `readers.py`, `stats.py`, `checking.py`**

`read_log_stats` recognises a stats header as the line after which numeric rows follow, until `Loop time`. SPARTA writes the header words exactly as in `stats_style`, for example `Step CPU Np Natt Ncoll c_temp`. Warning lines inside a block are skipped.

- [ ] **Step 4: Run to verify pass**

Run: `pytest tests/test_readers.py tests/test_stats.py tests/test_checking.py -v`
Expected: 12 passed.

- [ ] **Step 5: Commit**

```bash
git add spartaplume/readers.py spartaplume/stats.py spartaplume/checking.py tests
git commit -m "feat: log/dump readers, batch means and the check toolkit"
```

---

### Task 4: Build SPARTA; tutorial 00 (build, run, read a log)

**Files:**
- Create: `sparta/build.sh`, `tutorials/_lib.sh`, `tutorials/00-build-and-run/{README.md,run.sh,check.py}`
- Modify: `README.md` (tutorial table row 00)
- Test: `tests/test_scripts.py` (add three tests), `tests/test_tutorials.py`

**Interfaces:**
- Consumes: `readers.read_log_stats`, `checking.Report`, `checking.main_for`.
- Produces:
  - `sparta/build.sh`:
    1. If `$SPARTA_SRC` is missing, extracts `${SPARTA_TARBALL:-$SPARTAPLUME_ROOT/../sparta.tar.gz}` into `$SPARTA_BUILD`. It refuses (exit 1) if the top directory is not `sparta-$(cat sparta/VERSION)`.
    2. Configures with `cmake -S $SPARTA_SRC/cmake -B $SPARTA_SRC/build -C $SPARTA_SRC/cmake/presets/mpi_big.cmake` and builds with `cmake --build … -j ${JOBS:-16}`.
    3. Links `$SPA` to the built `spa_mpi_big`.

    It is idempotent: a second run only rebuilds what changed.
  - `tutorials/_lib.sh` (sourced by every `run.sh`):
    - `require_spa`: exits 2 with `SPARTA not found at $SPA: run sparta/build.sh first` on stderr when `$SPA` is not executable.
    - `prepare_run_dir NAME`: sets `RUN=$RUNS_DIR/NAME`, deletes it, and recreates it empty.
    - `run_sparta INPUT [LOG]`: runs `mpirun -np ${NP:-4} $SPA -in INPUT -log LOG` inside `$RUN`.
  - Every `run.sh` starts with `set -euo pipefail`, then sources `_lib.sh`, runs `require_spa`, then `prepare_run_dir <folder name>`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_scripts.py (append)
import os, subprocess, sys

def test_run_sh_without_sparta_fails_fast(tmp_path):
    env = {**os.environ, "SPA": str(tmp_path / "no-spa"), "RUNS_DIR": str(tmp_path / "runs")}
    r = subprocess.run(["bash", str(ROOT / "tutorials/00-build-and-run/run.sh")],
                       env=env, capture_output=True, text=True)
    assert r.returncode == 2 and "sparta/build.sh" in r.stderr

def test_prepare_run_dir_removes_stale_outputs(tmp_path):
    runs = tmp_path / "runs"; (runs / "x").mkdir(parents=True); (runs / "x" / "dump.grid.9").write_text("old")
    r = subprocess.run(["bash", "-c", f'source "{ROOT}/tutorials/_lib.sh"; prepare_run_dir x; ls -A "$RUN"'],
                       env={**os.environ, "RUNS_DIR": str(runs)}, capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == ""

def test_check_on_an_empty_run_dir_reports_incomplete(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / "tutorials/00-build-and-run/check.py"), str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 1 and "run incomplete" in r.stderr
```

```python
# tests/test_tutorials.py
import os, subprocess, sys
from pathlib import Path
import pytest
pytestmark = pytest.mark.needs_sparta
ROOT = Path(__file__).resolve().parents[1]
TUTORIALS = ["00-build-and-run"]          # each later task appends its folder, in order

@pytest.mark.parametrize("name", TUTORIALS)
def test_tutorial_runs_and_its_check_passes(name):
    if not os.access(os.environ.get("SPA", ""), os.X_OK):
        pytest.skip("SPARTA not built (sparta/build.sh)")
    folder = ROOT / "tutorials" / name
    subprocess.run(["bash", str(folder / "run.sh")], check=True)
    r = subprocess.run([sys.executable, str(folder / "check.py")], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
```

- [ ] **Step 2: Run to verify failure**

Run: `pytest tests/test_scripts.py -v`
Expected: the three new tests FAIL (no `run.sh`, `_lib.sh` or `check.py`).

- [ ] **Step 3: Write `sparta/build.sh`, `_lib.sh`, and tutorial 00**

`run.sh`:
- copies `$SPARTA_SRC/examples/free/{in.free,ar.species}` into `$RUN`;
- runs it twice: `NP=1` writing `log.np1`, then `NP=4` writing `log.np4`.

`check.py` compares each log's `Step`, `Np` and `c_temp` columns with the shipped `log.11Sep23.mpi_1.free` / `log.11Sep23.mpi_4.free`:
- `Step` and `Np` must match exactly;
- `c_temp` must match to a relative 1e-6 (shipped logs print 8 significant digits).

It also reports, without testing, the measured `Particle-moves/CPUsec/proc` beside the shipped value.

The README teaches:
- what SPARTA is, and where its manual is (`$SPARTA_SRC/doc/Manual.html`; one `.txt` per command);
- what `build.sh` does, and why the `mpi_big` preset: 64-bit cell IDs for deep refinement, spec §3;
- `mpirun -np N spa -in FILE -log FILE`;
- a log, top to bottom: the echoed input, the setup summary, the stats table, `Loop time`, the performance lines, and the per-processor histograms;
- why the 1- and 4-rank runs match their own reference logs: a fixed `seed` and `comm/sort yes`;
- "established": the build runs and reproduces SPARTA's reference output; "not established": anything about our physics.

- [ ] **Step 4: Build SPARTA and run everything**

Run: `bash sparta/build.sh && source sparta/env.sh && pytest tests/test_scripts.py -v && pytest -m needs_sparta tests/test_tutorials.py -v`
Expected: `$SPA` exists; 4 passed in `test_scripts.py`; `test_tutorial_runs_and_its_check_passes[00-build-and-run]` PASSED.

- [ ] **Step 5: Commit**

```bash
git add sparta/build.sh tutorials README.md tests
git commit -m "feat: SPARTA build script and tutorial 00"
```

---

### Task 5: Tutorial 01, a box of argon

**Files:**
- Create: `tutorials/01-box-of-argon/{README.md,in.box,run.sh,check.py}`
- Modify: `tests/test_tutorials.py` (append `"01-box-of-argon"`), `README.md` (row 01)

**Interfaces:**
- Consumes: `checking`, `readers.read_log_stats`, `readers.read_dump`, `params.load_study`, `stats.batch_mean`.

**The input `in.box`** declares the guarded variables `Kn 0.1`, `n0 6.62008e19` and `T0 300.0`, and builds:
- a reflecting 0.1 m cube with a 10×10×10 grid;
- species `Ar` from `ar.species`, and a mixture at rest at `T0`;
- `global nrho ${n0}`, with `fnum` chosen for 100,000 particles;
- `create_particles` from density (no `n` argument), no `collide`;
- `compute temp`, and `stats_style step np c_temp` every 100 steps;
- `compute grid all <mix> n nrho` averaged by `fix ave/grid` over 1000 steps;
- `dump grid` of `id f_avg[*]` at step 1000, and `dump particle` of `id vx vy vz` at step 0;
- 1000 steps of `timestep 1e-6`.

`run.sh` copies `in.box` and `../../data/ar.species` into `$RUN`.

**The check** `check.py` reports four rows:
1. `Np` at step 0 within 4√E of E = n0·V/fnum (Poisson).
2. Kolmogorov–Smirnov test of the dumped speeds against `scipy.stats.maxwell(scale=sqrt(k·T0/m))`, passing at p ≥ 1e-3.
3. Mean `c_temp` within 4·T0·√(2/(3·Np)) of T0.
4. The mean over cells of the averaged `nrho` equals Np·fnum/V to a relative 1e-9 (SPARTA's density bookkeeping).

**README** teaches:
- every line of `in.box`, in order: `seed`, `dimension`, `global`, `boundary`, `create_box`, `create_grid`, `species`, `mixture`, `global nrho`/`fnum`, `create_particles`, `compute`/`fix`/`dump`, `stats`, `timestep`, `run`;
- SI units;
- what `fnum` means: one simulated particle stands for `fnum` real molecules, the token idea;
- why there is no flow and no collisions yet;
- "try this": raise `fnum` 10× and watch the rows' allowed bands widen;
- "established": SPARTA creates the Maxwellian gas and density the input asks for; "not established": collisions, flow.

- [ ] **Step 1: Append `"01-box-of-argon"` to `TUTORIALS` and run to verify failure**

Run: `pytest -m needs_sparta tests/test_tutorials.py -k 01 -v`
Expected: FAIL (no `run.sh`).

- [ ] **Step 2: Write `in.box`, `run.sh`, `check.py`, `README.md`**

- [ ] **Step 3: Run to verify pass**

Run: `pytest tests/test_physics_guard.py -v && pytest -m needs_sparta tests/test_tutorials.py -k 01 -v`
Expected: guard PASSED for `01-box-of-argon/in.box`; tutorial PASSED.

- [ ] **Step 4: Commit**

```bash
git add tutorials/01-box-of-argon tests/test_tutorials.py README.md
git commit -m "feat: tutorial 01, a box of argon"
```

---

### Task 6: Tutorial 02, collisions

**Files:**
- Create: `tutorials/02-collisions/{README.md,in.collide,run.sh,check.py}`
- Modify: `tests/test_tutorials.py` (append `"02-collisions"`), `README.md` (row 02)

**Interfaces:**
- Consumes: `params.Study.mean_free_path`, `Study.collision_time`, `stats.batch_mean`, the readers, `checking`.

**The input `in.collide`** declares `Kn 0.01`, `n0 6.62008e20` and `T0 300.0`. Settings:
- a reflecting 0.01 m cube with a 15×15×15 grid, so cells are 0.667 mm = λ0/3;
- `fnum` for 20 particles per cell (67,500 particles);
- `collide vss <mix> ar.vss`;
- `timestep 1.0e-6` (about 0.2 τ0);
- 2000 steps, with `stats 1` and `stats_style step np ncoll c_temp`;
- `compute grid … nrho` and `compute thermal/grid … temp`, averaged by `fix ave/grid all 1 2000 2000`;
- `compute lambda/grid f_avg[1] f_avg[2] lambda tau`;
- `dump grid` at step 2000 of `id f_avg[1] f_avg[2] c_lam[1] c_lam[2]`.

`run.sh` copies `../../data/ar.species` and `../../data/ar.vss`.

**The check** `check.py` reports these rows:
1. Collision rate: R_sim = mean(`Ncoll`)·fnum/(V·Δt), with the standard error from `batch_mean(Ncoll, 20)`, against R_theory = n0/(2·`study.collision_time(n0, T0)`) = 6.601136e25 m⁻³s⁻¹. Pass within 4 SE.
2. Temperature: the mean `c_temp` within 4 SE of 300 K. The first-half and second-half means must agree within 4·√(SE₁² + SE₂²), so there is no heating or cooling.
3. SPARTA's λ and τ against `study.mean_free_path` / `study.collision_time` evaluated at the same cell's averaged n and T. Every cell must match to a relative 1e-6: the formulas are the same.
4. The cell-mean λ against `study.mean_free_path(n0, 300.0)` = 2.000e-3 m, within 4 SE of the cell-to-cell scatter.

**README** teaches:
- what NTC collisions do inside a cell;
- the VSS/VHS parameters in `ar.vss` and why α = 1 is VHS;
- `collide`, `compute thermal/grid`, `compute lambda/grid`, and `knall` (preview of tutorial 07);
- why the cell is λ/3 and the step 0.2 τ (the DSMC accuracy rules, spec §7.4);
- the equilibrium collision-rate formula ν = 4 d² n √(π k T_ref/m) (T/T_ref)^(1−ω);
- "try this": cells of 2λ instead of λ/3. The equilibrium rate stays right, a reminder that cell-size errors show up in gradients, not in equilibrium;
- "established": SPARTA's collision rate and λ match VHS theory and `plumetools` at the Kn 0.01 exit state; "not established": anything with flow.

- [ ] **Step 1: Append `"02-collisions"` to `TUTORIALS` and run to verify failure**

Run: `pytest -m needs_sparta tests/test_tutorials.py -k 02 -v`
Expected: FAIL.

- [ ] **Step 2: Write `in.collide`, `run.sh`, `check.py`, `README.md`**

- [ ] **Step 3: Run to verify pass**

Run: `pytest tests/test_physics_guard.py -v && pytest -m needs_sparta tests/test_tutorials.py -k 02 -v`
Expected: PASS.

- [ ] **Step 4: Commit**

```bash
git add tutorials/02-collisions tests/test_tutorials.py README.md
git commit -m "feat: tutorial 02, collisions against VHS theory"
```

---

### Task 7: Cai inflow rate and cell-averaged density

**Files:**
- Create: `spartaplume/cai.py`
- Test: `tests/test_cai.py`

**Interfaces:**
- Consumes: `params.rarefiedplume_dir()` (puts `plumetools` on `sys.path`); `plumetools.cai2012.analytical.density_ratio(x, y, z, nozzle_radius_m, speed_ratio, *, n_radial, n_azimuthal)`.
- Produces:
  - `cai.inflow_rate(n: float, T: float, S: float, mass_kg: float, area_m2: float) -> float`: molecules per second through a face, n·F·A, with F = √(kT/2πm)·[e^(−S²) + √π S (1 + erf S)].
  - `cai.cell_average_density_ratio(lo, hi, nozzle_radius_m: float, speed_ratio: float, order: int = 3) -> numpy.ndarray`:
    - `lo` and `hi` have shape (N, 3) (or (3,)); the result is n/n0 averaged over each box, shape (N,).
    - Uses Gauss–Legendre nodes, `order` per axis, with `density_ratio` at `n_radial=32, n_azimuthal=64`.
    - Points are evaluated in chunks of at most 2000, sorted by x. `density_ratio` raises its quadrature order for the whole call as x → 0, so similar x values are kept together.
    - `ValueError` if any `lo[:, 0] <= 0`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_cai.py
import numpy as np, pytest
from spartaplume import cai, params
params.rarefiedplume_dir()
from plumetools.cai2012 import analytical
M = 6.63e-26

def test_inflow_rate_effusion_limit_is_n_cbar_over_4():
    assert cai.inflow_rate(1.0, 300.0, 0.0, M, 1.0) == pytest.approx(99.713870, rel=1e-6)

def test_inflow_rate_at_cai_exit():
    assert cai.inflow_rate(1.0, 300.0, 2.0, M, 1.0) == pytest.approx(707.125783, rel=1e-6)

def test_inflow_rate_is_linear_in_density_and_area():
    assert cai.inflow_rate(2.0, 300.0, 2.0, M, 3.0) == pytest.approx(6 * 707.125783, rel=1e-6)

def test_tiny_cell_average_equals_the_point_value():
    point = analytical.density_ratio(1.00005, 0.10005, 0.10005, 0.1, 2.0, n_radial=32, n_azimuthal=64)
    got = cai.cell_average_density_ratio([1.0, 0.1, 0.1], [1.0001, 0.1001, 0.1001], 0.1, 2.0)
    assert got[0] == pytest.approx(float(point), rel=1e-6)

def test_order_3_is_converged_for_a_0p05_m_cell_at_x_0p5():
    lo, hi = [0.5, 0.05, 0.0], [0.55, 0.1, 0.05]
    a = cai.cell_average_density_ratio(lo, hi, 0.1, 2.0, order=3)
    b = cai.cell_average_density_ratio(lo, hi, 0.1, 2.0, order=8)
    assert a[0] == pytest.approx(b[0], rel=1e-3)

def test_vectorised_shape_and_exit_plane_refused():
    lo = np.array([[0.5, 0, 0], [1.0, 0, 0]]); hi = lo + 0.05
    assert cai.cell_average_density_ratio(lo, hi, 0.1, 2.0).shape == (2,)
    with pytest.raises(ValueError):
        cai.cell_average_density_ratio([0.0, 0, 0], [0.05, 0.05, 0.05], 0.1, 2.0)
```

- [ ] **Step 2: Run to verify failure**

Run: `pytest tests/test_cai.py -v`
Expected: FAIL (no module `spartaplume.cai`).

- [ ] **Step 3: Implement `spartaplume/cai.py`**

- [ ] **Step 4: Run to verify pass**

Run: `pytest tests/test_cai.py -v`
Expected: 6 passed.

- [ ] **Step 5: Commit**

```bash
git add spartaplume/cai.py tests/test_cai.py
git commit -m "feat: Cai inflow rate and cell-averaged density"
```

---

### Task 8: Tutorial 03, the collisionless plume

**Files:**
- Create: `tutorials/03-plume/{README.md,in.plume,run.sh,check.py}`
- Modify: `tests/test_tutorials.py` (append `"03-plume"`), `README.md` (row 03)

**Interfaces:**
- Consumes: `cai.inflow_rate`, `cai.cell_average_density_ratio`, `params.load_study`, `stats.batch_mean`, the readers, `checking`.
- Produces: in `$RUNS_DIR/03-plume`, files `dump.grid.*` with 20 per-batch snapshots, columns `id xlo ylo zlo xhi yhi zhi f_avg[1] f_avg[2]` (mean particle count, nrho), and `log.sparta`. Tutorial 04's check reads these.

**The input `in.plume`** declares `Kn 100.0`, `n0 6.62008e16`, `T0 300.0`, `S0 2.0`, `U0 706.953` and `D 0.2`. Settings:
- **Domain:** the quarter domain `create_box 0 1 0 1 0 1` (metres), `boundary o ro ro`, `create_grid 20 20 20` (0.05 m cells).
- **Gas:** mixture `plume` of Ar with `vstream ${U0} 0 0 temp ${T0}`; `global nrho ${n0}`; `fnum 2.3e9` (about 2×10⁵ particles at steady state; adjust so the run stays under 5 minutes on 4 ranks).
- **Exit and collisions:** `region exit cylinder x 0 0 0.1 INF INF` (D/2 = 0.1); `fix in emit/face plume xlo region exit`; no `collide` (Kn 100 is collisionless, and Cai's solution has no collisions).
- **Timestep:** `timestep 1.0e-5`.
- **Fill:** 500 steps (about 3.5 transits of 1 m).
- **Sample:** 20 batches × 500 steps, from `fix avg ave/grid all 1 500 500 c_g[*] ave one` over `compute g grid all plume n nrho`, with `dump grid all 500 dump.grid.* id xlo ylo zlo xhi yhi zhi f_avg[*]`.
- **Balance outputs:** `compute bnd boundary plume n`, and during sampling `stats 1` with `stats_style step np f_in[1] f_in[2] c_bnd[1][1] c_bnd[2][1] c_bnd[4][1] c_bnd[6][1]`. Rows 1, 2, 4, 6 are the outflow faces xlo, xhi, yhi, zhi.

`run.sh` copies `../../data/ar.species`.

**The check** `check.py` reports:
1. **Insertion rate.** The mean `f_in[1]` per step against `cai.inflow_rate(n0, T0, S0, m, π·0.1²/4)·Δt/fnum`, within 4·√(mean/steps) (Poisson).
2. **Bookkeeping, exact.** Each stats row's `Np` is after that step's moves, and its
   counts are that step's. So over the sampling block's rows 1…N:
   Np(N) − Np(1) = Σ over rows 2…N of (`f_in[1]` − exits through xlo, xhi, yhi, zhi).
3. **Steady state.** The first-half and second-half means of `Np` agree within 4 combined SE.
4. **Density against Cai.** Compare in every cell with `xlo ≥ 0.25` m and a mean particle count ≥ 10:
   - z = (nrho/n0 − `cell_average_density_ratio`)/SE, with the SE from `batch_mean` over the 20 snapshots;
   - pass if max|z| < 6 and 0.8 ≤ rms(z) ≤ 1.3;
   - report the number of cells and the rms. An SE estimated from 20 batches makes z a Student t with 19 degrees of freedom, hence the band.

**README** teaches:
- `emit/face` and how the cylinder region makes the exit disk;
- what the emitted flux is: the drifting Maxwellian's inward flux, the same as uniGasFoam's nozzle patch and Cai's model;
- the `boundary` letters, and why `ro` on y and z makes the quarter domain (specular = mirror);
- why the free-molecular domain can be small (gas that leaves never returns);
- fill vs sample;
- `compute boundary` and the mass balance;
- comparing against Cai with cell averages, not centre values;
- "try this": `boundary o o o` and watch the density near y = 0 halve;
- "established": the plume SPARTA emits is Cai's collisionless plume; "not established": anything collisional, AMR or surfaces.

- [ ] **Step 1: Append `"03-plume"` to `TUTORIALS` and run to verify failure**

Run: `pytest -m needs_sparta tests/test_tutorials.py -k 03 -v`
Expected: FAIL.

- [ ] **Step 2: Write `in.plume`, `run.sh`, `check.py`, `README.md`**

- [ ] **Step 3: Run to verify pass**

Run: `pytest tests/test_physics_guard.py -v && pytest -m needs_sparta tests/test_tutorials.py -k 03 -v`
Expected: PASS. Note the wall time and keep it under 5 minutes on 4 ranks.

- [ ] **Step 4: Commit**

```bash
git add tutorials/03-plume tests/test_tutorials.py README.md
git commit -m "feat: tutorial 03, the collisionless plume against Cai"
```

---

### Task 9: Pizza loader; tutorial 04 (sampling, output, restarts, ParaView)

**Files:**
- Create: `spartaplume/pizza.py`, `tutorials/04-sampling-restart/{README.md,in.fill,in.sample,grid.desc,run.sh,check.py}`
- Modify: `tests/test_tutorials.py` (append `"04-sampling-restart"`), `README.md` (row 04)
- Test: `tests/test_pizza.py`

**Interfaces:**
- Consumes: everything from Tasks 3, 7 and 8, and tutorial 03's run directory.
- Produces: `pizza.load(name: str) -> types.ModuleType`.
  - Imports `$SPARTA_TOOLS/pizza/<name>.py`. `SPARTA_TOOLS` defaults to `~/spartaPlume-build/sparta-24Sep2025/tools`, else `../sparta-24Sep2025/tools` beside the repository.
  - First sets `numpy.float = float` if numpy lacks it: SPARTA's `dump.py` calls `np.float`, which numpy 1.24 removed.
  - Raises `FileNotFoundError` naming the directory when the tools are missing.

- [ ] **Step 1: Write the failing test**

```python
# tests/test_pizza.py
from pathlib import Path
import numpy as np, pytest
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
```

- [ ] **Step 2: Run to verify failure**

Run: `pytest tests/test_pizza.py -v`
Expected: FAIL (no module `spartaplume.pizza`).

- [ ] **Step 3: Implement `pizza.py`; run to verify pass**

Run: `pytest tests/test_pizza.py -v`
Expected: PASS. If Pizza's `vecs` signature differs, use the access its docstring gives; the assertion stays the same.

- [ ] **Step 4: Append `"04-sampling-restart"` to `TUTORIALS`, write the tutorial, and run**

`in.fill`:
- tutorial 03's setup, with the same guarded variables;
- the 500-step fill, then `write_restart plume.restart`;
- `stats` on the last step showing `np`.

`in.sample`:
- `read_restart plume.restart`;
- re-issue everything a restart does not carry (the README lists which commands: the emission fix, computes, fixes, dumps, `timestep`, `stats`; the builder confirms by testing);
- then tutorial 03's 20 × 500-step sampling.

`grid.desc` is the grid description `tools/paraview/grid2paraview.py` reads: `dimension 3`, `create_box 0 1 0 1 0 1`, `create_grid 20 20 20`.

`run.sh`:
1. runs `in.fill` to `log.fill`, then `in.sample` to `log.sample`;
2. then runs `/usr/bin/python3 $SPARTA_TOOLS/paraview/grid2paraview.py grid.desc plume_pv -r dump.grid.*`. That is the system Python, which has VTK 9.2.

`check.py` reports:
1. `Np` on the last step of `log.fill` equals `Np` on the first step of `log.sample`, exactly.
2. The restarted run's density against Cai, with tutorial 03's criterion.
3. The restarted run against tutorial 03's run, cell by cell: z = (a − b)/√(SE_a² + SE_b²), same criterion. If `$RUNS_DIR/03-plume` is missing, raise `FileNotFoundError("run tutorial 03 first")`.
4. `pizza.load("dump")` reads the last `dump.grid.*` and its `f_avg[2]` equals `readers.read_dump`'s, exactly.
5. The ParaView output `plume_pv*` exists and is non-empty.

**README** teaches:
- the output family: `stats` for global numbers, `dump grid/particle/surf` for per-cell, per-particle or per-element numbers, `fix ave/grid` for time averages (`ave one` vs `ave running`);
- what a restart file carries (grid, particles, species, mixtures, surfaces) and what must be re-issued;
- reading dumps with Pizza (`pizza.load("dump")`, `tselect`, `vecs`) next to `spartaplume.readers`;
- opening `plume_pv` in ParaView 6.1 on Windows through `\\wsl$\Ubuntu\home\<user>\spartaPlume-runs\04-sampling-restart`, and slicing it at z = 0;
- "established": runs survive a restart without changing the answer, and every tool reads the same numbers; "not established": restarts of adapted grids (plan 2).

Run: `pytest tests/test_physics_guard.py -v && pytest -m needs_sparta tests/test_tutorials.py -v`
Expected: all five tutorials PASSED, in order.

- [ ] **Step 5: Full verification and commit**

Run: `pytest -m "not needs_sparta" -v && pytest -m needs_sparta -v`
Expected: every test passes; no test skipped except as `SPARTA not built` (none, after Task 4).

```bash
git add spartaplume/pizza.py tutorials/04-sampling-restart tests README.md
git commit -m "feat: tutorial 04, sampling, restarts, Pizza and ParaView"
```
