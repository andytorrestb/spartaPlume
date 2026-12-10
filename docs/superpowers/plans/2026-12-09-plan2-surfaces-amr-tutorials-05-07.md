# Plan 2: Surfaces, Transparent Probes and AMR (Tutorials 05–07) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Tutorials 05–07 take the owner from the collisionless plume to the study's plate case:
- **05:** a diffuse plate. Its pressure, shear and heat-flux maps and totals are checked against Cai's collisionless plate loads.
- **06:** transparent probes in the plate-free twin. Its angular mass flux dṁ/dΩ, θ50/θ90 and capture fraction are checked against Cai.
- **07:** the grid adapted by the study's resolution rules (§7.4). It shows every cell meets the rules, and that 05 and 06 come out unchanged on the adapted grid.

**Architecture:**
- **Geometry from rarefiedPlume.** Each tutorial input names its generated `plate-unigas-2` case (`variable case string Kn100_zD25`). `spartaplume.params.load_case` reads that case's `case.yaml`, so every geometric value comes from rarefiedPlume.
- **Surface files.** `spartaplume.surfaces` writes the plate, the hemispheres and the virtual plane as whole objects. SPARTA clips them to the quarter domain.
- **Checks.** The checks name surface elements by their dumped geometry, never by ID, because `clip` renumbers IDs. They compare against `plumetools.plateugf.caiplate`, averaged over each sampled element.
- **The resolution rules.** They become one grid-style SPARTA variable, the ratio Δ/target. One adapt command refines and coarsens on it, and `spartaplume.amr` recomputes it independently for the check.

**Tech Stack:** SPARTA 24Sep2025 (`mpi_big`, `spa_mpi_big`); Python 3.12 venv (numpy, scipy, PyYAML, matplotlib, pytest); `plumetools` from `../rarefiedPlume` (read-only); bash in WSL.

**Spec:** `docs/superpowers/specs/2026-12-09-sparta-plate-study-design.md` (approved 2026-12-09). This is plan 2 of 4: plan 1 (00–04) is merged at `e6776c0`; plan 3 covers 08–09, plan 4 covers 10–11.

## Global Constraints

Carried over from plan 1:
- SPARTA 24Sep2025, `mpi_big`.
- `rarefiedPlume` is read, never modified.
- Builds and runs happen in WSL's own filesystem: `$RUNS_DIR/<tutorial>`, run by `tutorials/_lib.sh`.
- All Python runs in `~/spartaPlume-venv`. Tests that run SPARTA are marked `needs_sparta`.
- Tutorial inputs are hand-written SPARTA.
- `check.py` exits non-zero on a wrong answer. It never passes on partial data: `IncompleteRun` → "run incomplete: …", exit 1.
- Tolerances are statistical, and each states its reason. No claim of physical validation.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

New in plan 2:
- **The case is named in the input.** Every new tutorial input names its generated case: `variable case string <name>`, a directory of `rarefiedPlume/cases/plate-unigas-2/Cases/`.
  - The physics guard holds `Kn`, `n0`, `H`, `Lx`, `Ls`, `Tw`, `Py` and `Pz` to that case (relative tolerance 1e-4).
- **Surface files are generated, never hand-written.** They come from `spartaplume.surfaces` and are written into the run directory by `run.sh`.
- **The refinement constants are the spec's starting values (§7.4):**
  - λ/3;
  - r/20;
  - a 0.01 m floor on the geometric term only;
  - 0.08 m at the plate's upstream face.

  Laptop coarsening changes only the background cell, `maxlevel`, `fnum` and run length (§7.9).
- **Collisions.** Kn = 100 runs (05, 06, and 07's `plate`/`free`) have **no `collide` command**: Cai's collisionless solution is then the exact reference. Collisions return in 07's Kn = 1 run.
- **Shared numerics.** One background grid, `create_grid 15 41 41` on the z/D = 25 box (7 × 19.07 × 19.07 m, cells ≈ 0.467 m), is used by 05, 06 and all of 07.
  - Kn = 100 runs use `fnum 2.3e10` and `timestep 1.0e-4`. They fill for 600 steps, then sample 20 batches of 100 steps.
- **Laptop budget at NP = 4:** 05 and 06 under 5 minutes each; 07 under 15 minutes in total.

## Review Focus

1. **A transparent probe tallying the wrong direction.** In SPARTA a transparent element counts only particles that arrive on its outward face, so an "outward" tally needs inward normals.
   - In the free twin, an inward-tallying sphere and a backward-tallying plane must read exactly 0.
   - Covered by 06's exact rows and by unit tests of the normals (Task 2).
2. **Elements identified by ID after `clip`.** `clip` renumbers element IDs, so a check that maps by ID silently compares the wrong elements.
   - Covered by unit tests that classify shuffled dump rows (Tasks 4 and 5).
3. **The generated case missing or renamed** (Cases/ not generated, or a newer rarefiedPlume).
   - `load_case` must raise `CaseNotFound` naming the path and `generate_cases.py`; a bare `KeyError` or `yaml` error is wrong.
   - Covered by a unit test (Task 1).
4. **The pre-averaging snapshot counted as a batch.** A dump writes at the step it is defined, before any averaging, and that snapshot is all zeros.
   - `readers.batches` takes only snapshots after the fill and requires exactly 20.
   - Covered by a unit test with a zero snapshot (Task 3).
5. **Coarsening undoing the plate-face refinement, or an adapt loop that never stops.** The face term is part of the ratio, so coarsening respects it, and the loop is bounded at 10 passes. 07's check then verifies the outcome:
   - every cell meets the rule or is at `maxlevel`;
   - every cell cut by the face is ≤ 0.08 m.

   Covered by a unit test of `amr.target_size` on a cell straddling the face (Task 6).

---

## File structure

```
spartaplume/params.py      + Plate, Plane, Bands, Case, load_case(), CaseNotFound
spartaplume/inputs.py      + read_strings(); the guard checks the named case
spartaplume/surfaces.py    NEW  plate box, hemispheres, rectangles; SPARTA writer; CLI
spartaplume/cai.py         + exit_flow(), plate_rectangle_averages(), angular_mass_flow(), injected_mass_rate()
spartaplume/checking.py    + FALSE_ALARM, max_z_limit(), add_z_rows(), add_z_row(), tutorial_module()
spartaplume/readers.py     + batches(), triangles()
spartaplume/amr.py         NEW  the §7.4 rule: cell_size(), target_size(), level(), step limits
tutorials/_lib.sh          + write_surfaces INPUT
tutorials/05-plate/        README.md in.plate run.sh check.py plot.py
tutorials/06-transparent/  README.md in.free run.sh check.py plot.py
tutorials/07-amr/          README.md in.adapt in.plate in.free run.sh check.py plot.py
tests/                     test_params.py test_inputs.py test_surfaces.py test_cai.py test_z_rows.py
                           test_readers.py test_amr.py test_tutorial_inputs.py test_tutorials.py  fixtures/
```

Every command below runs **in WSL**, from the repository root, after `source sparta/env.sh`.

---

### Task 1: Cases from rarefiedPlume, and the guard over them

**Files:**
- Modify: `spartaplume/params.py`, `spartaplume/inputs.py`
- Create: `tests/fixtures/in.guard_case_good`, `tests/fixtures/in.guard_case_bad`
- Test: `tests/test_params.py`, `tests/test_inputs.py`

**Interfaces:**
- Consumes: `params.load_study() -> Study`, `params.rarefiedplume_dir()`.
- Produces:
  - `params.Plate(standoff_m, size_y_m, size_z_m, thickness_m, temperature_K)`. Frozen, floats: the whole plate, centred on the x axis.
  - `params.Plane(x_m, half_y_m, half_z_m)` and `params.Bands(lo_m, hi_m, n)`. Both frozen.
  - `params.Case`, frozen:
    - `name: str`, `knudsen: float`, `plate: Plate | None`, `x_max_m: float`, `half_span_m: float`;
    - `sphere_radii_m: tuple[float, ...]`, `n_theta_bins: int`, `theta_max_deg: float`;
    - `planes: tuple[Plane, ...]`, `bands_y: Bands`, `bands_z: Bands`;
    - property `standoff_m`: the plate's stand-off, or `planes[0].x_m` for a free twin.
  - `params.load_case(name: str) -> Case`:
    - reads `<rarefiedplume_dir()>/cases/plate-unigas-2/Cases/<name>/case.yaml`;
    - raises `params.CaseNotFound` (a `FileNotFoundError`) naming that path and `generate_cases.py` when it is missing;
    - raises `ValueError` if `y_half_m != z_half_m`.
  - `inputs.read_strings(path) -> dict[str, str]` for `variable NAME string VALUE` lines.
  - `inputs.CASE_GUARDED = ("H", "Lx", "Ls", "Tw", "Py", "Pz")`. `check_physics` holds them to the named case:

    | variable | value it must equal |
    |---|---|
    | `H` | `standoff_m` |
    | `Lx` | `x_max_m` |
    | `Ls` | `half_span_m` |
    | `Tw` | `plate.temperature_K` |
    | `Py` | `plate.size_y_m / 2` |
    | `Pz` | `plate.size_z_m / 2` |

    It also checks `Kn == case.knudsen`. A free twin that defines `Tw`, `Py` or `Pz` is a problem. So is any of these names without a `case`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_params.py (append)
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
```

```python
# tests/test_inputs.py (append)
def test_named_case_with_matching_geometry_passes():
    assert inputs.check_physics(FIXTURES / "in.guard_case_good", params.load_study()) == []

def test_named_case_with_wrong_geometry_lists_each_problem():
    problems = inputs.check_physics(FIXTURES / "in.guard_case_bad", params.load_study())
    assert {p.split(":")[0] for p in problems} == {"Lx", "Tw", "Kn"}

def test_geometry_without_a_case_is_a_problem(tmp_path):
    path = tmp_path / "in.x"
    path.write_text("variable H equal 5.0\n")
    assert inputs.check_physics(path, params.load_study()) == ["H: defined without 'variable case string <name>'"]
```

The fixtures:
- `in.guard_case_good`: `variable case string Kn100_zD25` and every guarded value right (`Kn 100.0`, `n0 6.62008e16`, `H 5.0`, `Lx 7.0`, `Ls 19.07`, `Tw 300.0`, `Py 17.07`, `Pz 5.94`).
- `in.guard_case_bad`: the same file, but `Kn 1.0` (the case is Kn 100), `Lx 7.5` and `Tw 350.0`, with `n0 6.62008e18` so that Kn 1 has the right n0.

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/test_params.py tests/test_inputs.py -v`
Expected: the six new tests FAIL (`AttributeError: ... load_case` / guard returns `[]`); the old ones pass.

- [ ] **Step 3: Implement** `load_case` with `yaml.safe_load`:
  - geometry from `plate`, `domain` and `plate_diagnostics`;
  - Knudsen from `exit.knudsen`.

  `check_physics` keeps its plan-1 rules, then adds the case rules.
  - The case rules use the same literal-number, equal-style and 1e-4 machinery, with `_mismatch`'s message format.
  - The Kn-against-case message is `Kn: <got> in the input, <want> from case <name>`.

- [ ] **Step 4: Run to verify they pass**

Run: `pytest tests/ -m "not needs_sparta" -q`
Expected: all pass. In particular, `test_physics_guard.py` still passes on tutorials 01–04, which name no case.

- [ ] **Step 5: Commit** — `git commit -m "feat: generated plate-unigas-2 cases, and the guard over their geometry"`

---

### Task 2: Surface files

**Files:**
- Create: `spartaplume/surfaces.py`, `tests/test_surfaces.py`
- Modify: `tutorials/_lib.sh` (add `write_surfaces`)

**Interfaces:**
- Consumes: `params.Plate`, `params.Plane`, `params.Case`, `params.load_case`.
- Produces:
  - `Surface(points: np.ndarray (N, 3), triangles: np.ndarray (M, 3) int, 0-based)`, frozen, with methods:
    - `normals() -> (M, 3)`, unit vectors by the right-hand rule `(p2-p1) x (p3-p1)`;
    - `centroids() -> (M, 3)`;
    - `areas() -> (M,)`.
  - `plate(p: Plate, n_y: int, n_z: int) -> Surface`:
    - the **whole** closed plate box, x from `standoff_m` to `standoff_m + thickness_m`;
    - outward normals (SPARTA's "outer" side);
    - the upstream face tiled by `n_y × n_z` rectangles of 2 triangles each, over the full span;
    - the other faces tiled to share every edge vertex, with 1 segment through the thickness.
  - `hemisphere(radius_m: float, n_theta: int, n_phi: int, tally: str) -> Surface`:
    - the transparent half-sphere x ≥ 0 about the origin;
    - rings every `90/n_theta` degrees from the +x axis, the same `n_phi` meridians (`n_phi % 4 == 0`, else `ValueError`) on every ring, and a fan of `n_phi` triangles at the pole;
    - `tally="outward"` gives normals pointing to the origin; `"inward"` points them away.
  - `rectangle(plane: Plane, n_y: int, n_z: int, tally: str) -> Surface`: the whole transparent rectangle at `x_m`. `tally="forward"` gives normals along −x; `"backward"` along +x.
  - `N_PHI = 72` (5° meridians).
  - `write(surface: Surface, path, title: str) -> None`. SPARTA format, line by line:
    1. the title;
    2. a blank line;
    3. `N points`;
    4. `M triangles`;
    5. a blank line, then `Points`, a blank line, and the point lines `i x y z`;
    6. a blank line, then `Triangles`, a blank line, and the triangle lines `i p1 p2 p3`.

    Indices are 1-based; coordinates are `%.17g`.
  - `case_files(case: Case) -> dict[str, Surface]`, keyed by file name:
    - `plate.surf` (if `case.plate`), with `n_y = 2·bands_y.n` and `n_z = 2·bands_z.n`;
    - for each radius, `sphere{R:g}m_outward.surf` and `sphere{R:g}m_inward.surf`;
    - if `case.planes`, `plane_forward.surf` and `plane_backward.surf` (same band tiling).
  - `write_case(case: Case, out_dir) -> list[Path]`.
  - The command line: `python -m spartaplume.surfaces CASE OUT_DIR`.
  - `_lib.sh`: `write_surfaces INPUT` reads the input's `variable case string` value and runs the module into `$RUN`.

- [ ] **Step 1: Write the failing tests** (`tests/test_surfaces.py`)

```python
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
```

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/test_surfaces.py -v`
Expected: FAIL, `ModuleNotFoundError: spartaplume.surfaces`.

- [ ] **Step 3: Implement** `surfaces.py`.
  - Points come from structured index grids, so shared vertices are bit-identical, which SPARTA's watertight check requires.
  - The module docstring records three choices:
    - Rings at the θ-bin edges put every triangle in exactly one bin.
    - Meridians every 5° keep the chord sag under 0.03° of θ.
    - The whole objects are clipped by SPARTA (`read_surf ... clip`). Element edges lie on y = 0 and z = 0, so clipping only removes triangles and never cuts one.
  - Then add `write_surfaces` to `_lib.sh`.

- [ ] **Step 4: Run to verify they pass**

Run: `pytest tests/test_surfaces.py -v && python -m spartaplume.surfaces Kn100_free /tmp/sp && ls /tmp/sp`
Expected: 9 tests pass. The listing shows 8 files: six `sphere*.surf` files plus `plane_forward.surf` and `plane_backward.surf`.

- [ ] **Step 5: Commit** — `git commit -m "feat: plate, hemisphere and plane surface files for SPARTA"`

---

### Task 3: Cai on surface elements, batches, and shared z rows

**Files:**
- Modify: `spartaplume/cai.py`, `spartaplume/checking.py`, `spartaplume/readers.py`, `tutorials/03-plume/check.py` (import the moved helpers)
- Test: `tests/test_cai.py`, `tests/test_z_rows.py` (retarget to `checking`), `tests/test_readers.py`

**Interfaces:**
- Consumes: `plumetools.plateugf.caiplate.plate_loads`, `.plate_arrivals`, `.sphere_mass_flux`, `.injected_mass_rate`.
- Produces:
  - `cai.exit_flow(n0, T0, S0, D, mass_kg) -> dict`: the keyword set those functions take. That is `radius_m = D/2`, `number_density = n0`, `speed = S0·sqrt(2 k T0 / m)`, `temperature_K = T0` and `mass_kg`.
  - `cai.plate_rectangle_averages(lo, hi, standoff_m, wall_temperature_K, exit, order=4) -> dict[str, np.ndarray]`:
    - `lo` and `hi` are `(N, 2)` (y, z) corners;
    - it uses Gauss–Legendre `order × order` per rectangle;
    - the keys are `pressure`, `shear_y`, `shear_z`, `heat_flux` and `mass_flux` (incident).
  - `cai.angular_mass_flow(radius_m, edges_deg, exit, order=4) -> np.ndarray`: the whole plume's dṁ/dΩ [kg/(s sr)] averaged over each θ bin. That is the integral of `sphere_mass_flux·R²` over the bin's solid angle, divided by that solid angle, using Gauss–Legendre in θ weighted by sin θ.
  - `cai.injected_mass_rate(exit) -> float`: the whole exit disk, in kg/s.
  - `checking.FALSE_ALARM`, `checking.max_z_limit(n, dof=19)` and `checking.add_z_rows(report, label, z)`: moved verbatim from tutorial 03, which now imports them.
  - `checking.add_z_row(report, label, value, reference, se, n_rows) -> None`: one row, passing if `|value - reference| / se < max_z_limit(n_rows)`. The allowed text is `< {limit:.2f} SE`.
  - `checking.tutorial_module(name: str, filename: str = "check.py") -> ModuleType`: loads `tutorials/<name>/<filename>` by path.
  - `readers.batches(snaps, after_step: int, n: int = 20) -> list[Snapshot]`: the snapshots with `step > after_step`, which must number exactly `n`, else `IncompleteRun` naming both counts.
  - `readers.triangles(snap) -> tuple[centroids (M, 3), normals (M, 3), areas (M,)]`, from the dump columns `v1x … v3z, area`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_cai.py (append)
@pytest.fixture
def exit_flow():
    return cai.exit_flow(6.62008e16, 300.0, 2.0, 0.2, 6.63e-26)   # the Kn 100 exit

def test_angular_mass_flow_carries_the_whole_injected_rate(exit_flow):
    edges = np.linspace(0.0, 90.0, 91)
    omega = 2 * np.pi * (np.cos(np.radians(edges[:-1])) - np.cos(np.radians(edges[1:])))
    total = np.sum(cai.angular_mass_flow(1.0, edges, exit_flow) * omega)
    assert total == pytest.approx(cai.injected_mass_rate(exit_flow), rel=1e-3)

def test_a_tiny_rectangle_averages_to_the_point_value(exit_flow):
    from plumetools.plateugf import caiplate
    point = caiplate.plate_loads(np.array([[5.0, 1.0, 0.5]]), wall_temperature_K=300.0, **exit_flow)
    avg = cai.plate_rectangle_averages(np.array([[1.0 - 1e-4, 0.5 - 1e-4]]),
                                       np.array([[1.0 + 1e-4, 0.5 + 1e-4]]), 5.0, 300.0, exit_flow)
    assert avg["pressure"][0] == pytest.approx(point.pressure[0], rel=1e-7)
    assert avg["shear_y"][0] == pytest.approx(point.shear[0, 0], rel=1e-7)

def test_a_rectangle_symmetric_about_the_axis_has_no_net_shear(exit_flow):
    avg = cai.plate_rectangle_averages(np.array([[-1.0, -0.5]]), np.array([[1.0, 0.5]]), 5.0, 300.0, exit_flow)
    assert abs(avg["shear_y"][0]) < 1e-9 * avg["pressure"][0]
```

```python
# tests/test_readers.py (append)
def test_batches_skips_the_snapshot_written_before_averaging():
    snaps = [Snapshot(s, "SURFS", np.zeros((3, 2)), {"x": np.zeros(1)}) for s in range(600, 2700, 100)]
    assert [s.step for s in readers.batches(snaps, 600)] == list(range(700, 2700, 100))

def test_batches_refuses_a_short_run():
    snaps = [Snapshot(s, "SURFS", np.zeros((3, 2)), {}) for s in range(600, 1500, 100)]
    with pytest.raises(readers.IncompleteRun, match="20"):
        readers.batches(snaps, 600)
```

`tests/test_z_rows.py` imports `max_z_limit` and `add_z_rows` from `spartaplume.checking`; its assertions are unchanged. Add one test:

```python
def test_add_z_row_passes_inside_and_fails_outside_the_limit():
    r = checking.Report("t")
    checking.add_z_row(r, "a", 1.0 + 3.0 * 0.1, 1.0, 0.1, 5)
    checking.add_z_row(r, "b", 1.0 + 9.0 * 0.1, 1.0, 0.1, 5)
    assert [row.ok for row in r.rows] == [True, False]
```

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/test_cai.py tests/test_readers.py tests/test_z_rows.py -v`
Expected: the new tests FAIL (missing attributes); `test_z_rows.py` FAILS on import.

- [ ] **Step 3: Implement.** Moving the z helpers out of tutorial 03 changes no behaviour: `tests/test_tutorials.py` still loads tutorial 03's `check` module, which re-exports them by import.

- [ ] **Step 4: Run to verify they pass**

Run: `pytest tests/ -m "not needs_sparta" -q`
Expected: all pass.

- [ ] **Step 5: Commit** — `git commit -m "feat: Cai averaged over plate rectangles and theta bins; shared z rows and batches"`

---

### Task 4: Tutorial 05, the plate

**Files:**
- Create: `tutorials/05-plate/{README.md,in.plate,run.sh,check.py,plot.py}`
- Modify: `tests/test_tutorials.py` (TUTORIALS, PLOTS, one catch test), `README.md` (tutorial table)
- Test: `tests/test_tutorial_inputs.py` (new: the classification unit test)

**Interfaces:**
- Consumes: Tasks 1–3, plus `figures` from plan 1.
- Produces:
  - In `tutorials/05-plate/check.py`: `analyse_plate(run_dir: Path, input_path: Path) -> PlateResult`, `add_plate_rows(report, result) -> None`, `classify_rectangles(centroids, normals, case) -> np.ndarray`, and `check(run_dir)`.
  - `PlateResult.totals: dict[str, tuple[float, float]]` holds `(mean, SE)` for:
    - whole-plate totals (×4): `Fx` [N], `mdot_inc` [kg/s] and `Q` [W];
    - quarter-face shear forces: `Sy` and `Sz` [N].
  - `PlateResult.cai_totals: dict[str, float]` holds the same keys.
  - `classify_rectangles` returns the band rectangle index `iy·nz + iz` of each upstream triangle, and −1 for every other triangle. It works from geometry only.

`in.plate` (key lines; the rest is like tutorial 03):

```
variable case      string Kn100_zD25
variable Kn  equal 100.0 ;  n0 6.62008e16 ; T0 300.0 ; S0 2.0 ; U0 706.953 ; D 0.2
variable H   equal 5.0   ;  Lx 7.0 ; Ls 19.07 ; Tw 300.0          # one `variable` line each
boundary           o ro ro
create_box         0 ${Lx} 0 ${Ls} 0 ${Ls}
create_grid        15 41 41
global             nrho ${n0} fnum 2.3e10
read_surf          plate.surf clip group plate
surf_collide       wall diffuse ${Tw} 1.0
surf_modify        plate collide wall
region exit cylinder x 0 0 $(0.5*v_D) INF INF ;  fix in emit/face plume xlo region exit
timestep           1.0e-4
run                600                                   # fill: 60 ms
compute  loads surf plate plume n nflux_incident mflux_incident press shy shz ke
fix      ave   ave/surf plate 1 100 100 c_loads[*] ave one
dump     plate surf plate 100 dump.plate.* id v1x v1y v1z v2x v2y v2z v3x v3y v3z area f_ave[*]
run                2000                                  # 20 batches
```

`check.py` rows:

| quantity | reference | allowed |
|---|---|---|
| upstream face x | `H` | exact (`abs < 1e-9`) |
| upstream triangles after clip | `2·bands_y.n·bands_z.n` = 1600 | exact |
| hits on the back and side faces (all batches) | 0 | exact: collisionless gas cannot reach them |
| p, τ_y, τ_z, q per rectangle | Cai rectangle averages | `add_z_rows` (max \|z\|, rms z), over rectangles averaging ≥ 100 hits per batch |
| `Fx`, `mdot_inc`, `Q`, `Sy`, `Sz` | Cai totals | `add_z_row(..., n_rows=5)` |

Notes:
- how many rectangles were compared;
- the capture fraction `mdot_inc / injected_mass_rate`;
- how long the Cai evaluation took.

`plot.py` writes two figures:
- `plate_maps.png`: for p and q, the SPARTA map, the Cai map and the z map (diverging ±4), with the `figures` palette and rules;
- `plate_profiles.png`: p, τ_y and q along the y centreline, and p, τ_z and q along the z centreline. SPARTA is drawn with 2-SE bars, Cai as a line.

`README.md` (the lesson):
- the surface file format and the right-hand-rule normal;
- watertightness and `clip`, including that `clip` renumbers IDs, hence the geometry-based check;
- `surf_collide diffuse` and `surf_modify`;
- what each `compute surf` value means and its sign, from SPARTA's documentation;
- `fix ave/surf` and `dump surf`;
- why diffuse re-emission makes the collisionless comparison exact (reflected gas never returns to a flat plate);
- what is and is not established.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_tutorial_inputs.py
def test_rectangles_are_classified_by_geometry_not_by_order():
    t05 = checking.tutorial_module("05-plate")
    case = params.load_case("Kn100_zD25")
    up = surfaces.plate(case.plate, 80, 40)
    keep = np.all(up.points[up.triangles][..., 1:] >= -1e-12, axis=(1, 2))     # the quarter
    c, n = up.centroids()[keep], up.normals()[keep]
    order = np.random.default_rng(1).permutation(len(c))
    a, b = t05.classify_rectangles(c, n, case), t05.classify_rectangles(c[order], n[order], case)
    assert np.array_equal(a[order], b) and np.bincount(a[a >= 0]).tolist() == [2] * 800
```

```python
# tests/test_tutorials.py: append "05-plate" to TUTORIALS; PLOTS["05-plate"] = ["plate_maps.png", "plate_profiles.png"]
def test_tutorial_05_uses_the_wall_temperature(monkeypatch):
    # q = E_in - 2 k Tw Gamma: a check that ignored Tw would pass a wrong wall.
    run_dir = run_dir_or_skip("05-plate")
    module = load_check("05-plate")
    real = module.inputs.read_variables
    monkeypatch.setattr(module.inputs, "read_variables", lambda p: {**real(p), "Tw": "600.0"})
    assert not module.check(run_dir).ok
```

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/test_tutorial_inputs.py tests/test_physics_guard.py -v`
Expected: the classification test FAILS (`FileNotFoundError` for `05-plate/check.py`). The guard tests pass once `in.plate` exists.

- [ ] **Step 3: Write `in.plate`, `run.sh`, `check.py`, `plot.py`, `README.md`.**
  - `run.sh`: `prepare_run_dir 05-plate`; copy `in.plate` and `ar.species`; `write_surfaces "$here/in.plate"`; `run_sparta in.plate`.
  - `check.py` uses `readers.batches(snaps, 600)`.

- [ ] **Step 4: Run the tutorial and its check**

Run: `time bash tutorials/05-plate/run.sh && python tutorials/05-plate/check.py && python tutorials/05-plate/plot.py`
Expected:
- the log's `read_surf` reports 3320 triangles after clipping;
- every row PASSES;
- the wall time is under 5 minutes;
- both figures are written. Render and look at them before going on.

Then: `pytest tests/test_tutorial_inputs.py -v` passes.

If the run is over budget, record a ruling and coarsen `fnum` (not the grid or the rules).

- [ ] **Step 5: Commit** — `git commit -m "feat: tutorial 05, the diffuse plate against Cai's collisionless loads"`

---

### Task 5: Tutorial 06, transparent probes in the free twin

**Files:**
- Create: `tutorials/06-transparent/{README.md,in.free,run.sh,check.py,plot.py}`
- Modify: `tests/test_tutorials.py`, `tests/test_tutorial_inputs.py`, `README.md`

**Interfaces:**
- Consumes: Tasks 1–3.
- Produces:
  - In `tutorials/06-transparent/check.py`: `analyse_free(run_dir: Path, input_path: Path) -> FreeResult`, `add_free_rows(report, result) -> None`, `classify_probes(centroids, normals, case) -> tuple[kind, radius_index, theta_bin]` and `check(run_dir)`.
    - `kind` is `"out"`, `"in"`, `"fwd"` or `"bwd"`.
    - The θ bin is `floor(θ_centroid / Δθ)`.
  - `FreeResult.totals` holds `(mean, SE)` for:
    - `mdot_out_R{R:g}`: the whole plume, kg/s;
    - `capture`: forward flow through the plane, divided by `cai.injected_mass_rate`.
  - `FreeResult.cai_totals` holds the same keys.

`in.free` keeps `in.plate`'s lines (same box, grid, fnum, step, fill and batches) but with the free twin, `variable case string Kn100_free`, and no `Tw`, `Py` or `Pz`. The probe lines:

```
global             surfmax 2000                          # before read_surf: near the pole one cell holds ~1550 probe triangles
read_surf          sphere1m_outward.surf transparent clip group probes      # likewise 1m_inward, 2m_*, 4m_*,
read_surf          plane_forward.surf    transparent clip group probes      # and plane_backward
surf_collide       probe transparent
surf_modify        probes collide probe
compute  flow surf probes plume n mflux norm flow        # kg/s per element
fix      ave  ave/surf probes 1 100 100 c_flow[*] ave one
dump     probes surf probes 100 dump.probe.* id v1x v1y v1z v2x v2y v2z v3x v3y v3z area f_ave[*]
```

`check.py` rows:

| quantity | reference | allowed |
|---|---|---|
| inward crossings, all spheres (all batches) | 0 | exact: every molecule leaves the exit and crosses each sphere once, outward |
| backward crossings through the plane | 0 | exact: v_x > 0 for every molecule, always |
| outward mass flow, each R (×4) | `cai.injected_mass_rate` | `add_z_row(n_rows=3)` |
| dṁ/dΩ per θ bin, each R | `cai.angular_mass_flow` | `add_z_rows` per R, over bins averaging ≥ 100 crossings per batch |
| θ50 and θ90, each R | from Cai's bin-averaged cumulative flow | `add_z_row(n_rows=6)`, with the SE from per-batch values |
| capture fraction | Cai's rectangle mass flow ×4 / injected rate | `add_z_row(n_rows=1)` |

The dṁ/dΩ normalisation is `4 · ṁ_bin(quarter) / (2π (cos θ_lo − cos θ_hi))`, as in `plumetools.plateugf.diagnostics.angular`.

θ50 and θ90 use one interpolation on the bin edges for both sources, the same as `diagnostics._interp_angle`.

`plot.py` writes `angular.png`: one panel per R, plotting dṁ/dΩ against θ (SPARTA markers with 2-SE bars, Cai as stairs), and beneath, the cumulative fraction with θ50 and θ90 marked.

`README.md` (the lesson):
- transparent surfaces need not be watertight;
- they are one-sided, and the tallying face is the one particles arrive on, hence the normal rule;
- `surfmax` and its cost;
- `norm flow`;
- θ bins from rings;
- Cai bin averages against plumetools' mid-bin values;
- what is and is not established.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_tutorial_inputs.py (append)
def test_probe_elements_are_classified_by_geometry():
    t06 = checking.tutorial_module("06-transparent")
    case = params.load_case("Kn100_free")
    files = surfaces.case_files(case)
    parts = []
    for name, s in files.items():
        keep = np.all(s.points[s.triangles][..., 1:] >= -1e-12, axis=(1, 2))
        parts.append((name, s.centroids()[keep], s.normals()[keep]))
    c = np.vstack([p[1] for p in parts]); n = np.vstack([p[2] for p in parts])
    kind, r, b = t06.classify_probes(c, n, case)
    expect = np.concatenate([[("out" if "outward" in nm else "in" if "inward" in nm else
                               "fwd" if "forward" in nm else "bwd")] * len(p) for nm, p, _ in parts])
    assert np.array_equal(kind, expect)
    sphere = (kind == "out") & (r == 0)
    assert np.bincount(b[sphere]).tolist() == [18] + [36] * 89
```

```python
# tests/test_tutorials.py: append "06-transparent"; PLOTS["06-transparent"] = ["angular.png"]
def test_tutorial_06_takes_the_exit_radius_from_D(monkeypatch):
    run_dir = run_dir_or_skip("06-transparent")
    module = load_check("06-transparent")
    real = module.inputs.read_variables
    monkeypatch.setattr(module.inputs, "read_variables", lambda p: {**real(p), "D": str(1.1 * float(real(p)["D"]))})
    assert not module.check(run_dir).ok
```

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/test_tutorial_inputs.py -v`
Expected: the probe test FAILS (no `06-transparent/check.py`).

- [ ] **Step 3: Write the tutorial files.**
  - If `read_surf` refuses `clip` on a transparent file, write the quarter directly instead and record a ruling. This is exact, because element edges lie on y = 0 and z = 0: keep only the triangles whose vertices all have y ≥ 0 and z ≥ 0.
  - If SPARTA stops with too many surfaces in one cell, raise `surfmax` and record the value.

- [ ] **Step 4: Run the tutorial and its check**

Run: `time bash tutorials/06-transparent/run.sh && python tutorials/06-transparent/check.py && python tutorials/06-transparent/plot.py`
Expected:
- every row PASSES, and both exact rows read 0;
- the wall time is under 5 minutes;
- `angular.png` is written. Render and look at it.

If the run is over budget, record a ruling and halve `N_PHI` to 36 (10° meridians). The sag is then still under 0.12° of θ.

- [ ] **Step 5: Commit** — `git commit -m "feat: tutorial 06, transparent hemispheres and plane against Cai"`

---

### Task 6: The resolution rule in Python

**Files:**
- Create: `spartaplume/amr.py`, `tests/test_amr.py`

**Interfaces:**
- Consumes: `params.Plate`, `params.load_study()` (the gas mass).
- Produces:
  - `amr.Rule(lambda_divisor: float, radius_divisor: float, floor_m: float, face_m: float)`, frozen.
  - `amr.RULE = Rule(3.0, 20.0, 0.01, 0.08)`.
  - `amr.cell_size(lo, hi) -> np.ndarray`: the mean of the three edge lengths, as `compute lambda/grid`'s `knall` uses.
  - `amr.target_size(lo, hi, lam, plate: Plate | None, rule: Rule = RULE) -> np.ndarray`:
    - `min(lam / lambda_divisor, max(r / radius_divisor, floor_m), face)`, where `r` is the cell-centre distance from the exit centre;
    - `face = face_m` for a cell with `xlo ≤ H ≤ xhi`, `ylo ≤ size_y/2` and `zlo ≤ size_z/2`, else infinite;
    - a `lam` of 1e20 (SPARTA's value for an empty cell) never binds.
  - `amr.level(idstr: np.ndarray) -> np.ndarray[int]`: `idstr.count("-") + 1`; `create_grid` cells are level 1.
  - `amr.step_limits(dt, lo, hi, tau, temp, usq, vsq, wsq, mass_kg) -> tuple[np.ndarray, np.ndarray]`:
    - returns `(dt / tau, dt / transit)` per cell;
    - `transit = min(d_k / sqrt(<v_k²>), d_k / sqrt(2kT/m))` over the three axes `k`, as in `compute dt/grid` with a transit fraction of 1.

- [ ] **Step 1: Write the failing tests**

```python
PLATE = params.Plate(5.0, 34.14, 11.88, 0.25, 300.0)
BIG = 1.0e20

def cell(lo, size):
    lo = np.atleast_2d(lo); return lo, lo + size

def test_far_from_the_exit_the_target_is_r_over_20():
    lo, hi = cell([3.0, 0.0, 0.0], 0.1)
    r = np.linalg.norm((lo + hi) / 2)
    assert amr.target_size(lo, hi, np.array([BIG]), None)[0] == pytest.approx(r / 20)

def test_near_the_exit_the_floor_holds_but_lambda_can_go_below_it():
    lo, hi = cell([0.0, 0.0, 0.0], 0.004)
    assert amr.target_size(lo, hi, np.array([BIG]), None)[0] == 0.01
    assert amr.target_size(lo, hi, np.array([0.006]), None)[0] == pytest.approx(0.002)

def test_a_cell_straddling_the_upstream_face_is_held_to_the_face_size():
    lo, hi = cell([4.95, 1.0, 1.0], 0.12)
    assert amr.target_size(lo, hi, np.array([BIG]), PLATE)[0] == 0.08
    lo, hi = cell([5.30, 1.0, 1.0], 0.12)          # behind the plate: the face rule does not apply
    assert amr.target_size(lo, hi, np.array([BIG]), PLATE)[0] > 0.08

def test_level_counts_the_id_string_generations():
    assert amr.level(np.array(["33", "33-4", "33-4-6"])).tolist() == [1, 2, 3]

def test_step_limits_match_the_formula():
    lo, hi = cell([1.0, 0.0, 0.0], 0.02)
    by_tau, by_transit = amr.step_limits(1e-5, lo, hi, np.array([1e-4]), np.array([300.0]),
                                         np.array([700.0**2]), np.array([10.0**2]), np.array([10.0**2]), 6.63e-26)
    assert by_tau[0] == pytest.approx(0.1)
    assert by_transit[0] == pytest.approx(1e-5 / (0.02 / 700.0))
```

- [ ] **Step 2: Run to verify they fail** — `pytest tests/test_amr.py -v` → FAIL, no module `spartaplume.amr`.
- [ ] **Step 3: Implement `amr.py`.**
- [ ] **Step 4: Run to verify they pass** — `pytest tests/test_amr.py -v` → 5 passed.
- [ ] **Step 5: Commit** — `git commit -m "feat: the resolution rule and step limits, computed independently of SPARTA"`

---

### Task 7: Tutorial 07, the adapted grid

**Files:**
- Create: `tutorials/07-amr/{README.md,in.adapt,in.plate,in.free,run.sh,check.py,plot.py}`
- Modify: `tests/test_tutorials.py`, `tests/test_tutorial_inputs.py`, `README.md`

**Interfaces:**
- Consumes:
  - `amr.*`;
  - `checking.tutorial_module`;
  - tutorial 05's `analyse_plate` and `add_plate_rows`;
  - tutorial 06's `analyse_free` and `add_free_rows`.
- Produces:
  - `run.sh` runs three inputs in `$RUN/adapt`, `$RUN/plate` and `$RUN/free`:
    - `in.adapt` (Kn1_zD25);
    - `in.plate` (Kn100_zD25);
    - `in.free` (Kn100_free).

    The last two read `adapt/amr.grid`.
  - The check needs tutorials 05 and 06 run first. If either run is missing it raises `IncompleteRun("run tutorial 05 first")`, or the same for 06.

`in.adapt` (key lines):

```
variable case string Kn1_zD25 ; Kn 1.0 ; n0 6.62008e18 ; ... ; H 5.0 ; Lx 7.0 ; Ls 19.07 ; Tw 300.0 ; Py 17.07 ; Pz 5.94
variable lam_div equal 3.0 ; r_div equal 20.0 ; floor equal 0.01 ; face_m equal 0.08 ; maxlevel equal 5
create_grid 15 41 41 ; global nrho ${n0} fnum 2.3e12 ; collide vss plume ar.vss ; read_surf plate.surf clip group plate
compute g grid all plume n nrho usq vsq wsq ; compute T thermal/grid all plume temp
fix     avg ave/grid all 1 100 100 c_g[*] c_T[*]                 # 1 n 2 nrho 3 usq 4 vsq 5 wsq 6 temp
compute lam lambda/grid f_avg[2] f_avg[6] lambda tau
compute step dt/grid all 1.0 0.2 c_lam[2] f_avg[6] f_avg[3] f_avg[4] f_avg[5]
# ratio = cell size / min(lambda/3, max(r/20, floor), face): grid-style variables built from
# cxlo..czhi, c_lam[1], v_H, v_Py, v_Pz. min/max are written a*(a<=b)+b*(a>b): the form
# 0.5*(a+b-abs(a-b)) cancels to 0 against SPARTA's 1e20 for an empty cell.
fix     rule ave/grid all 100 1 100 v_ratio
timestep 1.0e-4 ; run 300                                         # fill the background grid
fix     dtr dt/reset 100 c_step 0.0 1
# loop, at most 10 passes: run 100; adapt_grid all refine coarsen value f_rule 1.0 0.5 &
#   thresh more less combine max maxlevel ${maxlevel}; balance_grid rcb part;
#   stop when |change in ngrid| / ngrid < 0.01  (label / jump / if / next)
fix ad adapt 500 all refine coarsen value f_rule 1.0 0.5 thresh more less combine max maxlevel ${maxlevel}
fix bal balance 200 1.1 rcb part
run 1000                                                          # startup, the grid follows the flow
unfix ad ; unfix bal ; unfix dtr
compute vol property/grid all vol
dump cells grid all 500 dump.grid.* id idstr xlo ylo zlo xhi yhi zhi f_avg[*] c_lam[*] f_rule c_vol
dump_modify cells format float %.15g
stats_style step dt np ngrid maxlevel ...
run 500                                                           # sampling: grid and step fixed
write_grid amr.grid
```

**07's `in.plate` and `in.free`** are tutorial 05's `in.plate` and tutorial 06's `in.free`, with two differences. `create_grid 15 41 41` becomes `read_grid amr.grid`, and they have their own `seed`. A unit test holds them to that: "only the grid changed" is what makes their results comparable with 05 and 06.

`check.py` rows, part A (`adapt/`). The cells considered are the last grid snapshot, with flow volume > 0.

| quantity | reference | allowed |
|---|---|---|
| SPARTA's `f_rule` against `cell_size / amr.target_size(...)` (input constants) | — | max relative difference ≤ 1e-9 |
| cells with ratio > 1 and level < `maxlevel` | 0 | exact |
| largest cell cut by the upstream face | `face_m` | ≤ 0.08 m |
| `dt / τ`, every cell with particles | 0.2 | ≤ 0.2 |
| `dt / transit`, cells averaging ≥ 10 particles | 1 | ≤ 1.0: about one cell per step (§7.4) |
| `ngrid` during sampling | its first value | exact (the grid is fixed while sampling) |

Notes:
- cell count by level;
- how many cells are capped at `maxlevel`;
- how many cells the λ term binds (0 is expected at Kn = 1: λ/3 ≥ 67 mm is everywhere above the geometric target);
- the collisional cells (λ < r/2) and their minimum particle count, or "none at Kn = 1".

Part B (`plate/`, `free/`):
- All of 05's and 06's rows, labelled `AMR`.
- One row each for `Fx`, `mdot_inc` and `Q` (from 05), and for `mdot_out_R1`, `mdot_out_R2`, `mdot_out_R4` and `capture` (from 06). Each takes 07 − static as the value, 0 as the reference and the root-sum-square of the two SEs as the SE: `add_z_row(n_rows=7)`.

`plot.py` writes two figures:
- `grid.png`: the z = 0 layer's cells coloured by size (log), with the plate face, the exit and circles at r = 1, 2 and 4 m; beside it, a histogram of Δ/target with the line at 1;
- `amr_vs_static.png`: SPARTA/Cai for each total, static against adapted, with 2-SE bars.

`README.md` (the lesson):
- the hierarchical grid and its levels;
- `adapt_grid`'s styles, `value` with a fix, `thresh` and `combine`;
- why the plate-face rule is part of the ratio rather than a separate `surf` adaptation: `adapt_grid ... surf` is shown, and coarsening on the ratio would undo it;
- the loop in SPARTA's input language;
- `fix adapt`, `balance_grid` and `fix balance`;
- `compute lambda/grid`;
- `compute dt/grid` with `fix dt/reset`;
- `write_grid` and `read_grid`;
- weighting: `fnum` against `global weight cell volume`, and why the study waits for §7.5;
- the laptop coarsening (`maxlevel 5` caps at 0.029 m, where the rule asks for 0.01 m near the exit);
- what is and is not established.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_tutorial_inputs.py (append)
GRID_LINES = ("create_grid", "read_grid", "seed")

def significant(path):
    return [l.split("#")[0].split() for l in path.read_text().splitlines()
            if l.split("#")[0].strip() and l.split()[0] not in GRID_LINES]

@pytest.mark.parametrize("ours, static", [("07-amr/in.plate", "05-plate/in.plate"),
                                          ("07-amr/in.free", "06-transparent/in.free")])
def test_amr_inputs_change_only_the_grid(ours, static):
    assert significant(ROOT / "tutorials" / ours) == significant(ROOT / "tutorials" / static)

def test_the_adapt_input_uses_the_specs_starting_constants():
    var = inputs.read_variables(ROOT / "tutorials/07-amr/in.adapt")
    got = amr.Rule(*(float(var[k]) for k in ("lam_div", "r_div", "floor", "face_m")))
    assert got == amr.RULE
```

```python
# tests/test_tutorials.py: append "07-amr"; PLOTS["07-amr"] = ["grid.png", "amr_vs_static.png"]
def test_tutorial_07_catches_a_rule_it_did_not_run(monkeypatch):
    run_dir = run_dir_or_skip("07-amr")
    module = load_check("07-amr")
    real = module.inputs.read_variables
    monkeypatch.setattr(module.inputs, "read_variables", lambda p: {**real(p), "r_div": "30.0"})
    assert not module.check(run_dir).ok
```

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/test_tutorial_inputs.py -v`
Expected: the three new tests FAIL (no `07-amr` files).

- [ ] **Step 3: Prove the input mechanics on a small spike first.** In a scratch copy of `in.adapt`, use `create_grid 7 20 20` and loop passes of `run 20`. Confirm three things:
  1. `$(ngrid)` evaluates between runs;
  2. `adapt_grid ... value f_rule` runs right after a `run` whose last step is a multiple of 100;
  3. `read_grid` reproduces `ngrid` from `write_grid`.

  Any of these that fails gets a ruling and the smallest working alternative, for example `print`-free bookkeeping through `variable equal ngrid` evaluated inside `run ... every`. Then write the real files.

- [ ] **Step 4: Run the tutorial and its check** (after 05 and 06)

Run: `time bash tutorials/07-amr/run.sh && python tutorials/07-amr/check.py && python tutorials/07-amr/plot.py`
Expected:
- the log shows the adapt loop stopping before its 10th pass;
- every row PASSES;
- the wall time is under 15 minutes;
- both figures are written. Render and look at them.

Then run the whole suite, including SPARTA runs:

Run: `pytest -q`
Expected: every test passes; the counts are 70 + this plan's.

- [ ] **Step 5: Commit** — `git commit -m "feat: tutorial 07, the grid adapted by the resolution rules"`
