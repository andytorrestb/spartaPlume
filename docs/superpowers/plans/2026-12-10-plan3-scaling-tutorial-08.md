# Plan 3: Scaling Up: Restarts Across Jobs, the Full-Resolution Pilots, and the Port to the Cluster (Tutorial 08) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Tutorial 08 makes the four pilot cases ready for the cluster, then moves them there:
- the pilots are Kn_e = 100 and 0.1 at z/D = 25, each with its free twin, at full resolution;
- they run in segments that stop and resume across jobs from restart files;
- on the cluster, it measures what a particle-step costs, so that tutorial 09 can size the Kn_e = 0.01 runs (spec §7.5).

**Architecture:**
- **One input per pilot, one shared body per kind.** `in.<case>` holds the case: its name, the guarded physics, the particle weight and the seed. It then `include`s `plate.body` or `free.body`. A body holds everything else: tutorial 07's resolution rule, the numerics, and the run in stages.
- **A run in stages that survives the end of a job.** The stages are fill → adapt → startup in chunks → sampling in batches.
  - A wall-clock `fix halt` ends a segment cleanly and writes a restart.
  - The next segment reads the newest restart and `legs.in`. `legs.in` holds what the first segment decided: the stage, the end of startup, the batch length and the sampling start.
  - SPARTA's restart keeps the particles, grid and surfaces. It does not keep fixes, computes, regions, the collision model or surface-collision assignments, so every segment re-declares those after a common label.
- **One segment runner for the laptop and the cluster.** `segment.sh` runs one segment in a case folder and reports finished, halted or failed. The laptop smoke calls it three times per case and forces two resumes: one in startup, through the wall-clock halt itself (`-var stop_s 1`), and one in sampling. The cluster's job scripts, written at the port, will call the same runner.
- **Cost from SPARTA's own log.** `spartaplume.cost` reads the "Loop time" and "Particle moves" lines.

**Tech Stack:** SPARTA 24Sep2025 (`mpi_big`); Python 3.12 venv (numpy, scipy, PyYAML, matplotlib, pytest); `plumetools` from `../rarefiedPlume` (read-only); bash in WSL. The cluster side (PBS/Moab, Spack + Lmod, OpenMPI) comes in at the port, Task 7.

**Spec:** `docs/superpowers/specs/2026-12-09-sparta-plate-study-design.md` (approved 2026-12-09); §3, §7.3–7.5, §7.8 row 08, §7.9.
- This is plan 3 of 5. Plan 2's header said "plan 3 covers 08–09", but tutorial 09's design depends on the speed measured here (§7.5). So plan 3 covers 08 alone, plan 4 covers 09, and plan 5 covers 10–11.
- Plans 1 and 2 are merged: `main` is at `f459bfa`. Work on branch `plan3-scaling`.

## When the cluster is needed

**Tasks 1–6 run on the laptop.** The cluster is first needed at **Task 7, the port**, after Task 6 and the final whole-branch review. At that point the executor stops and tells the owner.

The owner runs every git remote/push/clone/pull command and every `qsub`. The job scripts and the cluster environment are written at the port, from the owner's cluster references (decided 2026-12-10). This plan fixes only their constraints (Task 7).

## Global Constraints

Carried over from plans 1 and 2:
- SPARTA 24Sep2025, `mpi_big`. `rarefiedPlume` is read, never modified.
- All Python runs in `~/spartaPlume-venv`. Tests that run SPARTA are marked `needs_sparta`.
- Tutorial inputs are hand-written SPARTA.
  - Each case input names its generated case: `variable case string <name>`.
  - The physics guard holds it to rarefiedPlume's `Cases/<name>/case.yaml`.
- `check.py` exits non-zero on a wrong answer. It never passes on partial data: `IncompleteRun` → "run incomplete: …", exit 1.
- Tolerances are statistical, and each states its reason.
- Refinement constants: λ/3, r/20, a 0.01 m floor on the geometric term only, 0.08 m on the plate face (`amr.RULE`). They come unchanged from tutorial 07's rule.
- Background grid `create_grid 15 41 41` on the z/D = 25 box (7 × 19.07 × 19.07 m).
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

New in plan 3:
- **Full numerics.** These are the defaults in the bodies and case inputs; the cluster runs them unchanged.
  - `maxlevel 10`: headroom; the check proves no cell wanted more.
  - `fnum`: 20 particles in the finest exit cell, which is twice §7.4's floor of 10, because the cells at the disk's edge are only partly inside it. That gives Kn100 ≈ 1.28e9 and Kn0.1 ≈ 1.59e11.
  - Run window (`plate-unigas-2`'s, §7.9): 6 transits of startup after the adapt loop, then 3 transits of sampling in 20 batches. One transit is Lx/U0 = 9.90 ms.
- **Collisions are on in all four pilots**, Kn_e = 100 included: the study's physics (VSS argon). Unlike tutorials 05–07's Kn = 100 runs, these are not compared with Cai here; comparing is tutorial 10's job.
- **The smoke is the cluster run, coarsened.** It uses the same case inputs, bodies and `segment.sh`. Its `run.args` sets only:
  - `mode`, `maxlevel`, `fnum`;
  - `startup_transits`, `sample_transits`, `n_batches`.

  Budget: all four cases under 20 minutes at NP = 4.
- **Runs live in `$RUNS_DIR/08-scaling/<case>/`.** Restart files and dumps never enter the repository.
- **For the port (Task 7):**
  - No personal data in any committed file: no e-mail address, no user name, no `/home2/<user>` path. A job script carries no `#PBS -M`.
  - At most 2 nodes of 192 cores and 120 h per job (§3).

## Calls made in this plan (the owner can overturn any)

1. **Startup is 6 transits counted from the end of the adapt loop, not from t = 0.** The adapt loop moves the grid, and its early passes on coarse cells take large steps. In a smoke estimate, fill and adapt alone used up most of 6 transits. Counting from the end of the loop gives the flow 6 transits on the settled grid; the stationarity rows then judge whether that was enough. It costs about one extra transit's worth of steps.
2. **Kn_e = 100 runs with collisions** (the study's physics). Tutorial 10 compares with Cai and with USP–DSMC.
3. **The weight is 20 particles per finest exit cell, the same rule for every Kn_e.**
4. **`check.py` and `plot.py` run on the cluster.** Only the report, the figures and the small text files come back to the laptop.

Job length, rank counts and the bench's design are decided at the port.

## Review Focus

1. **A resumed segment that runs a different simulation.** There are two ways this can happen.
   - **Numerics change between segments.** `run.args` is fixed when a case is prepared. `prepare` refuses a case folder that already holds a restart. `run.vars` is written once, at the fresh start.
   - **Something a restart does not carry is never re-declared**, such as the collision model, the plate's diffuse wall or the exit region. A run like that passes every bookkeeping row and is wrong.

   Covered by two tests:
   - a static test that `collide`, `surf_collide`, `surf_modify`, `region exit` and `emit/face` sit after `label setup`, which both paths reach (Task 3);
   - a check row requiring collisions in every segment (Task 5).
2. **Particles or batches lost, doubled or misaligned at a resume.** The cases are:
   - the zero snapshot a dump writes at the step it is defined;
   - batches a killed job wrote past its last periodic restart;
   - a resume in the middle of a batch.

   Covered by:
   - unit tests of `readers.sampled_batches` (Task 1);
   - the exact rows for particles at each resume and for in − out (Task 5);
   - halts and periodic restarts landing only on batch boundaries (Task 3).
3. **A wall-clock halt that measures the wrong clock, or decides differently on different ranks.**
   - `fix halt … tlimit` times only the current `run` (`FixHalt::tlimit` reads `TIME_LOOP`), so a run made of chunks never reaches it.
   - The bodies use `variable wallnow equal wall` instead: seconds since SPARTA started (`Stats::wall0`). `fix halt` broadcasts the value from rank 0.

   Covered by a static test that no body uses `tlimit` (Task 3). The smoke's first segment halts on `-var stop_s 1` at the first startup check (Task 4).
4. **A resumed segment that decides the sampling window again.** `B` and `S0` depend on the step, so a segment that recomputed them, instead of reading `legs.in`, would shift the batch grid. Covered by:
   - a static test that `variable B` and `variable S0` are defined only between `label startup_done` and `label sampling` (Task 3);
   - the smoke test: segment 2 starts before `S0` and segment 3 after it, and the check still finds exactly n batches on one grid (Tasks 4 and 5).
5. **Full resolution claimed where the laptop cap or a thin weight still binds.**
   - In full mode the check fails on any cell at `maxlevel` still larger than its target, and on any collisional cell averaging under 10 particles.
   - Smoke mode demotes exactly these two rows, and the stationarity rows, to notes, and says so.

   Covered by a unit test of `Report.demote`, and a must-catch test that flips a smoke run to full mode (Task 5).

---

## File structure

```
tutorials/_lib.sh               + run_sparta passes extra arguments on to SPARTA
spartaplume/readers.py          + sampled_batches(), sampled_rows()
spartaplume/stats.py            + halves_z()
spartaplume/cost.py             NEW  Loop, read_loops(), read_memory(), throughput(), core_hours(), ScalingRow, scaling_table()
spartaplume/amr.py              + EXIT_PARTICLES, exit_level(), exit_fnum()
spartaplume/inputs.py           + read_index()
spartaplume/checking.py         + Report.demote()
tutorials/07-amr/check.py       analyse_grid split into grid_from_columns() (pure); GridResult + has_plate; prefixes
tutorials/08-scaling/           README.md  in.Kn100_zD25 in.Kn100_free in.Kn0p1_zD25 in.Kn0p1_free
                                plate.body free.body  segment.sh run.sh  check.py plot.py
tests/                          NEW test_cost.py; + test_readers.py test_stats.py test_amr.py test_inputs.py
                                test_checking.py test_scripts.py test_tutorial_inputs.py test_physics_guard.py
                                test_tutorials.py
(Task 7, at the port: the cluster environment, the job scripts, and their tests)
```

Every command runs **in WSL**, from the repository root, after `source sparta/env.sh`.

---

### Task 1: Batches across segments, and the halves test

**Files:**
- Modify: `spartaplume/readers.py`, `spartaplume/stats.py`
- Test: `tests/test_readers.py`, `tests/test_stats.py`

**Interfaces:**
- Consumes: `readers.Snapshot`, `readers.IncompleteRun`, the private `readers._read_dump_file(path)`.
- Produces:
  - `readers.sampled_batches(run_dir: Path, stem: str, s0: int, b: int, n: int) -> list[Snapshot]`.
    - It reads every `<stem>.s<seg>.<step>` file in `run_dir`, one snapshot per file, as `dump … <stem>.s$(step).*` writes them.
    - It applies these rules in order:
      1. Ignore every snapshot at or before `s0`, and every snapshot whose step equals its segment (the zero snapshot written before any averaging).
      2. A snapshot after `s0` that is not on the grid `s0 + k·b` raises `IncompleteRun` naming its file.
      3. Where several segments wrote the same step, keep the latest segment's.
      4. Require exactly the steps `s0 + b, …, s0 + n·b`. Otherwise raise `IncompleteRun` naming the first missing step.
    - Returns the batches in step order.
  - `readers.sampled_rows(run_dir: Path, stem: str, s0: int, b: int, n: int) -> np.ndarray`.
    - It reads every `<stem>.s<seg>.txt`: `fix ave/time … file` output, with `#` comment lines and rows of `step v1 v2 …`.
    - The same rules apply. Returns an `(n, columns)` array without the step column.
    - One private helper holds the rules for both functions.
  - `stats.halves_z(series) -> float`.
    - It returns `(mean₂ − mean₁) / sqrt(se₁² + se₂²)`, where each half's `se` is its `std(ddof=1)/sqrt(m)`.
    - With an odd length it drops the oldest value.
    - It raises `ValueError` for fewer than 4 values.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_readers.py (append). write_surf_dump(path, step, value) writes a minimal
# `dump surf` file: ITEM: TIMESTEP / NUMBER OF SURFS 1 / BOX BOUNDS / ITEM: SURFS id f_ave[1].
def test_sampled_batches_drop_each_segments_first_snapshot(tmp_path):
    for seg, step, value in [(500, 500, 0.0), (500, 600, 1.0), (500, 700, 2.0), (700, 700, 0.0), (700, 800, 3.0)]:
        write_surf_dump(tmp_path / f"dump.plate.s{seg}.{step}", step, value)
    got = readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)
    assert [s.step for s in got] == [600, 700, 800]
    assert [s.columns["f_ave[1]"][0] for s in got] == [1.0, 2.0, 3.0]

def test_a_later_segment_supersedes_batches_a_killed_job_wrote(tmp_path):
    for seg, step, value in [(500, 600, 1.0), (500, 700, 2.0), (500, 800, 3.0),
                             (600, 600, 0.0), (600, 700, 20.0), (600, 800, 30.0)]:
        write_surf_dump(tmp_path / f"dump.plate.s{seg}.{step}", step, value)
    got = readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)
    assert [s.columns["f_ave[1]"][0] for s in got] == [1.0, 20.0, 30.0]

def test_a_missing_batch_is_named(tmp_path):            # steps 600 and 800 only
    with pytest.raises(readers.IncompleteRun, match="700"):
        readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)

def test_a_batch_off_the_grid_is_refused(tmp_path):     # dump.plate.s500.650 among 600..800
    with pytest.raises(readers.IncompleteRun, match=r"dump\.plate\.s500\.650"):
        readers.sampled_batches(tmp_path, "dump.plate", 500, 100, 3)

def test_sampled_rows_follow_the_same_rules(tmp_path):
    (tmp_path / "flows.s500.txt").write_text("# header\n# step v_inj v_out\n600 10.0 9.0\n700 11.0 10.0\n")
    (tmp_path / "flows.s700.txt").write_text("# header\n800 12.0 12.5\n")
    assert readers.sampled_rows(tmp_path, "flows", 500, 100, 3).tolist() == [[10, 9], [11, 10], [12, 12.5]]
```

```python
# tests/test_stats.py (append)
def test_halves_z_of_a_step_change():
    series = [1.0, 3.0] * 5 + [3.0, 5.0] * 5          # half means 2 and 4, each half's var 10/9
    assert stats.halves_z(series) == pytest.approx(2.0 / math.sqrt(2 * (10 / 9) / 10))

def test_halves_z_drops_the_oldest_value_of_an_odd_series():
    s = [1.0, 2.0, 4.0, 3.0, 5.0, 7.0]
    assert stats.halves_z([99.0] + s) == stats.halves_z(s)

def test_halves_z_needs_four_values():
    with pytest.raises(ValueError):
        stats.halves_z([1.0, 2.0, 3.0])
```

- [ ] **Step 2: Run them to see them fail**

Run: `pytest tests/test_readers.py tests/test_stats.py -v`
Expected: FAIL with `AttributeError` for `sampled_batches`, `sampled_rows` and `halves_z`.

- [ ] **Step 3: Implement the three functions**

- [ ] **Step 4: Run them to see them pass**

Run: `pytest tests/test_readers.py tests/test_stats.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add spartaplume/readers.py spartaplume/stats.py tests/test_readers.py tests/test_stats.py
git commit -m "feat: sampled batches across job segments, and a test of stationarity by halves"
```

---

### Task 2: The cost of a particle-step, from SPARTA's log

**Files:**
- Create: `spartaplume/cost.py`, `tests/test_cost.py`

**Interfaces:**
- Produces:
  - `cost.Loop(seconds: float, procs: int, steps: int, particles: int, moves: int)`, frozen.
  - `cost.read_loops(path) -> list[Loop]`.
    - One Loop per `Loop time of X on P procs for N steps with M particles` line, taken with the `Particle moves    = N (…)` line after it, in order. Zero-step loops are included.
    - A loop line with no moves line before the next loop line, or before the end of the file, raises `IncompleteRun`.
  - `cost.read_memory(path) -> float`: the largest `max` in any `total (ave,min,max) = a b c` line, in MB per rank. Raises `IncompleteRun` when there is none.
  - `cost.throughput(loops) -> float`: `Σ moves / Σ (seconds × procs)` over loops with `steps > 0`, in particle-moves per core-second. Raises `ValueError` when there are none.
  - `cost.core_hours(particle_steps: float, rate: float) -> float`: `particle_steps / rate / 3600`.
  - `cost.ScalingRow(procs: int, rate: float, speedup: float, efficiency: float)`.
  - `cost.scaling_table(rates: dict[int, float]) -> list[ScalingRow]`, sorted by `procs`; the port's bench uses it. `P0` is the smallest rank count.
    - `speedup = rate_P·P / (rate_P0·P0)`.
    - `efficiency = speedup·P0 / P`.

- [ ] **Step 1: Write the failing tests.** The log is inline text: no real log goes into the repository, since logs carry user paths.

```python
# tests/test_cost.py
LOG = """Memory usage per proc in Mbytes:
  particles (ave,min,max) = 1.5625 1.5625 1.5625
  total     (ave,min,max) = 3.36517 3.36517 3.36517
Step CPU Np
       0            0     6200
     300    0.0247076     6283
Loop time of 0.0247076 on 2 procs for 300 steps with 6283 particles

Particle moves    = 1890772 (1.89M)
Particle-moves/CPUsec/proc: 3.8263e+07
Memory usage per proc in Mbytes:
  total     (ave,min,max) = 3.1 3.0 5.0
Step CPU Np
     300            0     6283
Loop time of 6.665e-07 on 2 procs for 0 steps with 6283 particles

Particle moves    = 0 (0K)
"""

def test_read_loops_pairs_each_loop_with_its_moves(tmp_path):
    (tmp_path / "log").write_text(LOG)
    assert cost.read_loops(tmp_path / "log") == [cost.Loop(0.0247076, 2, 300, 6283, 1890772),
                                                 cost.Loop(6.665e-07, 2, 0, 6283, 0)]

def test_throughput_is_sparta_s_and_skips_empty_loops(tmp_path):
    (tmp_path / "log").write_text(LOG)
    assert cost.throughput(cost.read_loops(tmp_path / "log")) == pytest.approx(3.8263e7, rel=1e-4)

def test_read_memory_takes_the_largest_total(tmp_path):
    (tmp_path / "log").write_text(LOG)
    assert cost.read_memory(tmp_path / "log") == 5.0

def test_a_loop_without_its_moves_line_is_incomplete(tmp_path):
    (tmp_path / "log").write_text(LOG.split("Particle moves")[0])
    with pytest.raises(readers.IncompleteRun):
        cost.read_loops(tmp_path / "log")

def test_core_hours():
    assert cost.core_hours(3.6e9, 1.0e6) == pytest.approx(1.0)

def test_scaling_table():
    rows = cost.scaling_table({384: 1.5e6, 48: 2.0e6, 96: 1.9e6})
    assert [r.procs for r in rows] == [48, 96, 384]
    assert [r.speedup for r in rows] == pytest.approx([1.0, 1.9, 6.0])
    assert [r.efficiency for r in rows] == pytest.approx([1.0, 0.95, 0.75])
```

- [ ] **Step 2: Run them to see them fail**

Run: `pytest tests/test_cost.py -v`
Expected: FAIL with `ModuleNotFoundError: spartaplume.cost`.

- [ ] **Step 3: Implement `spartaplume/cost.py`** (regular expressions over the lines; no SPARTA needed).

- [ ] **Step 4: Run them to see them pass**

Run: `pytest tests/test_cost.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add spartaplume/cost.py tests/test_cost.py
git commit -m "feat: particle-step cost, memory and scaling from SPARTA logs"
```

---

### Task 3: The four pilot inputs

**Files:**
- Create: `tutorials/08-scaling/in.Kn100_zD25`, `in.Kn100_free`, `in.Kn0p1_zD25`, `in.Kn0p1_free`, `plate.body`, `free.body`
- Modify: `spartaplume/amr.py`, `spartaplume/inputs.py`
- Test: `tests/test_amr.py`, `tests/test_inputs.py`, `tests/test_tutorial_inputs.py`, `tests/test_physics_guard.py`

**Interfaces:**
- Consumes: `amr.RULE` and `amr.Rule` (`lambda_divisor`, `radius_divisor`, `floor_m`, `face_m`); 07's `in.adapt` (the rule's grid variables, its computes and its adapt loop); 05's `COLUMNS`; 06's probe surfaces and `compute flow`.
- Produces:
  - `amr.EXIT_PARTICLES = 20.0`.
  - `amr.exit_level(lam0_m: float, background_m: float, rule: Rule = RULE) -> int`: the smallest L ≥ 1 with `background_m / 2**(L-1) <= min(lam0_m / rule.lambda_divisor, rule.floor_m)`. On the disk r ≤ 0.1 m, so r/20 is below the floor and the floor sets the geometric term.
  - `amr.exit_fnum(n0: float, lam0_m: float, edges_m: Sequence[float], rule: Rule = RULE, per_cell: float = EXIT_PARTICLES) -> float`.
    - Formula: `n0 · prod(edges_m) / 8**(L-1) / per_cell`, with `L = exit_level(lam0_m, mean(edges_m), rule)`.
    - Background edges: (7/15, 19.07/41, 19.07/41).
    - Results: Kn100 → L7, ≈1.275e9. Kn0.1 → L8, ≈1.593e11.
  - `inputs.read_index(path) -> dict[str, str]`: the `variable NAME index VALUE` lines.
  - **A case input**, `in.<case>`, holds only:
    - comment lines;
    - `variable case string <name>`;
    - the guarded physics, equal-style: `Kn n0 T0 S0 U0 D H Lx Ls`, plus `Tw Py Pz` for plate cases;
    - `variable fnum index <exit_fnum, 4 significant digits>`;
    - `variable seed0 index <a seed no other case uses>`;
    - one `include plate.body` or `include free.body`.
  - **The bodies.**
    - Index numerics with the full defaults:
      - `mode full`, `maxlevel 10`;
      - `startup_transits 6`, `sample_transits 3`, `n_batches 20`;
      - `resume 0`, `stop_s 1.0e9`, `halt_sample_batches 1000000000`, `bench_steps 0`.
    - 07's rule constants, equal-style: `lam_div 3.0`, `r_div 20.0`, `floor 0.01`, `face_m 0.08`, `lam_n 1.0`.
    - Fences, `# --- begin plate` … `# --- end plate` in `plate.body` and `# --- begin free` … `# --- end free` in `free.body`, around:
      - the `read_surf` lines;
      - the surface-collision lines (`free.body` also holds `global surfmax 1000`);
      - the plate-face term of the rule (`onface`, `target`; the free twin's `target` is `v_t1`);
      - the sampled outputs.

      Outside the fences the two bodies are identical.
  - **Files a run writes**, read by Tasks 4 and 5:

    | file | written | contents |
    |---|---|---|
    | `run.vars` | once, at the fresh start | `variable mode string …`; `variable X equal …` for `maxlevel fnum n_batches startup_transits sample_transits` |
    | `legs.in` | when each stage begins | `variable stage string startup\|sampling`, `variable t_startup_end equal …`; from sampling on, `variable B equal …` and `variable S0 equal …` |
    | `restart.<step>` | at a halt, periodically, and at the end of startup | — |
    | `dump.plate.s<seg>.<step>` / `dump.probe.s<seg>.<step>` | every B steps of sampling | the batches: 05's and 06's columns |
    | `flows.s<seg>.txt` | every B steps of sampling | per batch: mean particles inserted (`v_inj`) and leaving (`v_out`) per step |
    | `dump.grid.<S_end>` | at S_end only | 07's grid columns |
    | `finished` | at the end | the step it finished on |

**The body's control flow.** This is the part a reader cannot derive. Everything not shown is tutorial 07's `in.adapt`, unchanged. `[plate]` marks a fenced line. The `bench` branch is for the port's bench, which reruns a restart for a fixed number of steps.

```
<index numerics>  <rule constants>  variable transit equal v_Lx/v_U0
if "${resume} == 1" then "jump SELF resume"
seed ${seed0}; dimension 3; global comm/sort yes; boundary o ro ro; create_box 0 ${Lx} 0 ${Ls} 0 ${Ls}
create_grid 15 41 41; balance_grid rcb cell; species ar.species Ar
mixture plume Ar vstream ${U0} 0.0 0.0 temp ${T0}; global nrho ${n0} fnum ${fnum}
[plate] read_surf plate.surf clip group plate
print "variable mode string ${mode}" file run.vars          # then append the other numerics
jump SELF setup
label resume
read_restart restart.* balance rcb part      # the newest restart, on however many ranks this segment has
seed $(v_seed0+step)                          # a new random stream for every segment
include legs.in
label setup                                   # both paths: everything a restart does not carry
collide vss plume ar.vss
[plate] surf_collide wall diffuse ${Tw} 1.0 / surf_modify plate collide wall
region exit cylinder x 0 0 $(0.5*v_D) -1.0 0.0; fix in emit/face plume xlo region exit
<07's computes g T lam lamref step cell, fix avg, the rule variables, fix rule>
compute bnd boundary plume n
variable inj equal f_in[1]
variable out equal c_bnd[1][1]+c_bnd[2][1]+c_bnd[4][1]+c_bnd[6][1]       # the four outflow faces
variable wallnow equal wall                   # seconds since SPARTA started; never tlimit
variable stepnow equal step
stats 100; stats_style step cpu dt time np ngrid maxlevel ncoll f_in[1]
if "${bench_steps} > 0" then "jump SELF bench"
if "${resume} == 1" then "jump SELF ${stage}"
timestep 1.0e-4; fix fillbal balance 100 1.1 rcb part; run 300; unfix fillbal
<07's adapt loop, capped at 15 passes>
variable t_startup_end equal $(time+v_startup_transits*v_transit)
print "variable stage string startup" file legs.in; print "variable t_startup_end equal ${t_startup_end}" append legs.in
label startup
fix dtr dt/reset 500 c_step 0.0 1; fix ad adapt 500 all refine coarsen value f_rule 1.0 0.5 thresh more less combine max maxlevel ${maxlevel}
fix bal balance 500 1.1 rcb part; fix wall halt 100 v_wallnow > ${stop_s} error soft
restart 5000 restart.*
label chunk
if "$(time) >= ${t_startup_end}" then "jump SELF startup_done"
variable next equal $(500*floor(step/500)+500)
run ${next} upto
if "$(step) < ${next}" then "jump SELF halted"
jump SELF chunk
label startup_done
unfix dtr; unfix ad; unfix bal; unfix wall
variable B equal $(100*ceil(v_sample_transits*v_transit/(dt*100*v_n_batches)))
variable S0 equal $(v_B*ceil(step/v_B))
if "${S0} > $(step)" then "run ${S0} upto"   # the first batch starts on the B grid; step and grid fixed from here
print "variable stage string sampling" file legs.in   # then append t_startup_end, B, S0
write_restart restart.*                       # the end-of-startup restart: the port's bench starts here
label sampling
variable S_end equal ${S0}+${n_batches}*${B}
[plate] 05's compute loads + fix ave ave/surf plate 1 ${B} ${B} c_loads[*] ave one
[plate] dump plate surf plate ${B} dump.plate.s$(step).* id v1x … area f_ave[*]
fix flows ave/time 1 ${B} ${B} v_inj v_out file flows.s$(step).txt
dump cells grid all ${S_end} dump.grid.* <07's columns>; dump_modify cells format float %.15g buffer no
restart $(10*v_B) restart.*
fix wall halt ${B} v_wallnow > ${stop_s} error soft
fix smoke halt ${B} v_stepnow >= $(step+v_halt_sample_batches*v_B) error soft
run ${S_end} upto
if "$(step) < ${S_end}" then "jump SELF halted"
print "finished at step $(step)" file finished
quit
label halted
write_restart restart.*
print "halted at step $(step): run the next segment to continue"
quit
label bench
run ${bench_steps}
quit
```

Why the flow is shaped this way. Comments in the body say each of these at its line.
- **Every `run` is followed by its own step test.** After a soft halt SPARTA skips every later `run` in the job (`Timer::force_timeout`).
- **The final grid dump uses `N = S_end`, defined inside the sampling run.** It writes exactly once, at `S_end`, and is compatible with `f_avg`'s `Nfreq` of 100. A `run 0` after the halt check would be skipped.
- **Halts and periodic restarts fall only on batch boundaries:** every `B` steps, and every `10·B`.
- **A resume before `S0` is harmless.** Every rule of `sampled_batches` ignores outputs at or before `S0`, and the log has `Np` at `S0`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_amr.py (append)
def test_exit_level_is_set_by_the_floor_at_kn_100():
    assert amr.exit_level(20.0, 0.4657) == 7

def test_exit_level_is_set_by_lambda_at_kn_0p1():
    assert amr.exit_level(0.02, 0.4657) == 8

def test_exit_fnum_counts_twenty_particles_in_that_cell():
    assert amr.exit_fnum(1.0e20, 1.0e3, (0.4, 0.4, 0.4)) == pytest.approx(1.0e20 * 0.064 / 8**6 / 20)
```

```python
# tests/test_inputs.py (append)
def test_read_index_reads_index_variables(tmp_path):
    (tmp_path / "in.x").write_text("variable fnum index 1.593e11\nvariable n0 equal 1.0\n")
    assert inputs.read_index(tmp_path / "in.x") == {"fnum": "1.593e11"}
```

```python
# tests/test_tutorial_inputs.py (append)
T08 = ROOT / "tutorials" / "08-scaling"
CASES08 = {"Kn100_zD25": "plate", "Kn100_free": "free", "Kn0p1_zD25": "plate", "Kn0p1_free": "free"}

def unfenced(path):  # the text with every '# --- begin X' ... '# --- end X' block removed
    ...

def test_08_bodies_differ_only_inside_their_fences():
    assert unfenced(T08 / "plate.body") == unfenced(T08 / "free.body")

@pytest.mark.parametrize("kind", ["plate", "free"])
def test_08_bodies_carry_tutorial_07s_rule(kind):
    v = inputs.read_variables(T08 / f"{kind}.body")
    assert amr.Rule(*(float(v[k]) for k in ("lam_div", "r_div", "floor", "face_m"))) == amr.RULE
    assert float(v["lam_n"]) == 1.0

@pytest.mark.parametrize("kind", ["plate", "free"])
def test_08_full_numerics_are_the_spec_values(kind):
    i = inputs.read_index(T08 / f"{kind}.body")
    assert (i["mode"], int(i["maxlevel"]), float(i["startup_transits"]), float(i["sample_transits"]),
            int(i["n_batches"])) == ("full", 10, 6.0, 3.0, 20)

@pytest.mark.parametrize("case,kind", CASES08.items())
def test_08_case_inputs_hold_only_the_case(case, kind):
    lines = code_lines(T08 / f"in.{case}")     # comments and blank lines dropped
    assert lines[-1] == f"include {kind}.body"
    assert all(l.split()[0] == "variable" for l in lines[:-1])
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

@pytest.mark.parametrize("kind", ["plate", "free"])
def test_08_what_a_restart_does_not_carry_comes_after_setup(kind):
    lines = code_lines(T08 / f"{kind}.body")
    setup = lines.index("label setup")
    needed = ["collide vss", "surf_collide", "surf_modify", "region exit", "fix in emit/face",
              "compute g grid", "fix avg ave/grid"]          # free.body's probes need surf_collide too
    for start in needed:
        where = [k for k, l in enumerate(lines) if l.startswith(start)]
        assert where and min(where) > setup, start

@pytest.mark.parametrize("kind", ["plate", "free"])
def test_08_the_sampling_window_is_decided_once(kind):
    lines = code_lines(T08 / f"{kind}.body")
    lo, hi = lines.index("label startup_done"), lines.index("label sampling")
    for name in ("B", "S0"):
        where = [k for k, l in enumerate(lines) if l.split()[:2] == ["variable", name]]
        assert where and all(lo < k < hi for k in where), name

@pytest.mark.parametrize("kind", ["plate", "free"])
def test_08_halts_on_the_wall_clock_never_tlimit(kind):
    text = (T08 / f"{kind}.body").read_text()
    assert "tlimit" not in text and "variable wallnow equal wall" in text

def test_08_plate_samples_tutorial_05s_columns():
    five = checking.tutorial_module("05-plate").COLUMNS
    [line] = [l for l in code_lines(T08 / "plate.body") if l.startswith("compute loads surf")]
    assert tuple(line.split()[5:]) == five
```

In `tests/test_physics_guard.py`, the exit-radius test also takes `tutorials/*/*.body`. A body defines no `D`, so for a body its last assertion changes: every `in.*` beside it that includes that body must define `D`. The guard over `tutorials/*/in.*` picks up the four case inputs by itself.

- [ ] **Step 2: Run them to see them fail**

Run: `pytest tests/test_amr.py tests/test_inputs.py tests/test_tutorial_inputs.py tests/test_physics_guard.py -v`
Expected: FAIL. `exit_level`, `exit_fnum` and `read_index` are missing, and the tutorial 08 files do not exist.

- [ ] **Step 3: Implement `amr.exit_level`, `amr.exit_fnum` and `inputs.read_index`.** Then write the four case inputs and the two bodies from 07's `in.adapt`, 05's sampling and 06's probes. Each case input's comment states its `fnum`, the exit level it is computed from, and the particle count that implies.

- [ ] **Step 4: Run them to see them pass, and the suite**

Run: `pytest tests/test_amr.py tests/test_inputs.py tests/test_tutorial_inputs.py tests/test_physics_guard.py -v && pytest -q -m "not needs_sparta"`
Expected: PASS.

- [ ] **Step 5: Parse every input with SPARTA, briefly.** This catches syntax errors before Task 4. In a scratch folder holding a case input, its body, `ar.*` and its surfaces, run:

`mpirun -np 2 $SPA -in in.Kn100_free -var mode smoke -var maxlevel 3 -var startup_transits 0.1 -var sample_transits 0.05 -var n_batches 4 -var fnum 2.3e11`

Expected: it ends `finished at step …`, with `legs.in`, `run.vars`, `dump.probe.s*`, `flows.s*.txt`, `dump.grid.*` and `finished` written. Repeat for `in.Kn100_zD25` (it writes `dump.plate.s*`).

- [ ] **Step 6: Commit**

```bash
git add spartaplume/amr.py spartaplume/inputs.py tutorials/08-scaling/in.* tutorials/08-scaling/*.body \
        tests/test_amr.py tests/test_inputs.py tests/test_tutorial_inputs.py tests/test_physics_guard.py
git commit -m "feat: the four pilot inputs at full resolution, in stages that resume across jobs"
```

---

### Task 4: Running a pilot in segments: segment.sh and run.sh

**Files:**
- Create: `tutorials/08-scaling/segment.sh`, `tutorials/08-scaling/run.sh`
- Modify: `tutorials/_lib.sh` (`run_sparta`)
- Test: `tests/test_scripts.py`, `tests/test_tutorials.py` (a `needs_sparta` test)

**Interfaces:**
- Consumes: `tutorials/_lib.sh` (`require_spa`, `write_surfaces`); the inputs of Task 3.
- Produces:
  - **`run_sparta INPUT [LOG [ARG…]]`**: every argument after LOG goes on to SPARTA. The port makes its MPI launch changes here, in one place.
  - **`segment.sh CASE_DIR [ARG…]`** runs one segment in `CASE_DIR`.
    - Input: the one `in.*` file there. Log: `log.segNN`, where NN is the number of existing `log.seg*` files plus one, as two digits.
    - It calls `run_sparta <input> log.segNN $(cat run.args) -var resume R ARG…`, where `R` is 1 when any `restart.*` exists, else 0.
    - It refuses to start fresh when no restart exists but `log.seg01` does: exit 1, "the first segment failed before any restart: prepare the case again".
    - Exit codes:
      - 0: `finished` exists;
      - 3: the newest restart's step is larger than before the segment ran;
      - 1: otherwise, with the message "the segment made no progress".
  - **`run.sh`**, with modes and a prepare step:
    - **No argument: the smoke.** It prepares every case in `${CASES:-the four}` with smoke `run.args`, then runs three segments per case:
      1. `segment.sh <case> -var stop_s 1`, which halts at the first startup check;
      2. `segment.sh <case> -var halt_sample_batches 3`, which halts three batches into sampling;
      3. `segment.sh <case>`, which finishes.

      It fails unless the exits are 3, 3, 0.
    - **`--prepare-full`.** It prepares the cases with an empty `run.args`, for the cluster.
    - **prepare** makes `$RUNS_DIR/08-scaling/<case>/`, holding:
      - the input and its body, `ar.species` and `ar.vss`;
      - the surfaces (`write_surfaces`);
      - `run.args`.

      It refuses a folder that holds a `restart.*` or `finished` file, unless `FORCE=1`.
  - **Smoke `run.args`:**

    ```
    -var mode smoke -var maxlevel 4 -var startup_transits 2 -var sample_transits 1 -var n_batches 6 -var fnum <F>
    ```

    `F = 2.3e10 × n0 / 6.62008e16`: tutorial 05's weight, scaled with the density. The builder may tune these to meet the 20-minute budget, within two limits:
    - `maxlevel ≥ 4`, so that face cells are at most 0.058 m;
    - `n_batches ≥ 4`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_scripts.py (append)
def prepare_full(tmp_path, cases="Kn100_free"):
    env = dict(os.environ, RUNS_DIR=str(tmp_path), CASES=cases)
    return subprocess.run(["bash", "tutorials/08-scaling/run.sh", "--prepare-full"], cwd=ROOT, env=env,
                          capture_output=True, text=True)

def test_prepare_full_writes_a_complete_case_folder(tmp_path):
    assert prepare_full(tmp_path).returncode == 0
    case = tmp_path / "08-scaling" / "Kn100_free"
    assert {"in.Kn100_free", "free.body", "ar.species", "ar.vss", "run.args"} <= {p.name for p in case.iterdir()}
    assert (case / "run.args").read_text().strip() == ""

def test_prepare_refuses_a_case_that_has_started(tmp_path):
    assert prepare_full(tmp_path).returncode == 0
    (tmp_path / "08-scaling" / "Kn100_free" / "restart.1200").write_text("")
    r = prepare_full(tmp_path)
    assert r.returncode != 0 and "restart" in r.stderr

def test_run_sparta_passes_extra_arguments_on(tmp_path):
    # a fake mpirun on PATH prints its arguments
    ...
    assert out.split()[-7:] == ["-in", "in.x", "-log", "log.x", "-var", "a", "1"]
```

The last test writes `tmp_path/"bin"/"mpirun"` (`#!/bin/sh` + `echo "$@"`, made executable). It runs `bash -c 'source tutorials/_lib.sh; RUN=<tmp>; run_sparta in.x log.x -var a 1'` with `PATH=<bin>:$PATH` and `SPA=/bin/true`. It asserts that the printed arguments end with `-in in.x -log log.x -var a 1`.

```python
# tests/test_tutorials.py (append)
def test_tutorial_08_smoke_resumes_in_startup_and_in_sampling():
    if not os.access(os.environ.get("SPA", ""), os.X_OK):
        pytest.skip("SPARTA not built (sparta/build.sh)")
    env = dict(os.environ, CASES="Kn100_free")
    subprocess.run(["bash", str(ROOT / "tutorials" / "08-scaling" / "run.sh")], env=env, check=True)
    case = Path(os.environ["RUNS_DIR"]) / "08-scaling" / "Kn100_free"
    starts = [int(readers.read_log_stats(case / f"log.seg0{k}")[0]["Step"][0]) for k in (1, 2, 3)]
    s0 = int(float(inputs.read_variables(case / "legs.in")["S0"]))
    assert (case / "finished").exists() and starts[0] == 0 and starts[1] < s0 <= starts[2]
```

- [ ] **Step 2: Run them to see them fail**

Run: `pytest tests/test_scripts.py tests/test_tutorials.py::test_tutorial_08_smoke_resumes_in_startup_and_in_sampling -v`
Expected: FAIL. `run.sh` and `segment.sh` are missing, and `run_sparta` drops extra arguments.

- [ ] **Step 3: Write `segment.sh`, `run.sh`, and the `run_sparta` change**

- [ ] **Step 4: Run them to see them pass, plus tutorial 07 through the changed `run_sparta`**

Run: the same command as Step 2, then `pytest tests/test_tutorials.py -v -k "07"`
Expected: PASS. The smoke test's logs show a halt at the first startup check (seg 1), a halt three batches into sampling (seg 2), and `finished` (seg 3).

- [ ] **Step 5: Commit**

```bash
git add tutorials/_lib.sh tutorials/08-scaling/segment.sh tutorials/08-scaling/run.sh \
        tests/test_scripts.py tests/test_tutorials.py
git commit -m "feat: pilot runs in segments that resume from restarts, and the laptop smoke through them"
```

---

### Task 5: The check and the figures

**Files:**
- Create: `tutorials/08-scaling/check.py`, `tutorials/08-scaling/plot.py`
- Modify: `spartaplume/checking.py`, `tutorials/07-amr/check.py`
- Test: `tests/test_checking.py`, `tests/test_amr.py`, `tests/test_tutorials.py`

**Interfaces:**
- Consumes:
  - from tutorial 07: `GridResult`, `add_grid_rows`, `grid_notes`;
  - from tutorial 05: `classify_rectangles`, `COLUMNS`;
  - from tutorial 06: `classify_probes`, which returns `(kind, radius_index, theta_bin)`;
  - from Tasks 1 and 2: `readers.sampled_batches`, `readers.sampled_rows`, `stats.halves_z`, `cost.*`;
  - `checking.max_z_limit(n, dof)`.
- Produces:
  - `checking.Report.demote(prefix: str, reason: str) -> int`.
    - It moves every row whose quantity starts with `prefix` into a note: `"<quantity>: <sparta> (reference <reference>, allowed <allowed>); not judged: <reason>"`.
    - It returns how many rows it moved.
  - `07-amr/check.py`:
    - `grid_from_columns(rule, maxlevel, lam_n, plate: params.Plate | None, dt, ngrid, columns) -> GridResult`. It is pure; `analyse_grid` reads 07's files and calls it.
    - `GridResult` gains `has_plate: bool`.
    - `add_grid_rows` adds the plate-face row only when `has_plate` is true.
    - `add_grid_rows(report, g, prefix: str = "")` and `grid_notes(report, g, prefix: str = "")` put `prefix` before every row and note, as 05's `add_plate_rows` does. Four cases share one report, so their rows must not collide.
  - `08-scaling/check.py`:
    - `CASES = ("Kn100_zD25", "Kn100_free", "Kn0p1_zD25", "Kn0p1_free")`.
    - `KN001_PARTICLE_STEPS = (1.9e14, 3.7e14)`: spec §7.5, option 1.
    - `analyse_case(case_dir: Path) -> CaseResult` and `check(run_dir: Path) -> Report`.
    - It raises `IncompleteRun` when a case folder, `finished`, `legs.in` or `run.vars` is missing, or when a log's loops (`cost.read_loops`) and stats blocks (`readers.read_log_stats`) do not pair up one to one.
  - **Rows, per case, each prefixed `"<case>: "`.** "smoke: note" marks the rows that smoke mode demotes.

    | row | reference, allowed | smoke |
    |---|---|---|
    | 07's grid rows, from `dump.grid.<S_end>`, the sampling `Dt`, and `Ngrid` over every stats row with step ≥ S0 | as in 07 | the collisional-cells row is a note |
    | cells at `maxlevel` still larger than their target | 0, exact | note |
    | particles read at each resume minus particles written there, max \|diff\| | 0, exact (absent with no resume) | row |
    | Np(S_end) − Np(S0) vs Σ inserted − Σ left (`flows`, each batch × B, rounded) | exact | row |
    | segments whose stats rows sum to zero `ncoll` | 0, exact | row |
    | `stationarity z, <series>` | \|z\| ≤ `max_z_limit(total series in the report, dof=n−2)` | note |
    | resumes in startup and in sampling (min of the two counts) | ≥ 1 | smoke only |

    The stationarity series:
    - plate: `F_x [N]` = 4·Σ press·area; `Q [W]` = 4·Σ ke·area; `mdot_inc [kg/s]` = 4·Σ mflux_incident·area, all over the upstream face; and `Np` at each batch end;
    - free: `outward flow, 4 m sphere [kg/s]`; `forward flow, plane [kg/s]` (both ×4); and `Np`.
  - **Notes:**
    - the mode, the segments and where each started, and N batches of B steps from S0;
    - throughput in startup and in sampling;
    - core-hours, and the largest memory per rank;
    - for Kn0p1_zD25: the Kn 0.01 option-1 projection, in core-hours and in days on 384 ranks, for both `KN001_PARTICLE_STEPS`;
    - §7.5's line: whether the measured rate is above or below 1e6 particle-moves per core-second.

    On the laptop these numbers only exercise the code. The port's cluster runs are what count.
  - `plot.py` writes `figures/history.png`, one panel per case:
    - each stationarity series per batch, normalized by its mean, with the two halves marked;
    - Np against simulated time over every segment, with the startup end and S0 marked.

    Use the dataviz skill when writing it.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_checking.py (append)
def test_demote_moves_matching_rows_to_notes_and_keeps_the_rest():
    r = checking.Report("t")
    r.add("A: capped", 3, 0, "exact", False)
    r.add("B: kept", 1, 1, "exact", True)
    assert r.demote("A: capped", "smoke run at maxlevel 4") == 1
    assert [row.quantity for row in r.rows] == ["B: kept"] and r.ok
    assert "not judged: smoke run at maxlevel 4" in r.notes[-1]
```

```python
# tests/test_amr.py (append), with the existing grid_result(**changes) helper
def test_a_free_twin_has_no_plate_face_row():
    report = checking.Report("t")
    seven.add_grid_rows(report, grid_result(has_plate=False))
    assert not any("plate's upstream face" in row.quantity for row in report.rows)

def test_grid_rows_carry_their_prefix():
    report = checking.Report("t")
    seven.add_grid_rows(report, grid_result(), prefix="Kn1_zD25: ")
    assert all(row.quantity.startswith("Kn1_zD25: ") for row in report.rows)
```

```python
# tests/test_tutorials.py: add "08-scaling" to TUTORIALS, PLOTS["08-scaling"] = ["history.png"], and:
def copy_08(tmp_path):   # the session's 08 run, copied so a test can damage it
    src = run_dir_or_skip("08-scaling")
    return Path(shutil.copytree(src, tmp_path / "08-scaling"))

def test_tutorial_08_catches_particles_lost_at_a_resume(tmp_path):
    run = copy_08(tmp_path)
    shift_first_np(run / "Kn100_free" / "log.seg02", -1)  # test helper: Np of the log's first stats row, minus 1
    report = load_check("08-scaling").check(run)
    assert not row(report, "Kn100_free: particles read at each resume minus particles written there").ok

def test_tutorial_08_refuses_a_missing_batch(tmp_path):
    run = copy_08(tmp_path)
    v = inputs.read_variables(run / "Kn100_free" / "legs.in")
    victim = next((run / "Kn100_free").glob(f"dump.probe.s*.{int(v['S0'] + 2 * v['B'])}"))
    victim.unlink()
    with pytest.raises(readers.IncompleteRun):
        load_check("08-scaling").check(run)

def test_tutorial_08_full_mode_judges_what_smoke_mode_notes(tmp_path):
    run = copy_08(tmp_path)
    vars_ = run / "Kn100_zD25" / "run.vars"
    vars_.write_text(vars_.read_text().replace("string smoke", "string full"))
    report = load_check("08-scaling").check(run)
    assert any(r.quantity == "Kn100_zD25: cells at maxlevel still larger than their target" for r in report.rows)
```

- [ ] **Step 2: Run them to see them fail**

Run: `pytest tests/test_checking.py tests/test_amr.py -v`, then `pytest tests/test_tutorials.py -v -k "08"`
Expected: FAIL. `demote`, `has_plate`, the prefixes and the tutorial 08 check are missing.

- [ ] **Step 3: Implement `Report.demote`, the tutorial 07 split, `check.py` and `plot.py`**

- [ ] **Step 4: The whole smoke, checked and timed**

Run: `time (bash tutorials/08-scaling/run.sh && python tutorials/08-scaling/check.py && python tutorials/08-scaling/plot.py)`
Expected: `overall: PASS`, with the demoted rows listed as notes. Real time is under 20 minutes. `figures/history.png` is written: open it and check the panels, labels and markers by eye.

- [ ] **Step 5: Run the tests and the suite**

Run: `pytest tests/test_checking.py tests/test_amr.py -v && pytest tests/test_tutorials.py -v -k "07 or 08" && pytest -q`
Expected: PASS. Tutorial 07's check still passes after the split.

- [ ] **Step 6: Commit**

```bash
git add spartaplume/checking.py tutorials/07-amr/check.py tutorials/08-scaling/check.py \
        tutorials/08-scaling/plot.py tests/test_checking.py tests/test_amr.py tests/test_tutorials.py
git commit -m "feat: tutorial 08's check: resolution, restart bookkeeping, stationarity and cost"
```

---

### Task 6: The lesson

**Files:**
- Create: `tutorials/08-scaling/README.md`
- Modify: `README.md` (tutorial table, row 08)

The README follows 05–07's shape: concept, the input, the check table, results, what is and is not established, try this. Sections:
1. **Why the laptop stops here.** The full-resolution cell counts and particle counts per pilot (from the smoke's grid and the estimate in the case comments), and what the cost question is for (§7.5).
2. **Many ranks.** `mpirun -np`, `balance_grid` and `fix balance`; what changes with the rank count (the random stream, never the physics).
3. **Restarts across jobs.**
   - A table of what a restart holds and what it does not.
   - The two paths that meet at `label setup`, and `legs.in`.
   - `fix halt` on `wall`, and why not `tlimit`; why every `run` has its own step test.
   - Batch alignment, the zero snapshot, superseded batches, and the final grid dump with `N = S_end`.
4. **The run window and the weight.**
   - Call 1 (startup counted from the adapt loop's end).
   - 20 particles per finest exit cell, with the numbers per case.
5. **Running it on the laptop.** The smoke, `segment.sh` by hand, and `--prepare-full`.
6. **The check, row by row**, and which rows smoke mode demotes and why.
7. **Results: the laptop smoke.** The check's table, as run in Task 5, and the minutes per case.
8. **On the cluster.** A placeholder: "written at the port (Task 7)".
9. **What is and is not established. Try this.**

- [ ] **Step 1: Write the README and the table row.** Take every number in it from the Task 5 run, and name the command that produced it.

- [ ] **Step 2: Run the suite**

Run: `pytest -q`
Expected: all pass.

- [ ] **Step 3: Commit**

```bash
git add tutorials/08-scaling/README.md README.md
git commit -m "docs: tutorial 08, the pilots at full resolution and restarts across jobs"
```

After Task 6, run the final whole-branch review. Then **stop and tell the owner that the port is next**. Merging the branch before the port is the owner's choice.

---

### Task 7: The port to the cluster (designed with the owner, from their cluster references)

This task is not executed in the implementation session. It starts when the owner is ready to port, and its design is settled then, from the owner's cluster references. Plan 3 fixes only what the port must deliver and the limits it must respect.

**Delivers:**
- **A cluster environment script**, sourced before building or running: the modules for MPI and Python, scratch paths for `SPARTA_BUILD` and `RUNS_DIR`, and the venv.
- **The SPARTA build on the cluster** with `sparta/build.sh`, plus the venv (`setup/venv.sh`) and a green `pytest -m "not needs_sparta"`.
- **A short job that proves the build.** It runs tutorials 00 and 01, one of them across two nodes.
- **A case job script** wrapping `segment.sh`. It passes `-var stop_s <walltime minus a margin>`, and on exit 3 says how to submit the next job.
- **The bench.** It uses the body's `bench_steps` branch, from Kn0p1_zD25's end-of-startup restart, at several rank counts up to 384. `cost.scaling_table` turns the logs into the table, and `check.py` and `plot.py` gain the bench's notes and `figures/scaling.png`. Rate per core and efficiency go on two charts, never a dual axis.
- **The four pilots run, checked on the cluster**, with the report, the figures and the small text files copied back.
- **The README's "On the cluster" and "Results: the cluster" sections.** These hold:
  - per pilot: cells, particles, steps, wall time, core-hours, memory per rank, and the stationarity rows;
  - the scaling table and throughput;
  - the Kn 0.01 projection;
  - one paragraph on §7.5's line, as input to tutorial 09's plan.

**Limits** (Global Constraints):
- No e-mail address, user name or user home path in any committed file. A job script carries no `-M`.
- At most 2 nodes of 192 cores and 120 h per job.
- Tests pin each of these: they scan the job scripts for an address or a home path, compare the walltime line with the margin the script assumes, and check the node and hour limits.

**Who does what:** the owner runs every git remote/push/clone/pull command and every submission. The executor writes the scripts and tests on the laptop, and reads the results back.
