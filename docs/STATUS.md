# Where the project stands

Updated 2026-12-10, when plan 3 (tutorial 08) was merged. This file carries what a new
session (on the laptop or on the cluster) needs that the code and the plans do not
say. Update it whenever a plan is merged.

## Done

- Plans 1–3 are on `main`: tutorials 00–08.
- The last full suite passed: `python -m pytest -q`, 216 tests, on the laptop (WSL, NP = 4),
  about 35 minutes.
- Tutorial 08 is ready for the cluster:
  - the four pilot cases at full resolution;
  - `segment.sh`, which runs one segment per job and resumes from restarts;
  - the check and the plot.

  Its laptop smoke passes: four cases in 687 s, three segments each, overall PASS. The
  numbers are in [tutorials/08-scaling/README.md](../tutorials/08-scaling/README.md),
  "Results: the laptop smoke".

## Next: Task 7 of plan 3, the port to the cluster

What the port must deliver, and its limits, are in
[the plan](superpowers/plans/2026-12-10-plan3-scaling-tutorial-08.md), "Task 7". Its
design is settled with the owner, from the owner's cluster references:
- example job scripts;
- the module setup (compiler, MPI, CMake, Python);
- the queue limits;
- the scratch paths.

Ask for those references first; do not invent a scheduler setup. The plan expected the
scripts to be written on the laptop. The owner has since chosen to continue the work on
the cluster itself, so a session there writes them in place.

### Bringing a fresh cluster checkout up

1. **The owner** clones this repository with `rarefiedPlume` beside it, or sets
   `RAREFIEDPLUME_DIR`. Use the `rarefiedPlume` commit in
   [data/rarefiedplume-commit](../data/rarefiedplume-commit) or newer; every check prints
   the commit it ran against.
2. **The owner** puts the SPARTA 24Sep2025 tarball at `../sparta.tar.gz`, or points
   `SPARTA_TARBALL` at it. `sparta/build.sh` refuses any other version
   (`sparta/VERSION`).
3. **The cluster environment script**, Task 7's first deliverable, written with the
   owner. It loads the modules, then sets `SPARTA_BUILD` and `RUNS_DIR` to scratch
   before sourcing `sparta/env.sh`, which keeps any variable already set.
   - The venv path is `$HOME/spartaPlume-venv`, fixed in `setup/venv.sh` and
     `sparta/env.sh`. Change both together if the cluster wants it elsewhere.
4. **Build and test:**
   - `bash sparta/build.sh`, then `bash setup/venv.sh`;
   - `python -m pytest -q -m "not needs_sparta"`. This is safe on a login node: only
     `tests/test_tutorials.py` starts SPARTA, and it is marked `needs_sparta`.
   - Run SPARTA itself only inside jobs.
5. **Then, in order:**
   1. the build-proof job (tutorials 00 and 01, one across two nodes);
   2. the bench;
   3. the four pilots: `bash tutorials/08-scaling/run.sh --prepare-full` once, then one
      job per segment, each running `tutorials/08-scaling/segment.sh <case folder>
      -var stop_s <walltime minus a margin>`. Its exit code: 0 finished, 3 submit the
      next segment, 1 stop and look.

### Before the expensive runs: minors left open

The final review of plan 3 left these minor findings open, ranked by how much they matter
on the cluster. The owner decides whether to fix them before the pilots run. Each fix is
a line or two plus a test.

1. **Exit code after a crash.** `segment.sh` exits 3 ("run it again") even when SPARTA
   crashed after a periodic restart. A job chain then resubmits, which only makes no
   progress (exit 1) if the crash repeats.
2. **A first segment still running.** `run.sh --prepare-full` refuses a started case by
   its restart or `finished` file, so it misses a first segment still running before
   its first restart. Also check for `log.seg*`.
3. **`legs.in` and the end-of-startup restart.** `legs.in` is written before that
   restart. A kill during the `write_restart` leaves `stage sampling` beside a
   startup-phase restart. Writing `legs.in` after the restart is safe: the recomputed B
   and S_start come out the same.
4. **Numerics changed mid-run.** Extra arguments to `segment.sh` can change `maxlevel`
   or `n_batches` partway through a run, while `run.vars` records only the first
   segment's values. Restrict the pass-through to `stop_s`, `halt_sample_batches` and
   `bench_steps`.
5. **Log numbering.** `segment.sh` numbers logs by count + 1, so a log deleted by hand
   makes the next segment overwrite the last one. Use the highest number + 1.
6. **Output names (docs only).** "Outputs are named after the step the segment started
   on" is wrong for the segment that enters sampling: it starts at 800 but names its
   files `s1500`. The phrase is in the README, a body comment and a `readers.py`
   docstring.
7. **The full-mode test.** It asserts only the capped-cells row. Also assert that the
   collisional-cells and stationarity rows are judged.
8. **The after-setup test.** It checks order only, not that both paths reach
   `label setup`.

## Decisions taken while building tutorial 08

The executor's ledger is scratch and not kept; these are its rulings. Each one ends with
what it costs if it is wrong.

- **`S_start` instead of `S0`.** The plan named the sampling start `S0`, which every case
  input already uses for the speed ratio. It is now `S_start`. The plan's text still
  says `S0`. *Cost:* none found.
- **No `quit`.** SPARTA's `quit` exits with status 1 even on success, so every input
  path jumps to a final `label end`. *Cost:* none found.
- **`global surfmax 10000` in the free twins.** Their probes are read on the 0.47 m
  background cells; the worst cell meets up to 9,678 triangles. *Cost:* a loud SPARTA
  error if that is exceeded; otherwise memory.
- **A `v_net` column in the flows file.** `fix ave/time` writes only 6 significant
  digits, so the check sums the net change. *Cost:* none found.
- **`lam_n 2` in 08, where 07 has 1.** Lone resident molecules gave roundoff
  temperatures and false targets at Kn = 0.1. *Cost:* λ is ignored in cells averaging
  1–2 particles a step.
- **The step targets 0.18 τ in 08, where 07 targets 0.2.** The step is set on one window
  and checked on a later one. *Cost:* 10 % shorter steps where collisions set the step.
- **Np's stationarity z is a note, not a judged row.** Neighbouring batch-end counts
  are correlated, which the halves test does not allow for. *Cost:* if the plate loads
  are correlated too, false FAILs remain possible. Consider reporting each series'
  lag-1 autocorrelation once real batch series exist.
- **Fixed after the final review:**
  - the check reads a killed segment's log up to the next resume;
  - the smoke refuses a full run that has begun;
  - `segment.sh` exits 0 at once on a finished case.

## After the port

- **Tutorial 08's README** gains "On the cluster" and "Results: the cluster" (Task 7).
- **Plan 4, tutorial 09:** sizing the Kn_e = 0.01 runs from the throughput the bench
  measures (spec §7.5).
- **Plan 5, tutorials 10–11:** comparison with Cai and USP–DSMC, and the study.
- **Open for tutorial 11's case generator:** tutorials 07 and 08 differ on `lam_n` (1
  and 2) and on the step's τ fraction (0.2 and 0.18). It must choose.
