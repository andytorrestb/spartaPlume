# Tutorial 08: the pilots at full resolution, and restarts across jobs

**Concept:** the four pilot cases at the study's full resolution, each run as a chain of
segments that each resume from a restart file. A cluster job has a wall-clock limit,
and one of these runs outlasts it, so each job runs one segment. On the laptop a
coarsened copy, the *smoke*, runs every segment boundary the cluster will meet. The
check proves that nothing is lost at a boundary, and measures what a run costs.

```bash
source sparta/env.sh
bash tutorials/08-scaling/run.sh            # the smoke: four cases, three segments each, about 11 minutes
python tutorials/08-scaling/check.py
python tutorials/08-scaling/plot.py         # figures/history.png
```

| case | what it is | exit Kn | `fnum` (full) | `seed0` |
|---|---|---|---|---|
| `Kn100_zD25` | the diffuse plate at z/D = 25 | 100 | 1.275e9 | 80001 |
| `Kn100_free` | its free twin: probes, no plate | 100 | 1.275e9 | 80002 |
| `Kn0p1_zD25` | the plate at z/D = 25 | 0.1 | 1.594e11 | 80003 |
| `Kn0p1_free` | its free twin | 0.1 | 1.594e11 | 80004 |

Each `in.<case>` holds only its case: the exit state, the geometry, `fnum` and the
seed. Then it includes one of two bodies, `plate.body` or `free.body`. The bodies are
the run. They are the same file apart from the blocks between `# --- begin plate` and
`# --- end plate` (`free` in free.body), and `tests/test_tutorial_inputs.py` holds them
to that.

## Why the laptop stops here

- **The grid is not the problem.** The smoke stops refining at level 4 (58 mm). There
  the plate cases have 172,364 flow cells, the free twins 110,853, and 4,196 cells
  near the exit are still larger than the rule asks. They need 3 more levels at
  Kn = 100 (7.3 mm, level 7) and 4 at Kn = 0.1 (3.6 mm, level 8). Count 8 children
  for every further level each capped cell needs, and the full grids come to about
  2.0 to 2.7e5 cells (from the smoke's `dump.grid.<S_end>`).
- **The particles and the steps are.**
  - About 3 million particles fill the Kn = 100 free twin, and about 23 million the
    Kn = 0.1 one (the estimates in the case inputs); the plates add their reflected
    gas.
  - The finest cells set one global step for the whole domain, and they are 8 to 16
    times smaller than the smoke's. That step must still cover 9 transits of 9.9 ms:
    well over ten thousand steps.
- **What the cost is for** (spec section 7.5). The Kn = 0.01 reference run (option 1)
  needs 1.9 to 3.7e14 particle-steps. Whether that takes days or months depends on
  SPARTA's throughput, in particle-moves per core-second. These pilots measure it on
  the cluster, at full resolution.

## Many ranks

- **`mpirun -np N`** runs N copies of SPARTA, the *ranks*, each owning part of the grid
  and the particles in it. `run_sparta` in `tutorials/_lib.sh` is the one place that
  launches SPARTA, with `NP` ranks (default 4). The cluster's own launcher goes there
  at the port.
- **Balancing.**
  - `balance_grid rcb cell` splits the starting grid evenly by cells.
  - `fix balance` re-splits it during the run by particles (`rcb part`). It runs every
    100 steps while the domain fills and every 500 in startup, whenever the busiest
    rank holds more than 1.1 times the average.
  - `read_restart ... balance rcb part` splits a restart over however many ranks the
    resuming job has. That need not be the number that wrote it.
- **What the rank count changes: the random numbers, never the physics.**
  - Each rank draws from its own random stream. A run on 4 ranks and one on 384 differ
    as two seeds do.
  - `global comm/sort yes` sorts the particles each rank receives by sender. Without
    it, the order messages happen to arrive in would change which particle draws
    which number, and a run would not repeat even on the same rank count.

## Restarts across jobs

### What a restart file holds

| a restart holds | a restart does not hold |
|---|---|
| the box and its boundaries | the seed |
| the grid, as adapted | fixes, computes, regions, variables |
| species and mixtures | `collide` (the collision model) |
| the surfaces, and `global surfmax` | `surf_collide` and `surf_modify` (how surfaces collide) |
| the particles | `stats`, dumps, every output setting |
| the step, the time and `dt` | |

### Two paths that meet at `label setup`

```
if "${resume} == 1" then "jump SELF resume"
seed ${seed0}  ...  create_box, create_grid, species, read_surf ...   jump SELF setup
label resume
read_restart restart.* balance rcb part
seed $(v_seed0+step)
include legs.in
label setup
collide ...  surf_collide ...  fixes, computes, variables ...
if "${resume} == 1" then "jump SELF ${stage}"
```

- **A fresh segment** builds the box. **A resumed one** reads the newest restart
  (`restart.*` picks the largest step).
- **The resumed segment gets a new seed.** The same seed would replay the first
  segment's random numbers from a different state.
- **Everything a restart forgets comes after `label setup`**, so both paths declare
  it. `tests/test_tutorial_inputs.py` fails if any of it moves above that label. Here
  SPARTA would also refuse a resumed segment without `collide` (see "Try this"). An
  input without `compute lambda/grid` would run collisionless and look fine, which
  is what the check's `ncoll` row is for.
- **`legs.in` says where a run is.** It is written by the run itself:

  ```
  variable stage string sampling
  variable t_startup_end equal 0.135046643126559
  variable B equal 100
  variable S_start equal 1500
  ```

  It holds the stage to jump to, when startup ends, and once sampling begins, the batch
  length `B` and the first sampled step `S_start`. These are decided once, by the
  segment that reaches them, and every later segment reads them rather than working
  them out again: a recomputed `S_start` would shift the batches.

### Stopping before the job is killed

```
variable  wallnow equal wall
fix       wall halt 100 v_wallnow > ${stop_s} error soft
```

- **`wall`** is the seconds since SPARTA started. A job script passes
  `-var stop_s <its wall-clock limit minus a margin>`.
- **Not `fix halt ... tlimit`**: tlimit times only the current `run` command, and this
  input is many short runs.
- **`error soft`** stops the run cleanly at the next check: every 100 steps in
  startup, every batch in sampling. The input then writes a restart and ends.
- **Every `run` tests its own end.** After a soft halt SPARTA skips every later `run`
  in the job without a word, so each run is followed by
  `if "$(step) < ${next}" then "jump SELF halted"`.
- **The input never uses `quit`.** In SPARTA 24Sep2025 `quit` exits with status 1 even
  on success, so every path jumps to `label end` and the input ends by running out of
  lines.

### Batches that line up across segments

- **`B` is a multiple of 100**, the averaging window of `fix ave/grid`, and
  **`S_start` is the next multiple of `B`** after startup. A short `run ${S_start} upto`
  gets there.
- **Halts and periodic restarts fall only on batch boundaries** (`fix halt ... ${B}`,
  `restart $(10*v_B)`), so a resumed segment's batches continue the first one's grid.
- **Every output is named after the step its segment started on**:
  `dump.plate.s1500.*`, `dump.plate.s1800.*`, `flows.s1500.txt`. A resumed segment never
  overwrites an earlier one's.
- **The zero snapshot.** A dump writes once at the step it is defined, before any
  averaging, so each segment's first snapshot is all zeros. The check skips it.
- **Superseded batches.** A job killed after its last restart leaves batches past that
  restart. The next segment redoes them, and the check takes each batch from the
  latest segment that wrote it.
- **A killed job's log.** Its run never printed its `Loop time` line. The check reads
  its rows up to the step the next segment resumed from, and leaves its time out of
  the cost. `stats_modify flush yes` sends every row to the log as it is printed, so a
  kill loses none. Only the last segment must have finished. A segment that failed
  before its first step, printing no stats, is passed over.
- **A restart cut short.** A job killed while writing a restart leaves a truncated
  newest `restart.*`. The next segment cannot read it, and `segment.sh` reports no
  progress. Delete that file and run `segment.sh` again: it resumes from the restart
  before.
- **The final grid** is dumped once, at `S_end`, by a dump defined with `N = S_end`
  inside the sampling run. A separate `run` after it would be skipped if a halt fired
  on the last step.

## The run window and the weight

- **Startup is counted from the end of the adapt loop**: 6 transits there, one transit
  being Lx/U0 = 9.90 ms. The early passes on coarse cells take long steps, so counting
  from t = 0 would leave the flow little time on its final grid. Sampling is 3 transits
  in 20 batches.
- **`fnum` puts 20 particles at the exit density in the finest exit cell**
  (`spartaplume.amr.exit_fnum`). That is twice the rule's 10 per collisional cell,
  because cells at the disk's edge are only partly inside it.

  | exit Kn | finest exit cell | `fnum` |
  |---|---|---|
  | 100 | level 7, 7.3 mm (the 10 mm floor) | 1.275e9 |
  | 0.1 | level 8, 3.6 mm (λ/3) | 1.594e11 |

## Four things the full resolution changed from tutorial 07

1. **`global surfmax 10000`** in the free twins. 06 and 07 read the probes on refined
   grids, where 1000 triangles per cell was enough. Here they are read on the 0.47 m
   background cells, and the cell beside the exit on the axis touches up to 9,678 of
   them (counted from their bounding boxes). The same crowding makes the free twins'
   fill slow: every particle in such a cell is tested against thousands of triangles.
   That is why their first segment takes 170 s against the plates' 45.
2. **`lam_n 2`, where 07 has 1.** At Kn = 0.1 the smoke found cells holding one molecule
   for a whole averaging window. Such a cell averages exactly one particle a step, so
   07's gate trusts it, but its "temperature" is roundoff (1e-13 K) and its λ is
   about 1 m where the density says 5.7 km. Fifteen cells per case were then "larger
   than their target". Two particles a step shuts them out.
3. **`compute dt/grid ... 0.9 0.18`, where 07 has `0.9 0.2`.** The step is set from one
   averaging window and checked on a later one. 07 already gives the transit limit
   10 % of room for that. At Kn = 0.1 the collision time sets the step, and asking for
   exactly the checked 0.2 τ failed the check at 0.200022.
4. **The flows file records the net change `v_net = v_inj - v_out`.** `fix ave/time`
   writes 6 significant digits, and SPARTA offers no other format. A batch mean of
   1e5 insertions a step cannot give the batch's total to the particle, but the net
   change, close to zero, can.

At Kn = 1, 07's own case, neither 2 nor 3 ever bound: its check finds the λ term sets
no target and dt/τ ≤ 0.057. So 07 keeps its values and its results.

## Running it

- **The smoke** (`bash run.sh`). For every case in `$CASES` (default all four), it
  prepares a folder, then runs three segments:
  1. `segment.sh <case> -var stop_s 1`, which halts at the first startup check;
  2. `segment.sh <case> -var halt_sample_batches 3`, which halts three batches into
     sampling;
  3. `segment.sh <case>`, which finishes.

  The run fails unless the segments exit 3, 3 and 0. Its `run.args` coarsens the run:
  `-var mode smoke -var maxlevel 4 -var startup_transits 2 -var sample_transits 1
  -var n_batches 6`, with `fnum` at tutorial 05's 2.3e10 scaled by the density.
- **`segment.sh CASE_DIR [-var NAME VALUE ...]`** runs one segment by hand.
  - It resumes when a `restart.*` exists, and passes `run.args` and your arguments on
    to SPARTA.
  - It writes `log.seg01`, `log.seg02`, ...
  - Its exit code: 0 finished; 3 halted with a newer restart, so run it again; 1 no
    progress. It also refuses to start fresh in a folder whose first segment failed
    before any restart.
  - On a finished case it exits 0 at once, without starting SPARTA. A chain of jobs
    queued past the end therefore does no harm: resuming a finished run would redo
    its last batches, and could rewrite the final grid from empty averages.
- **`bash run.sh --prepare-full`** prepares the four folders at full resolution, with
  an empty `run.args`, for the cluster. It refuses a folder that holds a restart or
  `finished` file: a started run is worth more than a fresh one. `FORCE=1` overrides.
  The smoke starts its folders afresh, but refuses one holding a full-resolution run
  that has begun (a `run.args` without `mode smoke`, beside a restart, a log or
  `finished`). `FORCE=1` overrides that too.

## The check, row by row

For each case, every row prefixed with its name:

| row | reference | allowed | smoke |
|---|---|---|---|
| tutorial 07's grid rows, on `dump.grid.<S_end>` | as in 07 | as in 07 | collisional cells: a note |
| cells at `maxlevel` still larger than their target | 0 | exact | a note |
| particles read at each resume minus those written there | 0 | exact | row |
| Np(S_end) − Np(S_start) against inserted − left, from `flows` | equal | exact | row |
| segments that took steps but whose stats rows sum to zero `ncoll` | 0 | exact | row |
| stationarity z of each batch series but Np | 0 | \|z\| ≤ `max_z_limit(those series, dof = n − 2)` | a note |
| resumes in startup and in sampling, the fewer of the two | 1 | ≥ 1 | smoke only |

- **The resume row** compares the first stats row of each segment with the row the
  segment before printed at that step. A restart that lost particles fails it.
- **The in − out row** is the bookkeeping of the whole sampling window: every particle
  Np gained or lost entered through the exit or left through an outflow face.
- **The `ncoll` row** catches a resumed segment that forgot `collide`.
- **Stationarity**: each batch series' second half against its first, in standard
  errors. The series are F_x, Q and ṁ_inc for the plates, and the outward flow
  through the 4 m sphere and the forward flow through the virtual plate for the free
  twins.
- **Np is shown, not judged.** Its z is a note, and it is plotted. Np at a batch's end
  is one instant of a count whose particles stay in the domain for several batches.
  So neighbouring values are correlated, and the halves test, which assumes
  independent batches, would fail runs that are steady.
- **What smoke mode turns into notes, and why.** At `maxlevel 4` the cells near the exit
  are capped. At the smoke's weight the Kn = 0.1 plume's collisional cells hold too
  few particles. Six batches are too few to judge stationarity. The values still
  print, marked "not judged".
- **Cost, as notes:** throughput in startup and in sampling, core-hours, the largest
  memory on one rank, and for `Kn0p1_zD25` the Kn = 0.01 option-1 projection at that
  rate, against section 7.5's line of 1e6 particle-moves per core-second.

## Results: the laptop smoke

`time (bash run.sh && python check.py && python plot.py)`: 687 s on 4 ranks, overall
**PASS**. Per case, from the folders' file times:

| case | segment 1 | segment 2 | segment 3 | all |
|---|---|---|---|---|
| Kn100_zD25 | 47 s | 38 s | 14 s | 99 s |
| Kn100_free | 170 s | 30 s | 11 s | 211 s |
| Kn0p1_zD25 | 42 s | 80 s | 20 s | 142 s |
| Kn0p1_free | 168 s | 31 s | 10 s | 209 s |

- **The segments.** Every case halts at step 800, the first startup check after a
  4-pass adapt loop: 25,215 → 54,090 → 96,930 → 179,810 → 179,810 cells for the
  plates, 25,215 → 52,109 → 81,481 → 110,853 → 110,853 for the free twins.
  Sampling starts at step 1500 with B = 100 at Kn = 100, and at step 3000 with
  B = 200 at Kn = 0.1, where the collision time shortens the step. The second
  halt comes three batches in (steps 1800 and 3600), and the runs finish at 2100 and
  4200.
- **Restarts.** At both resumes of every case the particles read equal the particles
  written. Np(S_end) − Np(S_start) equals inserted − left exactly: 812, 709, −598 and
  245 particles. Every segment collided.
- **The grid.** SPARTA's ratio and `amr`'s agree to 4e-13. No cell below `maxlevel`
  is larger than its target. Face cells are 0.0582 m, under 0.08. dt/τ is at most
  0.0011 at Kn = 100 and 0.180 at Kn = 0.1; dt/transit is at most 0.90 and 0.15.
- **Not judged (smoke).**
  - Stationarity |z| at most 1.85, against 15.54. Np's, a note in every mode, at most
    1.95.
  - Collisional cells under 10 particles a step: 116 and 19 at Kn = 0.1.
  - Capped cells: 4,196 per case.
- **Cost on this laptop.**

  | case | startup | sampling | core-hours | memory per rank |
  |---|---|---|---|---|
  | Kn100_zD25 | 2.17e6 | 2.88e6 | 0.106 | 76.8 MB |
  | Kn100_free | 3.06e5 | 1.24e6 | 0.230 | 65.4 MB |
  | Kn0p1_zD25 | 3.32e6 | 4.11e6 | 0.152 | 73.2 MB |
  | Kn0p1_free | 6.04e5 | 2.77e6 | 0.226 | 64.7 MB |

  Throughput is in particle-moves per core-second. At 4.11e6 the Kn = 0.01
  reference would take 1.3 to 2.5e4 core-hours, 1.4 to 2.7 days on 384 ranks. That is
  a laptop core on a coarse grid with 0.5 million particles: it shows the
  arithmetic, not the answer.

**`figures/history.png`**, one column per case. Top: Np
against simulated time, with the end of startup, the sampling window and the two
resumes. Bottom: each stationarity series per batch over its mean, with the split
between the halves and each series' z.

## On the cluster

Written at the port (Task 7 of the plan), with the cluster's own references: the job
scripts, the build, the environment, the scaling bench and the four full runs.

## Try this

Move the `collide` line in `plate.body` from below `label setup` up into the fresh
path, just before `jump SELF setup`, so that only a fresh segment declares it. Rerun
the smoke for one case (`CASES=Kn100_zD25 bash run.sh`).

- Segment 1 runs as before and halts at step 800.
- Segment 2 resumes without a collision model, and SPARTA stops it at once:
  `ERROR: Compute lambda/grid requires a collision style be defined`. `segment.sh`
  reports "the segment made no progress" and exits 1, and `run.sh` stops.

The restart did not carry `collide`, exactly as the table above says. Here the rule's
`compute lambda/grid` happens to need it. Restore the line.

## What this tutorial establishes

- **Established:**
  - a run survives being cut into jobs: particles, batches, the step and the grid
    carry over exactly, in startup and in sampling;
  - the full-resolution inputs, coarsened, meet tutorial 07's rule at all four
    cases, including the λ term and the collision-time limit at Kn = 0.1;
  - the check and the cost notes work on real output.
- **Not established:**
  - anything at full resolution: that is the cluster's run;
  - SPARTA's throughput on the cluster, and so the Kn = 0.01 cost;
  - stationarity: six batches cannot show it.
