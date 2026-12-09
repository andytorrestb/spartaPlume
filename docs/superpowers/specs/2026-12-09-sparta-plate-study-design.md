# SPARTA plate-impingement study: a tutorial ladder to an independent resolution check

Date: 2026-12-09. Status: approved by the owner, 2026-12-09 (Kn_e = 0.01 plan: options
1 and 2 together, §7.5).
Repository: `MS_Thesis/spartaPlume/` (new; `rarefiedPlume` is read, never modified).
Reference study: `rarefiedPlume/cases/plate-unigas-2/` (uniGasFoam hybrid USP–DSMC).

## 1. Intent and why

The owner's plate-impingement study (`plate-unigas-2`) runs Cai's argon plume onto a
plate on uniGasFoam's hybrid USP–DSMC solver. Nothing in its results looks wrong, but
the owner is not sure the **resolution** makes sense: USP is allowed cells larger than
the mean free path, and the mesh is sized by a precomputed collisionless rule.

SPARTA is to be the **independent check**: the same physics, solved by pure DSMC with
SPARTA's own adaptive mesh refinement (AMR), resolved by DSMC criteria. If the SPARTA
setup can show that its own resolution is right, the owner adopts SPARTA and it
**replaces USP–DSMC in the comparisons**.

This is also the owner's **introduction to SPARTA**, a tool they expect to use in
future work. The fundamentals matter as much as the study. So the work is delivered as
a ladder of tutorials, each teaching one SPARTA concept and each a step toward the
study, in a dedicated repository that cannot interfere with other projects.

## 2. Goals, non-goals, anti-goals

### Goals
- **G1.** A new repository `spartaPlume`, beside `rarefiedPlume` in `MS_Thesis`.
- **G2.** Tutorials 00–11 (§7.8). Each is a hand-written SPARTA input, a lesson, and a
  check against a known answer. 00–07 run on WSL in minutes.
- **G3.** The physics of `plate-unigas-2`, exactly (§7.2), enforced by a test.
- **G4.** Resolution by DSMC criteria, with AMR at the exit and at the plate (§7.4).
- **G5.** Comparisons of **expansion** (free twins) and **impingement** (plate cases)
  quantities, SPARTA vs Cai vs USP–DSMC, through `plumetools`' file formats (§7.6).
- **G6.** **Proof of resolution:** a convergence study on the pilot cases (§7.7).
- **G7.** A generator and cluster job scripts for the 30 cases of `plate-unigas-2`.

### Non-goals
- Kn_GLL-driven refinement (dropped by the owner, 2026-12-09; §7.4 says where it may
  return). Kn_GLL may be computed after a run, as a diagnostic only (§7.6).
- A hybrid or BGK/USP method in SPARTA.
- Replicating `plate-unigas-2`'s auto-stop or its per-parcel first-hit counting
  (`wallHits`): both need solver code. A fixed run window plus a stationarity check
  is used instead (§7.9).
- Kn_e = 0.001 and 0.0001 (not in `plate-unigas-2`).
- Kokkos/GPU builds.
- Editing `rarefiedPlume`, or SPARTA's distributed sources, except as decided in §7.5.

### Anti-goals (a failure even if it runs)
- **Copying uniGasFoam's numerics** (cell sizes, particle weight, time step). That
  would reproduce what is being checked.
- Physics that drifts from `plate-unigas-2` (exit state, gas, plate, domain).
- A tutorial whose check only shows "it ran".
- Python wrappers that hide the SPARTA input language in tutorials 00–10.
- A comparison that hides a difference behind a tolerance, or any claim of physical
  validation (the `rarefiedPlume` rule carries over).

## 3. Constraints

- **SPARTA 24Sep2025**, source at `MS_Thesis/sparta-24Sep2025` (tarball
  `MS_Thesis/sparta.tar.gz`), built with CMake and MPI. **64-bit grid-cell IDs are
  required** (`-DSPARTA_BIGBIG`). The default `SPARTA_BIG` uses 32-bit cell IDs
  (`src/spatype.h`), about 8 levels of 2×2×2 refinement. The z/D = 400 domain
  (82 m) refined to sub-millimetre cells needs about 17.
- **WSL (laptop):** Ubuntu, 24 threads, 25 GB, `mpicxx`, `cmake`, `python3` with numpy
  and scipy; `plumetools` imports from it (checked 2026-12-09). The system numpy is
  older than `plumetools.plateugf.caiplate` needs (`np.trapezoid`), so the repository
  uses its own venv. Laptop runs are preliminary only (the owner's standing rule).
- **Cluster (HPC):** PBS/Moab (`msub`).
  - Nodes: 192 cores and **1.5 TB RAM** each.
  - One job may use **up to 2 nodes** (384 cores), for 120 h (`longq`). Longer runs
    resubmit from restart files.
  - Environment from `rarefiedPlume/cases/plate-unigas/hpc_env.sh` (Spack, OpenMPI).
    SPARTA has not been built there yet.
- **Where runs happen (owner, 2026-12-09):** smoke tests on the laptop, full cases on
  the HPC (§7.9).
- **uniGasFoam results** live on the cluster; `rarefiedPlume/cases/syncResults.sh`
  brings them to the laptop.
- **Post-processing:** SPARTA's own `tools/pizza` (Python 3: `dump`, `sdata`, `olog`,
  `cfg`, `gnu`) and `tools/paraview`. The standalone `pizza-9Oct15` download is
  Python 2 and is not used. ParaView 6.1 is installed on Windows; WSL has `pvpython`
  and VTK 9.2, which `tools/paraview/grid2paraview.py` needs.

## 4. Approaches

- **A. A ladder of hand-written SPARTA inputs; a case generator only at the end
  (chosen by the owner).** Each tutorial adds one SPARTA concept and ends with a check
  against a known answer. The owner learns SPARTA's input language, which is what
  future work uses. Cost: physics values are typed by hand until tutorial 11, so a
  test holds them to the study's values (§7.2).
- **B. Generator first.** A Python package writes every input from `study.yaml` from
  day one. Consistent, but SPARTA stays behind Python, against the learning goal.
  Rejected.
- **C. Python drives SPARTA as a library** (`python/sparta.py`). Suits run → adapt →
  run loops, but needs a shared-library build, hides the input grammar, and differs
  from how cluster jobs run. Rejected as the approach; may be used in one place
  (tutorial 07's adapt loop) if the builder finds it clearer.

## 5. Decisions made by the owner

1. SPARTA is an independent check of resolution; it replaces USP–DSMC in the
   comparisons if it earns higher confidence.
2. Learning SPARTA's fundamentals is a goal in itself.
3. AMR at both the exit region and the plate region, driven by a Knudsen-number
   criterion.
4. Kn_GLL is dropped as the refinement driver, for now (2026-12-09).
5. Compare both the expansion behaviour and the impingement distributions and
   quantities.
6. Approach A.
7. A dedicated repository.

## 6. Calls made by me (the owner can overturn any)

- Repository name `spartaPlume`, at `MS_Thesis/spartaPlume`; local git; a remote is
  the owner's choice later.
- `plumetools` is a **read-only dependency**: the repository imports it from
  `../rarefiedPlume`, records the commit it was tested against, and never edits it.
- The physics values are read from `rarefiedPlume/cases/plate-unigas-2` at test time
  (§7.2); nothing is copied by hand without a test holding it.
- Refinement constants: λ/3, r/20, the 10 mm floor on the geometric term only (§7.4).
  They are the starting values; the convergence study tests them.
- Pilot cases and convergence set: Kn_e = 100, 0.1 and 0.01 at z/D = 25, each with
  its free twin (§7.7).
- Optional post-run Kn_GLL map, using uniGasFoam's definition and its 0.05 cutoff, to
  compare SPARTA and USP–DSMC region by region (where uniGasFoam ran USP vs DSMC).
- Tutorials are Markdown in the repository; no documentation site.
- Plate-face triangles of 0.08 m, uniGasFoam's plate face size (refinement level 3),
  so the plate maps compare face for face.
- SPARTA is built, and runs write their output, in WSL's own filesystem (e.g.
  `~/spartaPlume-runs`). Building and running on `/mnt/c` is slow. The repository
  itself stays on `C:`.
- The comparison code is tested on synthetic data in `plumetools`' formats until the
  uniGasFoam results are synced.

## 7. Design

### 7.1 Repository layout

```
spartaPlume/
  README.md                 what this is, how to build, the tutorial index
  pyproject.toml            package `spartaplume`, pytest; depends on plumetools (path)
  sparta/build.sh           builds the pinned SPARTA (MPI, BIGBIG) into sparta/build/ (git-ignored)
  sparta/VERSION            24Sep2025, and any local patch (§7.5)
  data/                     ar.species, ar.vss (Cai's VHS argon)
  tutorials/NN-name/        README.md (the lesson), in.<name>, run.sh, check.py
  spartaplume/              params.py, surfaces.py, readers.py, convert.py, compare.py, generate.py
  cases/                    the generated study (tutorial 11)
  tests/                    unit tests; integration tests marked needs_sparta
  docs/superpowers/         specs/ and plans/
```

`check.py` exits non-zero when a tutorial's answer is wrong, and prints what it
compared. `run.sh` runs the tutorial on WSL (`mpirun -np N`).

### 7.2 The physics to match

The source of truth is `rarefiedPlume/cases/plate-unigas-2/baseCase/case.yaml` and
`study.yaml`. `spartaplume.params` reads them and builds the exit state with
`plumetools.nozzleplume` (`ExitState`, `gas.number_density_from_mean_free_path`). A
test asserts every hand-typed value in a tutorial input equals the computed one.

| | value |
|---|---|
| Gas | argon, VHS: m = 6.63e-26 kg, d = 4.17e-10 m, ω = 0.74, T_ref = 273 K, α = 1, no internal energy |
| Exit | disk D = 0.2 m at x = 0, plume along +x; T0 = 300 K; S0 = 2 → U0 = 706.95 m/s |
| Kn_e → n0 (λ0 = Kn_e·D, VHS convention) | 100 → 6.6201e16; 10 → 6.6201e17; 1 → 6.6201e18; 0.1 → 6.6201e19; 0.01 → 6.6201e20 m⁻³ |
| Plate | 34.14 (y) × 11.88 (z) × 0.25 (x) m, centred on the axis, upstream face at x = H = (z/D)·D; fully diffuse at 300 K |
| Stand-offs | z/D = 25, 50, 100, 200, 400 (H = 5, 10, 20, 40, 80 m) |
| Domain (quarter) | x ∈ [0, H + 0.25 + 1.75]; y, z ∈ [0, s], s = max(x_max, 19.07) (`domain_aspect: cube`): s = 19.07 m for z/D ≤ 50, then 22, 42, 82 m |
| Symmetry | specular planes y = 0 and z = 0; totals reported for the whole plate (×4) |
| Free twins | one per Kn_e: the z/D = 25 domain with no plate, and a virtual plane at x = H |
| Cases | 5 Kn_e × 5 stand-offs + 5 free twins = 30 |

### 7.3 How each element maps to SPARTA

| Element | SPARTA |
|---|---|
| Units | `units si` (the default) |
| Domain, symmetry | `create_box 0 Lx 0 s 0 s`; `boundary o ro ro`: x outflow both ends, y and z specular at 0 and outflow at s |
| Exit disk | `region exit cylinder x 0 0 0.1 INF INF`; `fix emit/face <mix> xlo region exit`; the mixture carries n0, U0 = (706.95, 0, 0), T0. The emitted flux is the drifting Maxwellian's inward flux, as at uniGasFoam's nozzle patch. Gas returning to x = 0 leaves through the outflow face, as at the deleting patches. |
| Gas | `species ar.species Ar`; `collide vss <mix> ar.vss`, with the values of §7.2 |
| Plate | a triangulated box file written by `spartaplume.surfaces`, read with `read_surf ... clip` (clipped at y = 0, z = 0); `surf_collide diffuse 300.0 1.0`. The upstream face's triangles are laid out to match the spanwise bands (40 in y, 20 in z) and the plate-map resolution. |
| Plate loads | `compute surf` on the plate: `press px py pz shx shy shz ke nflux_incident mflux_incident`, plus `tx ty tz` about the plate centreline for the half-span moments; time-averaged by `fix ave/surf`, written by `dump surf`. SPARTA weights these by particle weight, so cell weighting (§7.5) stays consistent. |
| Hemispheres (r = 1, 2, 4 m = 5, 10, 20 Dₑ) | transparent quarter hemispheres (`read_surf ... transparent`, `surf_collide transparent`). Transparent elements count crossings one way only, so each sphere is two files with opposite normals: outward and inward flux. |
| Virtual plate (free twins) | a transparent rectangle at x = H, forward facing (and a reversed copy for the net flow) |
| Volume fields | `compute grid` (nrho, massrho, u, v, w), `compute thermal/grid` (temp), `compute lambda/grid` (lambda, tau, knall); `fix ave/grid`; `dump grid` with cell centres and sizes |
| Time step | `compute dt/grid` + `fix dt/reset` (one global step, reset from the cells' collision times and transit times) |
| Load balance | `balance_grid rcb part` after each adaptation; `fix balance` during runs |
| Restarts | `write_restart` / `read_restart` |

### 7.4 Resolution: the refinement rules

Target cell size at a point:

    Δx_target = min( λ_local / 3 ,  max( r / 20 , 10 mm ) ),   capped at the background cell

- **λ_local / 3**, the DSMC collision criterion: refine where `knall` (λ / cell size,
  from time-averaged density and temperature) < 3; coarsen where every child has
  `knall` > 6. The factor of 2 between the thresholds means a merged cell still
  satisfies the rule.
- **r / 20**, the gradient term. This is the existing study's rule; for a source-like
  expansion n ∝ 1/r², so L = r/2 and r/20 = L/10. It is computed natively:
  `compute property/grid` (cell centre and edges) feeding a grid-style variable, with
  `fix ave/grid` so that `adapt_grid value` can read it. Its **10 mm floor applies to
  this term only, never to the λ term.** Where λ is short, DSMC still gets cells
  below λ/3.
- **Plate:** `surf` refinement of cells cut by the plate's upstream face (`dir 1 0 0`),
  down to the plate-face size (0.08 m, §6). The reflected layer in front of it is covered by
  the λ rule, since reflected gas raises the density there.
- **Time step:** below 0.2 τ_local everywhere, and short enough that a particle at the
  local speed does not cross more than about one cell per step. SPARTA's step is
  global, so the finest cells set it for the whole domain.
- **Particles per cell:** at least 10 in every collisional cell (local Kn < ~1) in the
  sampling window; checked, not assumed.
- **Procedure:** start on a coarse grid; repeat run → average → `adapt_grid` →
  `balance_grid` until fewer than a set fraction of cells change. Then `fix adapt`
  stays on through startup, and is switched off before sampling so the grid is fixed
  while averaging.

The rules and their constants are starting values. The convergence study (§7.7)
decides whether they are enough. If a compared quantity still moves after both rules
are met, that is the evidence for a gradient-based rule, and a Kn_GLL compute in C++
becomes the next step.

### 7.5 Particle weighting, and the Kn_e = 0.01 problem

SPARTA refines without adding particles: eight children share a parent's particles.

- **Kn_e ≥ 1:** λ0/3 ≥ 67 mm, so the 10 mm geometric floor sets the exit cells. One
  uniform weight (`global fnum`) works, giving particle counts of the same order as
  the uniGasFoam cases.
- **Kn_e = 0.1:** λ0/3 = 6.7 mm. A uniform weight giving 10 particles per exit cell
  is about the same as uniGasFoam's weight, so the counts match too (~1.5–2 million
  in the z/D = 25 quarter, before reflected gas).
- **Kn_e = 0.01:** λ0/3 = 0.67 mm. A uniform weight giving 10 particles per exit cell
  is about 850× lighter than uniGasFoam's: **~1.3 billion particles** in the z/D = 25
  quarter, at a step near 0.6 µs, so ~10⁵ steps over the run window. SPARTA's built-in
  alternative, `global weight cell volume`, keeps the count low, but it makes particles
  per cell proportional to n. Beyond a few Dₑ, where the plume widens and still
  collides, that leaves under 2 particles per cell and the collisions are undersampled.
  That is exactly where the check matters.

**Open (owner, §10 Q1): how Kn_e = 0.01 is weighted.** Candidates:

1. **Uniform weight, brute force.** No code change. Worked out on 2026-12-09 from
   Cai's density integrated over the domain:
   - 1.31e9 particles for the incoming plume, about 2.6e9 with plate-reflected gas;
   - 1.4e5 steps of 0.63 µs;
   - 1.9–3.7e14 particle-steps and 190–380 GB.

   That is 25–50 times the particle-steps of option 2 (about 2.5e6 cells × 10–20
   particles). Memory fits one 1.5 TB node. On 2 nodes (384 cores) it is about
   1–2 days at 5e6 particle-steps per core-second, 6–11 days at 1e6, and 1–2 months
   at uniGasFoam's laptop speed (1.8e5). SPARTA's own speed is measured in tutorial
   08. Option 1 does not scale with stand-off: at z/D = 400 the domain holds about 16
   times the gas and the run needs about 12 times the steps, so about 200 times the
   z/D = 25 work.
2. **A density-aware weight mode added to SPARTA.** About 50 lines in
   `Grid::weight_one` (`src/grid.cpp`): weight = cell volume × a reference density,
   e.g. Cai's collisionless n(x) tabulated by `plumetools`. This gives roughly constant
   particles per cell everywhere. SPARTA's collisions, emission and surface tallies
   already divide by the cell weight (`collide.cpp`, `fix_emit_face.cpp`,
   `compute_surf.cpp`). In this flow, particles move mostly into heavier cells, so the
   scheme mostly deletes rather than clones. Cost: a local SPARTA patch (`sparta/`),
   which is also the first lesson in extending SPARTA.
3. **Two stages:** a resolved inner domain feeding an outer one through
   `fix emit/face/file`. Each stage has its own weight and step, but the interface
   imposes a Maxwellian, which weakens the independence of the check.
4. **Best affordable resolution**, reporting the convergence trend instead of claiming
   resolution.

**My recommendation (updated after the cluster facts): 1 and 2 together.**
- Option 1 runs **once**, at Kn_e = 0.01, z/D = 25, as a brute-force reference that
  needs no new code.
- Option 2 runs every Kn_e = 0.01 case, and is validated against that reference
  (same case, same quantities, §7.7).

Option 2 is new code, and agreement with a run that uses no new code is the
strongest evidence that it is right. That agreement also becomes part of the proof
of resolution. The choice is confirmed at tutorial 09, with SPARTA's speed measured
in tutorial 08. If SPARTA turns out slow (well under 1e6 particle-steps per
core-second), the reference shrinks to the free twin, which has no reflected gas.
Tutorials 00–08 do not depend on the choice.

### 7.6 Sampling, outputs and comparisons

**Expansion** (free twins, and plate cases where meaningful):
- n, U_r, T, Ma on the 1, 2 and 4 m spheres against θ (y and z planes);
- ray profiles at θ = 5, 10, 20, 40, 60, 80°;
- dṁ/dΩ outward and inward per θ bin (90 bins, 0–90°) from the transparent
  hemispheres;
- θ50 and θ90.

**Impingement** (plate cases):
- p, τ_y, τ_z, |τ| and q maps on the upstream face, and profiles along both
  centrelines;
- totals: F_x, ∫|τ| dA, Q, and half-span F and M;
- the incident mass rate and capture fraction;
- the heat budget: ṁ_inc, Q, e = Q/ṁ_inc;
- the cumulative spanwise normal-force fraction in y and z.

**Formats.** `spartaplume.convert` writes each case's results in the CSV/JSON
schemas `plumetools.plateugf` already writes: `angular.csv`, `capture.csv`,
`heat_budget.csv`, `spanwise.csv`, `sphere_profiles.csv`, `ray_profiles.csv` and
`summary.json`, plus the plate-load tables of `plateugf.post`. The builder reads
those writers for the exact columns. The family figures, which read only those CSVs,
then work on SPARTA output.

**Three-way comparison.** `spartaplume.compare` puts SPARTA, USP–DSMC and Cai side by
side, per case, for every quantity above. It uses `plumetools.cai2012.analytical`,
`plumetools.plateugf.caiplate` and the synced uniGasFoam results. Differences are
reported, never thresholded. Optionally, a post-run Kn_GLL map splits the comparison
into the regions where uniGasFoam ran USP and where it ran DSMC.

### 7.7 Proof of resolution

On the pilot set (Kn_e = 100, 0.1 and 0.01 at z/D = 25, each with its free twin),
each numerical parameter is varied in turn, the others held:

- the refinement rule: λ/3 → λ/4.5; r/20 → r/30;
- the time-step fraction: halved;
- the particle weight: halved.

For every compared quantity, the change from each refinement is reported with its
sampling uncertainty (batch means over the sampling window). A change within its
uncertainty is consistent with resolution; a larger one shows where resolution falls
short. The owner makes the call; the report applies no pass threshold of its own.
Kn_e = 100 is nearly collisionless, so there it tests sampling and weight only;
Kn_e = 0.1 and 0.01 test the collision rules. At Kn_e = 0.01, the option-2 run is
also compared with the option-1 reference (§7.5). Every run of this study is an HPC
run.

### 7.8 The tutorial ladder

| # | Concept taught | What it builds | Check (known answer) | Runs on |
|---|---|---|---|---|
| 00 | Building SPARTA; running; reading a log | `sparta/build.sh`; one shipped example run | the example's log matches the shipped `log.*` statistics | laptop |
| 01 | Input script anatomy; box, grid, species, mixture, particles; `stats` | a box of argon at rest | n and T from `compute` vs the input; Maxwellian speed distribution | laptop |
| 02 | Collisions (VSS/VHS); `compute lambda/grid` | collisional argon box | collision rate and λ vs VHS theory and `plumetools` λ | laptop |
| 03 | Emission, boundaries, symmetry | the collisionless plume (Kn_e = 100) in the quarter domain, static grid | n/n0 on and off axis vs `cai2012.analytical`; mass flow in = out | laptop |
| 04 | Sampling and output: `fix ave/grid`, dumps, Pizza tools, ParaView; restarts | 03 with averaged fields and a restart | averaged fields equal the single-run fields after restart; Cai again | laptop |
| 05 | Surfaces: `read_surf`, clip, `surf_collide`, `compute surf`, `fix ave/surf` | the Kn_e = 100, z/D = 25 plate case, coarse | plate p, τ, q maps and totals vs `caiplate` (collisionless) | laptop |
| 06 | Transparent surfaces | hemispheres and the virtual plate | free twin's dṁ/dΩ and capture vs Cai; injected − inward = net outward | laptop |
| 07 | AMR: `adapt_grid`, `fix adapt`, the λ / r/20 / surf rules; balancing; variable step; weighting | 05 and 06 on an adapted grid at Kn_e = 1, coarse | cells meet §7.4 everywhere; results unchanged from 05/06 at Kn_e = 100 | laptop |
| 08 | Scaling up: MPI, cluster build, job scripts, restarts across jobs | the pilot Kn_e = 100 and 0.1 pairs at full resolution | cost per particle-step measured; stationarity of loads | laptop smoke → **HPC** |
| 09 | The dense case; patching SPARTA (option 2) | Kn_e = 0.01 pair: option-1 reference + option-2 runs | weighting conserves mass and energy (smoke); §7.4 met near the exit; particles per cell; option 2 vs option 1 | laptop smoke → **HPC** |
| 10 | Comparison and convergence | `convert`, `compare`, the §7.7 study | the converter reproduces `plumetools` totals on a synthetic case; the convergence report | laptop (code) + **HPC** (runs) |
| 11 | Generating the study | `generate.py`: 30 cases, job scripts, manifest | generated inputs equal the hand-written pilot inputs for those cases | laptop (generate) + **HPC** (30 runs) |

Each tutorial's README states what is and is not established by its check.

### 7.9 Running

- **Laptop (WSL) for learning and smoke tests; HPC for every full case** (owner).
  Tutorials 00–07 are laptop-sized by design: coarse grids and heavy weights, minutes
  each. Their numbers prove the workflow, not results.
- **Every HPC job is preceded by a laptop smoke run of the same input**, coarsened
  (background cell, maximum level, weight, run length). It must pass before
  submission: it builds the grid, runs, adapts, writes every output the
  post-processing reads, and restarts.
- HPC jobs: per-case job scripts in the style of `plate-unigas-2`, mesh-free
  (adaptation happens inside the run). Each job uses at most 2 nodes (384 ranks) and
  120 h; longer runs resubmit from the newest restart file.
- The convergence study (§7.7), the option-1 reference (§7.5) and the 30 study cases
  are HPC runs only.
- Run window: `plate-unigas-2`'s transit rule (one transit = x_max / U0; startup 6,
  sampling 3). A stationarity check on the per-step load history decides whether the
  window was enough, and the report says so.

## 8. Risks

- **R1. Kn_e = 0.01 cost** (§7.5): the brute-force reference takes days to weeks
  on 2 nodes, depending on SPARTA's speed; every other Kn_e = 0.01 case depends on
  the option-2 patch.
- **R2. The global time step:** the finest exit cells set Δt for the whole domain;
  large-z/D cases pay for it in steps.
- **R3. AMR on noisy averages:** λ from sparse cells is noisy. Adapting on short
  averages can refine on noise; the run → average → adapt loop needs enough samples
  per pass.
- **R4. Clipped plate and transparent hemispheres** touching the symmetry planes:
  surface checks and corner cases need confirming in tutorials 05 and 06.
- **R5. Throughput unknown** until tutorial 08 measures it; the cluster build of
  SPARTA is new.
- **R6. Comparability of sampled fields:** SPARTA cells and uniGasFoam cells differ,
  so sphere and ray samples interpolate differently. The comparison states the
  sampling method of each.

## 9. Left to the builder

- The surface triangulations (plate, hemispheres, virtual plate) and their file
  writer.
- Coarse-grid sizes, adaptation cadence and the stopping fraction of the adapt loop.
- Whether tutorial 07's loop is an input-script loop or Python via `sparta.py`.
- The exact column mapping onto `plumetools`' CSV schemas.
- Test layout, cluster job-script details, and the SPARTA build flags beyond MPI and
  BIGBIG.

## 10. Resolved with the owner

- **Q1. How Kn_e = 0.01 is weighted (§7.5).** Decided 2026-12-09: options 1 and 2
  together.
  - One brute-force reference run (option 1, z/D = 25).
  - A density-aware weight mode patched into SPARTA (option 2) for every Kn_e = 0.01
    case, validated against the reference.
  - Confirmed at tutorial 09, with the speed measured in 08.
