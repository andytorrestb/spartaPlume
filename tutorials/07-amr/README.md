# Tutorial 07: adaptive mesh refinement

**Concept:** SPARTA's hierarchical grid, adapted to the study's resolution rule. One
input (`in.adapt`) grows the grid around the Kn = 1 plate case, with collisions, and
writes it to a file. Tutorials 05 and 06 are then rerun on that grid, changing nothing
else, and must give the same answers.

```bash
source sparta/env.sh
bash tutorials/05-plate/run.sh && bash tutorials/06-transparent/run.sh   # if not run yet
bash tutorials/07-amr/run.sh && python tutorials/07-amr/check.py          # about 5 minutes
python tutorials/07-amr/plot.py
```

`run.sh` makes three folders in `$RUNS_DIR/07-amr`:

| folder | input | case | what it does |
|---|---|---|---|
| `adapt/` | `in.adapt` | Kn1_zD25, with collisions | adapts the grid; writes `amr.grid` |
| `plate/` | `in.plate` | Kn100_zD25 | tutorial 05 on `amr.grid` |
| `free/` | `in.free` | Kn100_free | tutorial 06 on `amr.grid` |

## The rule

The study's spec (section 7.4) asks every cell to be no larger than

    target = min( λ/3,  max( r/20, 10 mm ),  0.08 m on the plate's upstream face )

- **λ/3** is the DSMC collision rule: a cell must be smaller than the distance a
  molecule travels between collisions, λ, or collisions pair molecules that are too
  far apart.
- **r/20** resolves the expansion. A few exit diameters out the gas spreads like a
  point source, n ∝ 1/r², so it changes over a length L = r/2; r/20 is L/10. Closer in
  the exit's own size matters and r/20 is only a guide. The 10 mm floor stops it
  shrinking to nothing at the exit, but it applies to this term only: where λ is
  short, the λ term still wins.
- **0.08 m on the plate's face** is uniGasFoam's plate-face cell size. It holds only
  the cells the face cuts through; the reflected gas in front of the face is left to
  the λ and r/20 terms, as everywhere else.

`spartaplume/amr.py` redoes the rule's arithmetic in Python, from the cell corners and
SPARTA's λ, and the check compares the two cell by cell. λ and τ themselves are
SPARTA's: the check does not recompute them.

## The hierarchical grid

- `create_grid 15 41 41` makes the **level-1** cells, 0.47 m across.
- **Refining a cell** splits it into 2 × 2 × 2 children (`adapt_grid`'s default
  `cells 2 2 2`). The children are **level 2**, and so on. The parent no longer holds
  particles: its children do. Each level halves the size: level 5 is 0.47/2⁴ =
  0.029 m.
- **Coarsening** merges a parent's eight children back into one cell. Only a parent
  whose children are all leaves can be coarsened.
- **A cell's ID says where it sits.** `dump grid ... idstr` writes it as a string:
  `33-4-6` is child 6 of child 4 of level-1 cell 33, a level-3 cell.
- **SPARTA 24Sep2025 writes every `idstr` as `0`** unless the dump is unbuffered:
  `Dump::convert_string`, used for buffered output, casts the packed ID to an int.
  `dump_modify cells buffer no` takes the other, correct path.

## The rule in SPARTA

```
compute            g grid all plume n nrho usq vsq wsq
compute            T thermal/grid all plume temp
fix                avg ave/grid all 1 100 100 c_g[*] c_T[*]
compute            lam lambda/grid f_avg[2] f_avg[6] lambda tau
```

- **`compute lambda/grid`** gives each cell's mean free path λ and collision time τ
  from its density and temperature. Here they are the 100-step averages of `fix avg`:
  one step's density in a cell is a handful of molecules.
- **The rule is written as grid-style variables**, one value per cell, from the cell's
  corners (`compute property/grid`) and λ. `ratio = size / target`.
  - **`min` and `max` are written with comparisons**: min(a, b) is
    `a*(a<=b)+b*(a>b)`. The usual `0.5*(a+b-abs(a-b))` returns 0 when a is 1e20,
    SPARTA's λ for an empty cell, because b is lost when it is added to 1e20.
  - **λ only counts where a cell averages at least one particle a step** (`lam_n`). A
    cell that saw a single molecule has a "temperature" of roundoff, about 1e-14 K.
    λ grows as T^0.24 for this argon model (ω = 0.74), so it collapses. "Try this"
    below turns the gate off.
  - **The gate must not hide a dense cell.** `compute lamref lambda/grid f_avg[2] NULL
    lambda` gives λ from the density alone, at the gas's reference temperature. The
    check uses it, where the gate sets λ aside, to decide whether a cell is
    collisional, and requires every collisional cell to average at least 10 particles
    a step.
- **`fix rule ave/grid all 100 1 100 v_ratio`** stores the ratio. Adaptation reads a
  compute or a fix, not a variable.

## `adapt_grid` and `fix adapt`

```
fix  adp adapt 100 all refine coarsen value f_rule 1.0 0.5 thresh more less combine max maxlevel ${maxlevel}
```

- **Two commands, the same arguments.** `adapt_grid all refine coarsen ...` adapts once,
  between runs. `fix ID adapt N all refine coarsen ...` adapts every N steps during a
  run, and counts what it did: `f_adp[1]` is the number of cells it refined,
  `f_adp[2]` the number of parents it coarsened. The loop below needs those counts, so
  this input uses the fix.
- **Styles.** Adaptation can refine by particle count (`particle`), around a surface
  (`surf`), by any per-cell value (`value`), or at random (`random`). This input uses
  `value`.
- **`refine ... 1.0 ... thresh more`**: a cell whose ratio is more than 1 is split.
- **`coarsen ... 0.5 ... thresh less combine max`**: a parent is merged if the largest
  of its eight children's ratios is less than 0.5. The merged cell is twice the size,
  so its ratio is about twice that, under 1, and the next pass does not split it
  again.
- **`maxlevel 5`** stops refinement at level 5.

### Why the plate face is in the ratio

`adapt_grid all refine surf plate 0.05 dir 1 0 0` would refine the cells cut by the
plate's upstream face on its own. Its size is a floor, not a target: a cell is split
unless its children would be smaller than that size. With `0.08` the 0.117 m level-3 cells
would stay, since their children are 0.058 m; reaching 0.058 m takes a value between
0.029 and 0.058, worked out from the level sizes. Worse, the next coarsening pass
would undo it: by r/20 alone, a cell 5 m from the exit may be 0.25 m, so the 0.058 m
face cells have ratios near 0.23, and their parents would be merged. With the face in
the target, refining and coarsening follow one rule and agree, and 0.08 m means
0.08 m.

## The loop

```
fix                dtr dt/reset 100 c_step 0.0 1
fix                adp adapt 100 all refine coarsen value f_rule ...
variable           settled equal 0
variable           pass loop 10
label              adapt_loop
variable           npass equal ${pass}
variable           before equal $(ngrid)
run                100
balance_grid       rcb part
variable           nref equal $(f_adp[1])
variable           ncoarse equal $(f_adp[2])
variable           change equal (v_nref+8*v_ncoarse)/v_before
if                 "${change} < 0.01" then "variable settled equal 1" "jump SELF adapt_done"
next               pass
jump               SELF adapt_loop
label              adapt_done
if                 "${settled} == 0" then "print 'WARNING: the grid did not settle in 10 passes'"
unfix              adp
unfix              dtr
```

- **SPARTA's input language has loops**: `label` marks a line, `jump SELF` goes back
  to it, and `next pass` steps the loop variable. After the 10th pass `next` deletes
  the variable and skips the `jump`, so the loop falls through to `adapt_done`; `npass`
  keeps the count for the message printed there.
- **`$(...)` is evaluated on the spot**: `$(ngrid)` is the number of cells now
  (`ngrid` is a stats keyword), `$(f_adp[1])` what `fix adp` did last.
- **Each pass runs 100 steps**, one window of `fix avg` and `fix rule`. On the last
  of them `fix adp` adapts the grid. SPARTA calls fixes in the order they were
  defined, and `fix adp` comes after `fix rule`, so it reads that step's ratios
  (SPARTA refuses a `fix adapt` defined before a `fix ave/grid`).
- **It stops when a pass changes fewer than 1 % of the cells.** A refined cell is one
  cell changed, a coarsened parent eight. The number of cells alone would not do:
  refining 100 cells adds 700, coarsening 100 parents removes 700, and `ngrid` stands
  still while the grid moves.
- **If it never settles**, the loop ends after 10 passes with a warning, and the run
  goes on with the grid it has.
- **`balance_grid rcb part`** shares the cells between processors so that each has
  about the same number of particles.

## The time step

```
compute            step dt/grid all 0.9 0.2 c_lam[2] f_avg[6] f_avg[3] f_avg[4] f_avg[5]
fix                dtr dt/reset 100 c_step 0.0 1
```

- **`compute dt/grid`** gives each cell its own limit: 0.2 of its collision time τ, or
  0.9 of the time to cross the cell. The crossing speed, in each direction, is the
  larger of the gas's r.m.s. velocity component and its most probable thermal speed.
  The check allows a whole crossing; the other 10 % is room for the averages to move
  between the window that set the step and the one the check reads.
- **`fix dt/reset`** sets SPARTA's one global step from those limits: with weight 0, the
  smallest. The finest cells set the step for the whole domain.
- **It must only change the step between runs.** `fix emit/face` works out how many
  molecules to insert each step when a run starts. If the step changes in the middle
  of a run, it keeps inserting at the old rate. Here the step changes at the last step
  of each 100-step pass, and `unfix dtr` comes before the long startup run.

## Startup and sampling

```
fix                ad adapt 500 all refine coarsen value f_rule 1.0 0.5 thresh more less combine max maxlevel ${maxlevel}
fix                bal balance 200 1.1 rcb part
run                1000
unfix              ad
unfix              bal
```

- **`fix adapt`** runs the same adaptation every 500 steps while the flow settles. A
  `fix ave/grid` cannot average over more steps than that, since the grid may change
  under it.
- **`fix balance`** rebalances every 200 steps if the most loaded processor has more
  than 1.1 times the average.
- **Sampling** runs 500 steps with both removed: the grid and the step stay fixed while
  the dump records what the check needs.

## `write_grid` and `read_grid`

`write_grid amr.grid` saves the hierarchy: the number of levels, how each level splits
its parents (15 × 41 × 41, then 2 × 2 × 2), and the ID of every cell. The IDs alone
rebuild every cell. `in.plate` and `in.free` load the file with `read_grid amr.grid` in
place of `create_grid`. They are otherwise tutorial 05's and 06's inputs, line for line, apart from the seed.
`tests/test_tutorial_inputs.py` holds them to that, so any difference in their results
is the grid's.

## Weighting: why every cell does not get the same particle count

- **Refinement adds no particles.** Eight children share their parent's molecules, so
  a level-5 cell holds 1/4096 of what a level-1 cell would at the same density.
- **One weight (`global fnum`) is enough here.** At Kn = 1, λ/3 is at least 67 mm, so
  the geometric rule sets every cell (the check finds none where λ binds). 100 times
  tutorial 05's `fnum` at 100 times its density gives the same number of molecules.
- **`global weight cell volume`** makes a molecule's weight proportional to its cell's
  volume: a molecule moving into a smaller cell is cloned, one moving into a larger
  cell may be deleted. Every cell then holds about the same count only where the
  density is the same: the count follows n. In a plume that widens while it still
  collides, that leaves too few molecules per cell exactly where collisions matter.
- **The study's Kn = 0.01 cases need a better answer** (spec section 7.5): a brute-force
  reference with one weight, and a density-aware weight added to SPARTA. Tutorial 09
  takes that up.

## The laptop cap

`maxlevel 5` stops at 0.029 m. The rule asks for 10 mm at the exit: r/20 is below
0.029 m out to r = 0.58 m. Those cells stay at level 5, larger than their target; the
check counts them and reports the largest ratio. A level-6 or level-7 grid is a run for
the cluster.

## The check

Part A, on the last grid snapshot of `adapt/` (cells with flow volume):

| row | reference | allowed |
|---|---|---|
| SPARTA's `f_rule` against `amr`'s size/target | — | max relative difference ≤ 1e-9 |
| cells larger than their target, below `maxlevel` | 0 | exact |
| largest cell on the plate's upstream face | 0.08 m | ≤ 0.08 m |
| dt/τ, every cell with particles | 0.2 | ≤ 0.2 |
| dt/transit, cells averaging ≥ 10 particles | 1 | ≤ 1: about one cell per step |
| collisional cells (λ < r/2) averaging < 10 particles a step | 0 | exact |
| `ngrid` during sampling | its first value | exact |

Part B, on `plate/` and `free/`:

- **every row of tutorials 05 and 06**, labelled `AMR`;
- **seven totals against the static grid**: F_x, ṁ_inc and Q from the plate, the
  outward rate through each sphere and the capture fraction from the free twin. Each
  row takes (07 − static) as the value, 0 as the reference, and the two standard errors
  combined, √(SE₁² + SE₂²), as its SE. The runs have different seeds, so their noise is
  independent.

The last run, for scale (4 minutes of SPARTA on 4 ranks: 1.5 adapting the grid, 1.3
the plate, 1.2 the free twin):

- **the loop**: 25,215 → 54,090 → 96,930 → 179,810 → 209,182 → 209,182 cells. Pass 4
  refines 4,196 cells, 2.3 % of the grid, so pass 5 runs; it changes nothing, and the
  loop stops;
- **the rule**: SPARTA's ratio and `amr`'s agree to 4e-13. No cell below level 5 is
  larger than its target. 4196 level-5 cells are, all within 0.58 m of the exit: that
  is the laptop cap, with the largest ratio 2.91 (0.029 m where the rule asks for
  0.01 m). The λ term sets the target nowhere, and no cell is collisional;
- **cells by level**: 21,090, 26,880, 29,674, 90,524 and 33,568 with flow volume. About
  two-thirds of level 4 is the two layers of 0.058 m cells at the plate's face;
- **the step**: 2.85e-5 s. dt/τ is at most 0.057, and dt/transit at most 0.87: the
  transit limit sets the step;
- **the plate on the adapted grid**: rms z 0.96 (p), 1.06 (τ_y), 1.06 (τ_z), 1.03 (q);
  F_x = 1.0741e-4 N against Cai's 1.0742e-4 N;
- **the free twin on it**: dṁ/dΩ rms z 1.09, 1.03 and 0.92; capture 98.97 % against
  Cai's 98.98 %;
- **adapted − static**: the largest of the seven differences is 1.6 SE (the outward
  rate through the 4 m sphere), against a limit of 4.74 SE.

The free twin samples faster on the adapted grid than on tutorial 06's (50 s against
115 s). The cells the spheres pass through are 0.029, 0.058 and 0.116 m at r = 1, 2
and 4 m (the largest level size under r/20), all smaller than 06's 0.156 m, so each
holds fewer probe triangles.

## The figures

- **`grid.png`.** (a) the cells of the z = 0 layer, coloured by size, with the plate's
  face, the exit and circles at r = 1, 2 and 4 m; (b) the same near the exit; (c) how
  many cells have each ratio of size to target, with the level-5 cells shown apart.
  - Most cells sit between 0.5 and 1: refining halves a cell, so it lands in that
    range.
  - The hump near 0.1 is about 30,000 level-4 cells beside the plate's face. Each is a
    sibling of a cell on the face: `combine max` keeps their parent split, because
    the face sibling needs it.
- **`amr_vs_static.png`.** SPARTA / Cai − 1 for each of the seven totals, on the static
  and the adapted grid, with 2-SE bars.
  - For the six rates the static grid's bars are 1.2 to 2.3 times as wide, and the
    reason is the exit, not the plume. On the static grid the exit disk lies inside
    one 0.47 m face cell: `emit/face` draws molecules over the whole face and keeps
    those inside the cylinder, so the number kept each step is random (standard
    deviation about 35, near Poisson's 40). On the adapted grid the exit cells, 29 mm,
    lie almost wholly inside the disk, and the count barely varies (about 12). Both
    rates are unbiased.
  - The capture fraction's bars are alike on both grids: it is one rate divided by
    another, so the noise in how many molecules enter cancels.

## Try this

Set `lam_n` to 0.0 in `in.adapt`, so that λ counts in every cell however few molecules
it saw, and rerun. The grid hardly changes: about 950 more cells out of 209,000. But
the check shows what went wrong:

- **the λ term now sets the target in about 1400 cells.** At Kn = 1, λ/3 is at least
  67 mm everywhere, so there should be none;
- **"collisional cells averaging < 10 particles a step" FAILS, with about 2100.** They
  count as collisional (λ < r/2) only because their λ collapsed, and the emptiest
  averages 0.0 particles a step;
- **"cells larger than their target, below maxlevel" FAILS, with 88.** A near-empty
  cell's λ jumps every window, as single molecules pass through, so no grid can meet
  it: whatever the last pass refined, the next window asks for something else.

Restore `lam_n 1.0`.

## What this tutorial establishes

- **Established:**
  - SPARTA adapts the grid to the study's rule, and the result agrees, in every cell,
    with the rule worked out again in Python from SPARTA's λ;
  - the step meets both limits: 0.2 of the collision time, and one cell per step;
  - tutorials 05 and 06 give the same answers on the adapted grid. With no collisions
    the grid cannot change the physics, so this checks the machinery (`read_grid`, the
    plate and the probes on a multi-level grid), not resolution.
- **Not established:**
  - that the rule's constants resolve a collisional plume: the convergence study
    (spec section 7.7) decides that;
  - the finest levels near the exit, which the laptop cap leaves out;
  - weighting for Kn = 0.01.
