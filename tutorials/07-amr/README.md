# Tutorial 07: adaptive mesh refinement

**Concept:** SPARTA's hierarchical grid, adapted to the study's resolution rule. One
input (`in.adapt`) grows the grid around the Kn = 1 plate case, with collisions, and
writes it to a file. Tutorials 05 and 06 are then rerun on that grid, changing nothing
else, and must give the same answers.

```bash
source sparta/env.sh
bash tutorials/05-plate/run.sh && bash tutorials/06-transparent/run.sh   # if not run yet
bash tutorials/07-amr/run.sh && python tutorials/07-amr/check.py          # about 6 minutes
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
- **r/20** resolves the expansion. Near the exit the gas spreads like a point source,
  n ∝ 1/r², so it changes over a length L = r/2; r/20 is L/10. The 10 mm floor stops
  it shrinking to nothing at the exit, but it applies to this term only: where λ is
  short, the λ term still wins.
- **0.08 m on the plate's face** is uniGasFoam's plate-face cell size, so the two codes
  see the reflected layer at the same resolution.

`spartaplume/amr.py` computes the same rule in Python, independently of SPARTA, and the
check compares the two cell by cell.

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
- **`fix rule ave/grid all 100 1 100 v_ratio`** stores the ratio. `adapt_grid` reads a
  compute or a fix, not a variable.

## `adapt_grid`

```
adapt_grid  all refine coarsen value f_rule 1.0 0.5 thresh more less combine max maxlevel ${maxlevel}
```

- **Styles.** `adapt_grid` can refine by particle count (`particle`), around a surface
  (`surf`), by any per-cell value (`value`), or at random (`random`). This input uses
  `value`.
- **`refine ... 1.0 ... thresh more`**: a cell whose ratio is more than 1 is split.
- **`coarsen ... 0.5 ... thresh less combine max`**: a parent is merged if the largest
  of its eight children's ratios is less than 0.5. The merged cell is twice the size,
  so its ratio is about twice that, under 1, and the next pass does not split it
  again.
- **`maxlevel 5`** stops refinement at level 5.

### Why the plate face is in the ratio

`adapt_grid all refine surf plate 0.08 dir 1 0 0` would refine the cells cut by the
plate's upstream face down to 0.08 m on its own. But the next coarsening pass would
undo it: by r/20 alone, a cell 5 m from the exit may be 0.25 m, so the 0.058 m face
cells have ratios near 0.23, and their parents would be merged. With the face in the
target, refining and coarsening follow one rule and agree.

## The loop

```
fix                dtr dt/reset 100 c_step 0.0 1
variable           pass loop 10
label              adapt_loop
variable           before equal $(ngrid)
run                100
adapt_grid         all refine coarsen value f_rule ...
balance_grid       rcb part
variable           after equal $(ngrid)
variable           change equal abs(v_after-v_before)/v_before
if                 "${change} < 0.01" then "jump SELF adapt_done"
next               pass
jump               SELF adapt_loop
label              adapt_done
```

- **SPARTA's input language has loops**: `label` marks a line, `jump SELF` goes back
  to it, `next pass` steps the loop variable, and the loop ends after 10 passes.
- **`$(ngrid)` is evaluated on the spot**: `ngrid` is the stats keyword for the number
  of cells. `before` keeps the count before the pass.
- **Each pass runs 100 steps**, one window of `fix avg` and `fix rule`, so `adapt_grid`
  sees fresh averages. It stops when a pass changes fewer than 1 % of the cells.
- **`balance_grid rcb part`** shares the cells between processors so that each has
  about the same number of particles.

## The time step

```
compute            step dt/grid all 1.0 0.2 c_lam[2] f_avg[6] f_avg[3] f_avg[4] f_avg[5]
fix                dtr dt/reset 100 c_step 0.0 1
```

- **`compute dt/grid`** gives each cell its own limit: 0.2 of its collision time τ, or
  the time to cross the cell (fraction 1.0). The crossing speed, in each direction, is
  the larger of the gas's r.m.s. velocity component and its most probable thermal
  speed.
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
| `ngrid` during sampling | its first value | exact |

Part B, on `plate/` and `free/`:

- **every row of tutorials 05 and 06**, labelled `AMR`;
- **seven totals against the static grid**: F_x, ṁ_inc and Q from the plate, the
  outward rate through each sphere and the capture fraction from the free twin. Each
  row takes (07 − static) as the value, 0 as the reference, and the two standard errors
  combined, √(SE₁² + SE₂²), as its SE. The runs have different seeds, so their noise is
  independent.

The last run, for scale (5.5 minutes of SPARTA on 4 ranks: 1.5 adapting the grid, 1.8
the plate, 1.9 the free twin):

- **the loop**: 25,215 → 54,090 → 96,930 → 179,810 → 209,182 → 209,182 cells; it
  stops after pass 5, which changes nothing;
- **the rule**: SPARTA's ratio and `amr`'s agree to 4e-13. No cell below level 5 is
  larger than its target. 4196 level-5 cells are, all within 0.58 m of the exit: that
  is the laptop cap, with the largest ratio 2.91 (0.029 m where the rule asks for
  0.01 m). The λ term sets the target nowhere;
- **cells by level**: 21,090, 26,880, 29,674, 90,524 and 33,568 with flow volume. About
  two-thirds of level 4 is the two layers of 0.058 m cells at the plate's face;
- **the step**: 3.14e-5 s. dt/τ is at most 0.062, and dt/transit at most 0.96: the
  transit limit sets the step;
- **the plate on the adapted grid**: rms z 0.99 (p), 1.07 (τ_y), 0.92 (τ_z), 0.92 (q);
  F_x = 1.0744e-4 N against Cai's 1.0742e-4 N;
- **the free twin on it**: dṁ/dΩ rms z 1.02, 0.96 and 1.16; capture 98.97 % against
  Cai's 98.98 %;
- **adapted − static**: all seven totals within 4.74 SE of 0.

The free twin samples faster on the adapted grid than on tutorial 06's (84 s against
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
  - The static grid's bars are about twice as wide, and the reason is the exit, not
    the plume. On the static grid the exit disk lies inside one 0.47 m face cell:
    `emit/face` draws molecules over the whole face and keeps those inside the
    cylinder, so the number kept each step is random (standard deviation about 35,
    near Poisson's 40). On the adapted grid the exit cells, 29 mm, lie almost wholly
    inside the disk, and the count barely varies (about 12). Both rates are
    unbiased.

## Try this

Set `lam_n` to 0.0 in `in.adapt`, so that λ counts in every cell however few molecules
it saw, and rerun. The grid hardly changes: about 600 more cells out of 209,000. But
the check shows what went wrong:

- **the λ term now sets the target in about 1300 cells.** At Kn = 1, λ/3 is at least
  67 mm everywhere, so there should be none;
- **about 1850 cells count as collisional** (λ < r/2), and the emptiest of them averages
  0.0 particles a step;
- **"cells larger than their target, below maxlevel" FAILS, with 81.** A near-empty
  cell's λ jumps every window, as single molecules pass through, so no grid can meet
  it: whatever the last pass refined, the next window asks for something else.

Restore `lam_n 1.0`.

## What this tutorial establishes

- **Established:**
  - SPARTA adapts the grid to the study's rule, and the result agrees with an
    independent computation of the rule in every cell;
  - the step meets both limits: 0.2 of the collision time, and one cell per step;
  - tutorials 05 and 06 give the same answers on the adapted grid. With no collisions
    the grid cannot change the physics, so this checks the machinery (`read_grid`, the
    plate and the probes on a multi-level grid), not resolution.
- **Not established:**
  - that the rule's constants resolve a collisional plume: the convergence study
    (spec section 7.7) decides that;
  - the finest levels near the exit, which the laptop cap leaves out;
  - weighting for Kn = 0.01.
