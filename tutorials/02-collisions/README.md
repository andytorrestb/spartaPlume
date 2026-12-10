# Tutorial 02: collisions

**Concept:** how SPARTA collides particles, and the two DSMC accuracy rules (cell size
and time step). The box of tutorial 01, now at the **Kn = 0.01 exit state** (the
densest gas in the study, mean free path λ₀ = 2.0 mm) and colliding. The gas is in
equilibrium, so kinetic theory gives the collision rate exactly, and the check
compares SPARTA with it.

```bash
source sparta/env.sh
bash tutorials/02-collisions/run.sh && python tutorials/02-collisions/check.py
```

## What changed from tutorial 01

| Line | What it does |
|---|---|
| `create_box 0 0.01 …`, `create_grid 15 15 15` | A 1 cm cube in 0.667 mm cells: λ₀/3 (below). |
| `variable Kn equal 0.01`, `n0 6.62008e20` | The Kn = 0.01 exit state, guarded against plate-unigas-2. |
| `Np_target 67500` | `fnum` for 20 particles per cell. |
| `collide vss gas ar.vss` | Turns collisions on, with the VSS model and the parameters in `ar.vss`. |
| `compute T thermal/grid all gas temp` | Per-cell temperature, measured about the cell's own mean velocity. |
| `fix avg ave/grid all 1 2000 2000 c_n[1] c_T[1]` | Time-averages each cell's density and temperature over all 2000 steps. |
| `compute lam lambda/grid f_avg[1] f_avg[2] lambda tau` | λ and τ in each cell, from the averaged density and temperature. |
| `stats 1`, `stats_style step np ncoll c_temp` | A log row every step, with `Ncoll`, the collisions in that step. |
| `timestep 1.0e-6` | About 0.2 τ₀ (below). |

`compute grid` always produces a per-cell **array**, even for one value, so it is
referenced as `c_n[1]`, never `c_n`.

## What a collision step does (NTC)

Each step SPARTA first moves every particle, then, cell by cell, collides particles
that share a cell, using Bird's **no-time-counter (NTC)** scheme:

1. **How many pairs to try.** With N particles in a cell of volume V_c, it tries about
   ½·N·(N−1)·`fnum`·(σg)_max·Δt / V_c random pairs, where (σg)_max is an upper bound on
   cross-section × relative speed in that cell.
2. **Accept or reject.** Each pair collides with probability σg / (σg)_max. Fast pairs
   collide more often, as they do in a real gas.
3. **Scatter.** An accepted pair gets new velocities. Momentum and energy are conserved
   exactly, and the direction is random (isotropic for VHS).

Partners are picked from the same cell regardless of where they sit inside it.
Collisions are therefore smeared over a cell, and the cell must be small compared with
the distance a molecule travels between collisions. Moving and colliding are done one
after the other, so the step must be short compared with the time between collisions.
Those are the two rules below.

The bound (σg)_max starts from an estimate and rises whenever a pair beats it. On step
1 the estimate is low, so fewer pairs are tried: `Ncoll` in the log reads about 5,000
at step 1 and about 6,700 thereafter.

## The VSS/VHS parameters in `ar.vss`

```
Ar 4.17e-10 0.74 273.0 1.0
   diam     omega tref  alpha
```

- **diam = 4.17×10⁻¹⁰ m at tref = 273 K.** The molecule's effective size at the
  reference temperature.
- **omega = 0.74.** How the cross-section shrinks with collision energy: σ ∝ g^−2(ω−½).
  Faster pairs look smaller to each other. Hard spheres are ω = ½; ω = 0.74 makes the
  viscosity go as T^0.74, as real argon's does.
- **alpha = 1.** How collisions scatter. VSS (variable *soft* sphere) bends the
  scattering angle by α. α = 1 means isotropic scattering, which **is** the VHS
  (variable *hard* sphere) model. plate-unigas-2 uses VHS, so α = 1.

## Mean free path, collision time, and the equilibrium collision rate

For a VHS gas at number density n and temperature T:

- **collision frequency** of one molecule: ν = 4 d² n √(π k T_ref / m) · (T/T_ref)^(1−ω);
- **collision time** τ = 1/ν;
- **mean free path** λ = c̄ τ, with c̄ = √(8kT/(πm)) the mean thermal speed;
- **collisions per unit volume per second** R = n ν / 2 (each collision involves two
  molecules).

At the Kn = 0.01 exit (n = 6.62×10²⁰ m⁻³, 300 K): λ = 2.000 mm, τ = 5.01 µs, and
R = 6.60×10²⁵ m⁻³ s⁻¹. These are `plumetools`' formulas
(`Study.mean_free_path`, `Study.collision_time`) and SPARTA's (`compute lambda/grid`).
The check shows they agree to round-off.

## Why 0.667 mm cells and a 1 µs step: the DSMC accuracy rules

- **Cell size below λ/3.** Collision partners are chosen anywhere in the cell. In cells
  larger than λ, molecules collide with partners further away than any real molecule
  would reach before colliding. That smears gradients: shocks thicken, and wall heat
  flux and shear go wrong. λ/3 is the classic safe size, and the λ term of the study's
  refinement rule (spec §7.4).
- **Time step below about 0.2 τ.** In one step a molecule should have only a small
  chance (here 20 %) of colliding, so that moving-then-colliding approximates doing
  both at once.

## `knall`: the cell Knudsen number (a preview of tutorial 07)

`compute lambda/grid … knall` gives λ divided by the cell size, cell by cell. The rule
above says `knall` ≥ 3 everywhere. Tutorial 07 hands `knall` to `adapt_grid`, which
splits every cell where it falls below 3, so the grid resolves λ wherever the plume is
dense.

## What the check tests

The gas keeps the temperature it was created with (energy is conserved), which differs
from 300 K by sampling noise: 300.51 K here. Theory is therefore evaluated at **the gas's
actual density and temperature**. The nominal values at (n₀, 300 K) are printed as
notes.

1. **Collision rate.** Ncoll·`fnum`/(V·Δt), averaged over the 2000 steps, against
   n/(2τ). The error bar is the batch-means standard error over 20 batches, because
   successive steps are correlated (see `spartaplume/stats.py`).
2. **Temperature.** Right on creation (within the creation noise), and no drift between
   the first and second halves: collisions neither heat nor cool the gas.
3. **λ and τ formulas.** In every cell, SPARTA's values equal plumetools' at the same
   averaged n and T, to 1e-6. (They agree to 1e-15: it is the same formula.)
4. **Cell-mean λ** against λ of the gas, within 4 standard errors of the cell-to-cell
   scatter.

## The figure

```bash
python tutorials/02-collisions/plot.py      # writes $RUNS_DIR/02-collisions/figures/collisions.png
```

(a) The collisions per step, divided by the VHS rate n/(2τ) at the gas's actual n and
T: each step scatters by about 1 %, and the 100-step means sit on 1. Step 1 is off the
bottom of the scale, because NTC starts from an estimate of each cell's largest
collision rate (`vremax`) and only corrects it once collisions have happened.
(b) Each cell's mean free path divided by theory: centred on 1, with a spread of
about 1 % that comes from each cell's sampled density.

## Try this

Make the cells much too big: `create_grid 3 3 3` (3.3 mm cells, about 1.7 λ) and rerun
the check. The collision rate is **still right**. In a uniform gas at rest, it does not
matter that partners are picked far apart, because every place looks the same. That
is the lesson: a cell-size error is invisible in equilibrium and shows up only where the
flow has **gradients**, as in the expanding plume and the layer in front of the plate.
That is why tutorial 07 resolves λ cell by cell instead of trusting one global number.
Restore `15 15 15` afterwards.

## What this tutorial establishes

- **Established:** SPARTA's collision rate, λ and τ match VHS theory, and `plumetools`,
  at the Kn = 0.01 exit state. Collisions conserve energy.
- **Not established:** anything with flow, gradients or boundaries that let gas in or
  out. That starts in tutorial 03.
