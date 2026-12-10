# Tutorial 03: the collisionless plume

**Concept:** inflow, outflow and symmetry boundaries, and steady-state sampling. Cai's
argon plume at the **Kn = 100** exit (λ₀ = 20 m, so effectively collisionless) flows
from a disk of diameter D = 0.2 m into a 1 m quarter domain. Without collisions the
plume has an exact analytical solution (Cai 2012, in `plumetools.cai2012`), and the
check compares SPARTA with it cell by cell.

```bash
source sparta/env.sh
bash tutorials/03-plume/run.sh && python tutorials/03-plume/check.py   # about 1 minute
```

## The exit: `emit/face` on a disk

```
mixture   plume Ar vstream ${U0} 0.0 0.0 temp ${T0}
global    nrho ${n0} fnum 2.3e9
region    exit cylinder x 0 0 $(0.5*v_D) INF INF
fix       in emit/face plume xlo region exit
```

- **`fix emit/face plume xlo`** adds particles of the mixture `plume` through the box's
  `xlo` face every step, as if a reservoir of that gas sat just outside it. The
  reservoir is a **drifting Maxwellian**: density `n0`, temperature `T0`, and bulk
  velocity `U0` along +x (speed ratio S = U0/√(2kT0/m) = 2).
- **What is emitted** is that reservoir's **inward flux**: the molecules per second
  that would cross the face from the reservoir side, with the velocity distribution of
  the molecules that cross. That is n·F·A with F = √(kT/2πm)·[e^(−S²) + √π S (1 + erf S)].
  It is the same exit condition as uniGasFoam's nozzle patch in plate-unigas-2 and as
  Cai's model. `spartaplume.cai.inflow_rate` computes it.
- **`region exit cylinder x 0 0 $(0.5*v_D) INF INF`** is an infinite cylinder about the
  x axis, radius D/2 = 0.1 m. `$(...)` is an *immediate* expression: SPARTA evaluates it
  as it reads the line, so the radius comes from the guarded variable `D`. A hand-typed
  0.1 would escape the physics guard (`tests/test_physics_guard.py` requires every exit
  region to use `D`). With `region exit`, a particle is added only if its position on
  the face lies inside the cylinder. The face is cut **particle by particle**, so the
  exit is a true disk, not a staircase of 5 cm cells.

## The boundaries: `boundary o ro ro`, a quarter domain

One letter per axis applies to both faces. Two letters set the lower and upper face:

| Letter | Meaning |
|---|---|
| `o` | outflow: a particle that crosses it is deleted |
| `r` | specular reflection: a mirror |
| `p` | periodic |
| `s` | a surface, with a `surf_collide` model (tutorial 05) |

`o ro ro` means x outflow at both ends, and y and z **mirrors at 0** with outflow at
1 m. The plume is symmetric about the planes y = 0 and z = 0, so a mirror there
behaves exactly like the missing three quarters of the plume. A molecule that crosses
y = 0 in the full problem is matched by its mirror image crossing back the other way.
The domain holds a quarter of the disk (`cylinder` ∩ box) and a quarter of the plume,
at a quarter of the cost. plate-unigas-2 uses the same quarter domain.

## Why the domain can be this small

At Kn = 100 nothing collides. A molecule that leaves the domain would never have come
back, because only a collision could turn it around. So cutting the domain off at 1 m
changes nothing inside it: the density at x = 0.5 m is exactly what it would be in an
infinite domain. That stops being true once gas collides (tutorials 05 and 06): then
the far boundaries must be far enough away, or sit where the flow is supersonic away
from the domain.

## Fill, then sample

The input has two `run` commands:

1. **Fill (500 steps, 5 ms).** The domain starts empty. Most molecules cross 1 m in
   about 1.4 ms, so 5 ms (about 3.5 transits) brings the particle count to its steady
   value of about 220,000. Nothing is sampled: a fill average would mix in the empty
   start.
2. **Sample (10,000 steps).** `fix avg ave/grid all 1 500 500 c_g[*] ave one` averages
   each cell's particle count and density over 500-step **batches** (`ave one`
   restarts the average each batch). `dump` writes one snapshot per batch, 20 in all.
   Twenty independent batch means give both the mean and an honest error bar
   (`spartaplume.stats.batch_mean`).

A dump also writes at the first step of the run that defines it (step 500), before any
averaging, so that snapshot is all zeros. `run.sh` deletes it.

## `compute boundary` and the mass balance

`compute bnd boundary plume n` counts, per box face and per step, the particles
crossing it: rows are the faces xlo, xhi, ylo, yhi, zlo, zhi, so `c_bnd[2][1]` is the
xhi count. On an outflow face that is the exits. On a mirror it is the reflections.
With `f_in[1]`, the particles `emit/face` added that step, the log holds a complete
account:

    Np(this step) = Np(last step) + added − exits through xlo, xhi, yhi and zhi

The check sums this over the 10,000 sampling steps and requires it **exactly**. If a
particle is lost or duplicated, this row shows it.

## Comparing with Cai: cell averages, not centre values

A DSMC cell reports the density **averaged over its volume**. Near the exit the
density falls off roughly as 1/x², which is curved, so the average over a 5 cm cell
differs from the value at its centre by about 1 % at x = 0.25 m. That is comparable
to the statistical error there and always in the same direction: it would show as a
spurious bias. `spartaplume.cai.cell_average_density_ratio` averages Cai's density over
each cell (3×3×3 Gauss–Legendre points) so the comparison is like with like.

Each compared cell gets a **z-score**: (SPARTA − Cai) / standard error. If SPARTA
reproduces Cai, the z-scores scatter like a Student t with 19 degrees of freedom (the
error bar is estimated from 20 batches): rms about 1.06. A Student t has heavier tails
than a normal distribution, and the largest of 2000 such scores is above 6 in about 2 %
of correct runs. So the max |z| limit grows with the number of cells: the check uses
the value that a correct run exceeds only once in a thousand runs, 7.41 for this
tutorial's 1,958 cells, and prints it in the "allowed" column
(`max_z_limit` in `check.py`). The rms must lie between 0.8 and 1.3; a family of fewer
than 200 scores scatters more, so it gets a wider band that a correct run again leaves
only once in a thousand runs (`rms_z_band`, for tutorial 06's 63 bins 0.74 to 1.43).
A real disagreement shows up as a large rms or a few huge |z|. Cells within 0.25 m of the exit, and cells averaging fewer than 10 particles,
are left out.

## The figures

```bash
python tutorials/03-plume/plot.py   # about 20 s; writes three PNGs to $RUNS_DIR/03-plume/figures
```

- **`axis_and_profiles.png`.** The density along the axis against Cai's, both as cell
  averages. Cai's value *on* the axis itself is drawn as well, to show why cell
  averages are needed. Below it, the ratio magnified to ±0.5 %, then three
  profiles across the plume.
- **`field.png`.** SPARTA and Cai side by side in the z = 0 layer, and each compared
  cell's z-score.
- **`statistics.png`.** Every compared cell, SPARTA against Cai, and the histogram
  of their z-scores against the Student t they should follow.

**Neighbouring cells share molecules, so their errors are correlated.** A molecule
heading down the axis passes through every axis cell. One batch with a few more of
those molecules than average lifts the whole row together; the errors of neighbouring
axis cells correlate at about 0.9. That is why the ratio panel shows a smooth row
sitting about 1 SE low, and why the z-map has bands rather than salt-and-pepper
noise. It is noise, not a bias. With four other random seeds (a test made while writing
these figures), the cells within 10° of the axis read 0.9990, 1.0000, 0.9990 and
1.0003 of Cai, and the bands fell in different places each time. Two consequences:

- A cell's z-score is honest, but an average over many neighbouring cells is not
  independent cell by cell. Its error must come from the batch-to-batch spread of the
  average itself, which is how the ratio panel computes it.
- Even that understates the run-to-run spread of a large region's average by about
  1.5×. Molecules spend a noticeable part of a 5 ms batch crossing a region that
  big, so consecutive batches are slightly correlated.

## Try this

Take away the y mirror: `boundary o o ro`. Gas that would have been reflected back
across y = 0 now leaves, which means the gas from the y < 0 half of the disk is
missing. Rerun the tutorial (about a minute), then the check. Next to the y = 0 plane
the density is now **half** of Cai's (0.51 measured). The check fails with
max |z| ≈ 1200. A wrong symmetry boundary is a large, systematic error, and the
z-scores make it impossible to miss. Restore `o ro ro`.

## What this tutorial establishes

- **Established:** the plume SPARTA emits through `emit/face` on a disk is Cai's
  collisionless plume: the inflow rate is right within its statistical band (0.1 %),
  the particle bookkeeping is exact, and the density matches Cai's analytical solution in every well-sampled cell
  beyond 0.25 m.
- **Not established:** anything collisional (Kn < 100), adaptive grids, or surfaces.
  Tutorials 05–07 add those.
