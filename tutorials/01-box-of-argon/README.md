# Tutorial 01: a box of argon

**Concept:** the anatomy of a SPARTA input. A closed box filled with the study's argon
at the Kn = 0.1 exit density and 300 K, at rest. No flow and no collisions, so the
right answer is known exactly: the gas must stay what it was created as.

```bash
source sparta/env.sh
bash tutorials/01-box-of-argon/run.sh && python tutorials/01-box-of-argon/check.py
```

## Units

SPARTA's default units are SI: metres, seconds, kelvin, kilograms, number densities in
1/m³, velocities in m/s. Every number in `in.box` is SI.

## `in.box`, line by line

| Line | What it does |
|---|---|
| `seed 12345` | Starts the random number generator. Same seed, same ranks: the same run. |
| `dimension 3` | A 3-D simulation (2-D and axisymmetric exist too). |
| `global comm/sort yes` | Global settings. `comm/sort` makes parallel runs reproducible (tutorial 00). |
| `boundary rr rr rr` | Each face of the box, as lower/upper pairs per axis: `r` reflects specularly. Others: `o` outflow, `p` periodic, `s` surface. |
| `create_box 0 0.1 0 0.1 0 0.1` | The simulation box: x, y, z extents in metres. A 0.1 m cube. |
| `create_grid 10 10 10` | 10×10×10 equal cells, 1 cm on a side. Cells are where collisions and sampling happen. |
| `variable … equal …` | Named numbers. `Kn`, `n0`, `T0` are the study's values; `tests/test_physics_guard.py` checks them against plate-unigas-2, so a typo cannot change the gas. `fnum` is computed from them. |
| `species ar.species Ar` | Reads the gas's properties (mass, internal modes) from `ar.species`. |
| `mixture gas Ar vstream 0 0 0 temp ${T0}` | A named mixture: which species, its stream velocity and temperature. Here: argon at rest at 300 K. |
| `global nrho ${n0} fnum ${fnum}` | The number density the mixture fills space with, and the particle weight (below). |
| `create_particles gas n 0` | Fills the box with the mixture. `n 0` means "work out how many from `nrho`, `fnum` and the volume". A nonzero `n` creates exactly that many instead. |
| `compute temp temp` | Defines a quantity: the gas temperature from the particles' kinetic energy. |
| `compute n grid all gas n nrho` | A per-cell quantity: each cell's particle count `n` and number density `nrho`. |
| `fix avg ave/grid all 1 1000 1000 c_n[*]` | Averages `c_n` in every cell: sample every 1 step, 1000 samples, output at step 1000. |
| `dump cells grid all 1000 dump.grid.* id f_avg[*]` | Writes the per-cell averages to `dump.grid.<step>` every 1000 steps. |
| `dump_modify cells format float %.15g` | Prints them with 15 significant digits (the default `%g` gives 6). |
| `dump parts particle all 1000 dump.particle.* id vx vy vz` | Writes each particle's ID and velocity every 1000 steps. |
| `stats 100`, `stats_style step np c_temp` | One log row every 100 steps: step, particle count, temperature. |
| `timestep 1e-6` | 1 µs per step. |
| `run 1000` | Run 1000 steps. Commands before `run` only set things up; `run` makes time pass. |

Naming: `c_ID` means a compute's value, `f_ID` a fix's; `[*]` means all of its columns,
`[2]` the second.

## `fnum`: one particle stands for many molecules

The Kn = 0.1 exit density is 6.6×10¹⁹ molecules per m³, so the 0.001 m³ box holds
6.6×10¹⁶ argon atoms. No computer moves that many. DSMC moves **simulator particles**,
each a token standing for `fnum` real molecules; here `fnum` = 6.6×10¹¹, chosen so the
box holds 100,000 particles (100 per cell).

Each particle carries one molecule's velocity, so the velocity distribution is right,
but it is sampled from 100,000 draws instead of 10¹⁶. The price of `fnum` is
**noise**: every averaged quantity fluctuates about its true value, roughly as
1/√(particles sampled). That is why the check's bands are set by the particle count.

## Why no flow and no collisions yet

A gas at rest in a box with specular walls is in equilibrium already. Collisions would
change nothing on average, and with no `collide` command SPARTA does not do them.
Specular walls keep every particle's speed, so the temperature you see at step 1000 is
the one created at step 0. That is a gas whose right answer is known exactly. Collisions
come in tutorial 02, flow in tutorial 03.

## What the check tests

1. **Particle count.** SPARTA creates N = `nrho`·V/`fnum` = 100,000 particles, rounded
   down. Here it makes 99,999, because the floating-point product is 99,999.999…
   It then spreads them over the cells in proportion to volume. The count is computed,
   not random, so the check allows a difference of 1 (that rounding) and nothing more.
2. **Speeds.** The speeds at step 0, checked against the Maxwell distribution for argon
   at 300 K with a Kolmogorov–Smirnov test. A low p-value would mean the speeds are not
   Maxwellian.
3. **Temperature.** `c_temp` is within 4 standard errors of 300 K, the standard error
   being T₀·√(2/(3N)) ≈ 0.8 K for N = 10⁵.
4. **Density bookkeeping.** Averaged over cells, the time-averaged `nrho` equals
   N·`fnum`/V to 1e-9: no particle is created or lost. This row needs the 15-digit dump
   format: with the default 6 digits, rounding alone is about 6e-9.

`dump.grid.0` exists too and holds zeros, because no samples have been averaged at
step 0 yet. A dump writes on every multiple of its interval, including step 0. The
check reads step 1000.

## The figure

```bash
python tutorials/01-box-of-argon/plot.py    # writes $RUNS_DIR/01-box-of-argon/figures/speeds.png
```

The histogram of the step-0 speeds lies on the Maxwell distribution. The lower panel
shows each bin's difference in units of its Poisson noise √N: about 95 % of bins
should fall inside the gray ±2 band, and a few outside it are expected. A wrong
temperature or mass would show as an S-shaped run of differences, all positive on
one side of the peak and all negative on the other.

## Try this

Raise `fnum` 10× (`variable Np_target equal 10000`) and rerun. There are 10 particles
per cell now. The temperature band widens by √10, and the cell-to-cell scatter of
`f_avg[2]` in `dump.grid.1000` grows by about √10. The averages stay right, but the
noise grows. Restore the line before the next tutorial.

## What this tutorial establishes

- **Established:** SPARTA creates the Maxwellian gas, at the density and temperature
  the input asks for, and its density bookkeeping is exact.
- **Not established:** collisions (tutorial 02) and flow (tutorial 03).
