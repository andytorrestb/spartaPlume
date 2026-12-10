# Tutorial 04: sampling, output, restarts, Pizza and ParaView

**Concept:** getting results out of SPARTA, and splitting a run in two. Tutorial 03's
plume again, now filled in one run, saved to a **restart file**, and sampled in a
second run. The check confirms that the restart changes nothing, that SPARTA's own
post-processing (Pizza.py) reads exactly the numbers this repository's readers do, and
that the ParaView files are written.

```bash
source sparta/env.sh
bash tutorials/03-plume/run.sh            # if you have not yet: 04 compares against it
bash tutorials/04-sampling-restart/run.sh && python tutorials/04-sampling-restart/check.py
```

## The output family

| Output | What it gives | Used here |
|---|---|---|
| `stats` / `stats_style` | One row of **global** numbers every N steps in the log: step, particle count, any compute or fix value. | `step dt np f_in[1] c_bnd[…]` |
| `dump grid` | **Per-cell** values in text files, one snapshot every N steps: cell geometry, computes, fixes. | the batch-averaged density |
| `dump particle` | **Per-particle** values: position, velocity, species. | tutorial 01 |
| `dump surf` | **Per-surface-element** values: pressure, shear, heat flux on the plate. | tutorial 05 |
| `fix ave/grid` | **Time averages** of per-cell computes, which a `dump grid` then writes. | `ave one` |

`fix ave/grid all 1 500 500 c_g[*] ave one` samples every step, 500 samples, and
outputs every 500 steps. With **`ave one`** each output is the average of its own 500
steps, then the sums restart: 20 outputs are 20 independent batch means, which give
an error bar. With **`ave running`** the sums never restart, so each output is the
average since the fix was defined: one ever-improving number, but no error bar.

## Restart files

`write_restart plume.restart` saves the simulation's state in a binary file, and
`read_restart plume.restart` brings it back, in a later run, on any number of
processes. Long production runs use this to survive job time limits (the HPC jobs of
tutorials 08–11 will).

**What the file carries:** dimension, the box and its `boundary` settings, `global`
settings (`fnum`, `nrho`, `comm/sort`, …), species, mixtures, the grid (including
refined cells), surfaces, grid and surface groups, custom attributes, every particle,
the step number, the simulation time, **and the timestep size**.

**What it does not, and must be given again in `in.sample`:** the random `seed`,
`region`s, `fix`es (so the `emit/face` exit), `compute`s, `dump`s, `stats` settings,
`variable`s (so `D`, which the exit region is built from), the collision model
(`collide`) and surface collision models. This list
is from the `read_restart` manual page. The check confirms the two halves of it that
matter here: every particle comes back (`Np` matches exactly), and the timestep comes
back without being re-issued (`Dt` matches). Forgetting the `emit/face` fix would show
up as a plume that drains away.

Time-averaging fixes start fresh after a restart. Defining `fix ave/grid` in the
sampling run, after the fill, is the right pattern anyway: the average never contains
the empty start.

`in.fill` and `in.sample` each have their own seed, different from tutorial 03's, so
this run is an **independent** sample of the same plume. The check compares it with
tutorial 03 cell by cell, with z = (a − b)/√(SE_a² + SE_b²). If the restart had
changed anything, this comparison would show it.

## Reading dumps: Pizza.py and `spartaplume.readers`

SPARTA ships **Pizza.py**, a toolkit of Python 2-era modules in `$SPARTA_TOOLS/pizza`.
`spartaplume.pizza.load` imports one from there, fixing two old idioms on the way in
(`np.float`, and a Python 2 `sort`) without touching SPARTA's files:

```python
from spartaplume import pizza
dump = pizza.load("dump").dump
d = dump("dump.grid.10500")     # reads the file (prints the timesteps it finds)
d.tselect.all()                 # select every snapshot read
t = d.time()[0]                 # the selected timesteps
nrho = d.vecs(t, "f_avg[2]")    # one column of one snapshot
```

The same with this repository's reader, which every check uses:

```python
from spartaplume import readers
[snap] = readers.read_dump("dump.grid.10500")
nrho = snap.columns["f_avg[2]"]  # a numpy array; snap.step, snap.box too
```

Use whichever you prefer for exploring. The check confirms they return identical
numbers. `readers` also refuses truncated files ("run incomplete"), and it keeps 64-bit
cell IDs exact.

## ParaView

`run.sh` converts the 20 grid dumps with SPARTA's `tools/paraview/grid2paraview.py`.
That needs VTK, which the system `/usr/bin/python3` has. The tool expects to be run by
ParaView's own `pvpython`, so `sparta/grid2paraview_serial.py` gives it the one-process
setup it would get there, then runs it unchanged. The result is `plume_pv.pvd` (a time
series) and the folder `plume_pv/`.

To look at it in ParaView 6.1 on Windows:

1. **File → Open**, and type the WSL path into the file box:
   `\\wsl$\Ubuntu\home\<your WSL user>\spartaPlume-runs\04-sampling-restart\plume_pv.pvd`.
2. **Apply**. Colour by `f_avg[2]` (the number density). The time controls step through
   the 20 batches.
3. **Filters → Slice**, normal **Z**, origin z = 0.025, the first layer of cell
   centres, next to the mirror plane z = 0 that contains the plume axis.
   **Apply**: the plume's cross-section, densest at the exit and spreading
   downstream. Use a log colour scale (the density spans three decades).

## What this tutorial establishes

- **Established:** a run survives a restart without changing the answer: the same
  particle count and timestep size, a density that matches Cai, and a density that
  matches an unrestarted run with a different seed, cell by cell within the
  statistical error. Pizza and `spartaplume.readers` read bit-for-bit the same numbers
  from a dump.
- **Not established:** that the restarted particles are the *same* particles (only
  their number is compared); that ParaView shows the same numbers (the check confirms
  the files are written and non-empty, not their contents: look at them, as above);
  restarts of **adapted** grids, and of runs with surfaces (plan 2: tutorials 05–07).
