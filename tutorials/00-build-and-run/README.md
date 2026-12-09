# Tutorial 00: build SPARTA, run it, read its log

**Concept:** what SPARTA is, how this repository builds it, how a run is launched, and
how to read the log it writes. No physics of ours yet: we run SPARTA's own `free`
example and check that our build reproduces SPARTA's reference output exactly.

```bash
bash sparta/build.sh                 # once; later runs only rebuild what changed
source sparta/env.sh
bash tutorials/00-build-and-run/run.sh && python tutorials/00-build-and-run/check.py
```

## What SPARTA is

SPARTA (Stochastic PArallel Rarefied-gas Time-accurate Analyzer, Sandia) is a DSMC
code: it moves simulator particles, each standing for `fnum` real molecules, through
a Cartesian grid, and collides them pairwise inside each grid cell. You drive it with
an **input script**, a list of commands executed top to bottom, like LAMMPS (same
authors). Nothing is compiled per case: geometry, gas, boundaries, sampling and output
are all commands.

The manual ships with the source: `$SPARTA_SRC/doc/Manual.html` (open it in a browser),
and one page per command, for example `$SPARTA_SRC/doc/create_box.txt`,
`global.txt`, `run.txt`. When an input line puzzles you, open that command's page:
it lists every keyword and its default.

## What `sparta/build.sh` does

1. Unpacks `MS_Thesis/sparta.tar.gz` into `~/spartaPlume-build` (Linux disk, so the
   build is fast), refusing a tarball that is not the pinned version in
   `sparta/VERSION`.
2. Configures with CMake using the **`mpi_big` preset**, and builds `spa_mpi_big`.
3. Links it as `~/spartaPlume-build/bin/spa`, which is `$SPA` after
   `source sparta/env.sh`.

**Why `mpi_big`.** Every grid cell has an ID that encodes its path through the
refinement tree: which root cell, then which child at each level of refinement. The
default build stores IDs in 32 bits, which runs out after about 8 levels of 2×2×2
refinement. The z/D = 400 domain (82 m long) refined down to sub-millimetre cells near
the exit needs about 17 levels, so we build with `-DSPARTA_BIGBIG` (64-bit IDs) from
the first day, and every tutorial runs on the binary the study will use.

## Launching a run

```bash
mpirun -np 4 $SPA -in in.free -log log.np4
```

`-np` is the number of MPI processes (ranks); SPARTA splits the grid cells among them.
`-in` is the input script; `-log` is where the log goes (default `log.sparta`). The
same text also goes to the screen. `tutorials/_lib.sh` wraps this as `run_sparta`, run
inside a fresh `~/spartaPlume-runs/<tutorial>` directory, so an old output can never
be mistaken for a new one.

## Reading a log, top to bottom

Open `~/spartaPlume-runs/00-build-and-run/log.np1`:

1. **The echoed input.** Every command, as SPARTA read it, interleaved with what it
   did: `Created 1000 child grid cells`, `Created 10000 particles`, with the CPU time
   each took. If a run does something unexpected, first check that the echo says
   what you meant.
2. **The setup summary**, printed when `run` starts: memory per process for
   particles, grid and surfaces.
3. **The stats table**: one row every `stats` steps (here 100), with the columns
   chosen by `stats_style`. Here `Step CPU Np Natt Ncoll c_temp`: the step, wall
   time, particle count, collision attempts, collisions, and the temperature computed
   by `compute temp`. This is the table `spartaplume.readers.read_log_stats` reads.
4. **`Loop time of … on N procs for M steps with P particles`**: the run finished.
   A log without this line is a run that crashed, was killed, or is still going;
   every check in this repository refuses such a log ("run incomplete").
5. **The performance lines**: where the time went (`Move`, `Coll`, `Sort`, `Comm`,
   `Modify`, `Output`), event counts (particle moves, boundary collisions, collision
   attempts), and rates such as `Particle-moves/CPUsec/proc`, the single best number
   for comparing machines and builds.
6. **The per-processor histograms**: particles, cells, ghost cells per rank, as
   average, max, min and a 10-bin histogram. A wide spread means poor load balance
   (tutorial 07 deals with that).

## Why each run matches its own reference log exactly

DSMC is random, yet `check.py` demands the same temperature to 8 digits. Two lines of
`in.free` make that possible:

- `seed 12345`: the random number generator starts from a fixed seed, so the same
  sequence of draws happens every time;
- `global … comm/sort yes`: particles migrating between processes are received in a
  sorted order. Without it, messages arrive in whatever order the network delivers
  them, the particle lists end up in a different order, and the random draws go to
  different particles: statistically the same run, but not bit-identical.

Each process draws its own random stream, so the 1-process and 4-process runs are
**different** samples of the same gas: `c_temp` is 273.863 K on 1 rank and 274.135 K
on 4 (both close to the 273.15 K that was asked for; 10 000 particles carry about 1 %
noise). That is why each is compared with the reference log for its own rank count.

## What this tutorial establishes

- **Established:** the build works, MPI works, and our binary reproduces SPARTA's
  reference output for its own example, on 1 and on 4 processes.
- **Not established:** anything about our physics. The gas, the plume, the grid and
  the sampling start in tutorial 01.
