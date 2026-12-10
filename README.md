# spartaPlume

The plate-impingement study of `rarefiedPlume/cases/plate-unigas-2` (Cai's argon plume
onto a plate), solved again by pure DSMC in [SPARTA](https://sparta.github.io) with its
adaptive mesh refinement, as an independent check of the USP–DSMC resolution. It is
delivered as a ladder of tutorials, each teaching one SPARTA concept on the way to the
study.

Design: [docs/superpowers/specs/2026-12-09-sparta-plate-study-design.md](docs/superpowers/specs/2026-12-09-sparta-plate-study-design.md).
Where it stands and what comes next: [docs/STATUS.md](docs/STATUS.md).
`rarefiedPlume` must sit beside this repository (or set `RAREFIEDPLUME_DIR`); it is
read, never modified. The tutorials were tested against the rarefiedPlume commit in
[data/rarefiedplume-commit](data/rarefiedplume-commit), and every check prints the
commit it ran against next to it.

## Setup (WSL)

```bash
bash sparta/build.sh       # builds SPARTA 24Sep2025 into ~/spartaPlume-build
bash setup/venv.sh         # creates ~/spartaPlume-venv
source sparta/env.sh       # paths and the venv, in every new shell
```

## Running a tutorial

```bash
bash tutorials/NN-name/run.sh && python tutorials/NN-name/check.py
```

Outputs go to `~/spartaPlume-runs/NN-name`, never into the repository.

## Tutorials

| # | Title | Concept |
|---|---|---|
| 00 | [Build and run](tutorials/00-build-and-run/README.md) | building SPARTA, launching a run, reading a log |
| 01 | [A box of argon](tutorials/01-box-of-argon/README.md) | the input script, `fnum`, creating a Maxwellian gas |
| 02 | [Collisions](tutorials/02-collisions/README.md) | NTC collisions, VHS parameters, λ/3 cells and 0.2 τ steps |
| 03 | [The collisionless plume](tutorials/03-plume/README.md) | `emit/face` on a disk, outflow and mirror boundaries, fill vs sample, Cai |
| 04 | [Sampling and restarts](tutorials/04-sampling-restart/README.md) | output (`stats`, dumps, `fix ave/grid`), restart files, Pizza.py, ParaView |
| 05 | [A diffuse plate](tutorials/05-plate/README.md) | surface files, `read_surf ... clip`, `surf_collide diffuse`, `compute surf`, `fix ave/surf`; Cai's plate loads |
| 06 | [Transparent probes](tutorials/06-transparent/README.md) | `transparent` surfaces and which side counts, `global surfmax`, local refinement with `create_grid ... subset`; Cai's angular spread and capture |
| 07 | [Adaptive mesh refinement](tutorials/07-amr/README.md) | the hierarchical grid, `adapt_grid` / `fix adapt` by a per-cell rule, loops in the input, `compute lambda/grid`, `compute dt/grid` + `fix dt/reset`, `write_grid` / `read_grid`; 05 and 06 rerun on the adapted grid |
| 08 | [The pilots at full resolution](tutorials/08-scaling/README.md) | many ranks and balancing; restart files across jobs (`fix halt` on `wall`, `legs.in`, batches that line up); the four pilot inputs at full resolution, run on the laptop as a coarsened smoke; throughput and cost |
