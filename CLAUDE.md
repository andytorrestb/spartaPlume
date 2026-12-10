# spartaPlume: notes for Claude

Read these first:
- [README.md](README.md): what this is;
- [docs/STATUS.md](docs/STATUS.md): where it stands and what is next;
- the spec and plans in [docs/superpowers/](docs/superpowers/).

A session on the cluster has none of the laptop's memory: these files replace it.

## How the owner works

- **Git and the cluster are the owner's.** The owner runs every git
  remote/push/clone/pull and every job submission. Do not add remotes or push. Local
  commits and merges are fine.
- **Name the handoffs.** Say plainly when a step needs something only the owner can do:
  a push, a clone, a submission, a file or reference only they have.
- **No invented cluster setup.** Job scripts and the cluster environment are designed
  with the owner, from their cluster references. Ask for those.
- **The tutorials teach.** Their reader is new to SPARTA and wants the fundamentals:
  intuition first, then the math with real numbers on request.
- **`rarefiedPlume` is read-only.** It sits beside this repository and defines the study.
  Never modify it.
- **Plans run task by task, test first.** A `check.py` exits non-zero on a wrong answer,
  and on partial data (`IncompleteRun`).

## Committed files

- **No personal data:** no e-mail address, no user name, no home-directory path, no
  `#PBS -M`.
- **LF line endings** (`.gitattributes`). A test fails on a carriage return in a script,
  an input or a body.
- **Outputs stay out:** runs go to `$RUNS_DIR`, never into the repository.

## Running

- `source sparta/env.sh` in every shell.
- `python -m pytest -q -m "not needs_sparta"` runs the fast tests.
- `python -m pytest -q` also runs every tutorial through SPARTA: about 35 minutes on 4
  cores. On a cluster, that means inside a job.
- On the laptop, commands run in WSL. On the cluster, they run natively.

## SPARTA 24Sep2025 facts this repository relies on

- **`quit` exits with status 1** even on success. Inputs end by jumping to a final
  `label end`.
- **A restart file does not carry** `collide`, `surf_collide` or `surf_modify`, fixes,
  computes, regions, variables, stats or dump settings, or the seed. Declare them after
  a label that the fresh path and the resumed path both reach.
- **`fix halt ... tlimit` times only the current `run`.** Halt on
  `variable wallnow equal wall` instead.
- **After a soft halt, every later `run` in the job takes zero steps,** silently. Test
  `$(step)` after each `run`.
- **`fix ave/time` writes `%g`** (6 significant digits) and has no format option.
- **`global comm/sort yes`** makes a run repeat exactly on the same rank count.
- **`stats_modify flush yes`** keeps every stats row a killed job printed.
- **`compute lambda/grid` needs a collision style** to be defined.
