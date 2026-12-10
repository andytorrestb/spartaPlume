# Tutorial 05: a diffuse plate

**Concept:** surfaces. A triangulated plate goes into the plume of tutorial 03, and
SPARTA measures the pressure, shear and heat flux the gas puts on it. This is the
study's own **Kn = 100, z/D = 25 plate case**: the 34.14 × 11.88 m plate, 5 m from the
exit, at 300 K. Without collisions, every molecule that reaches the plate comes
straight from the exit, so Cai's collisionless plate loads (`plumetools.plateugf.caiplate`)
are the exact answer. The check compares SPARTA with them, band rectangle by band
rectangle.

```bash
source sparta/env.sh
bash tutorials/05-plate/run.sh && python tutorials/05-plate/check.py   # about 2 minutes
python tutorials/05-plate/plot.py                                       # about 15 s
```

## The case comes from rarefiedPlume

```
variable case      string Kn100_zD25
variable H         equal 5.0
variable Lx        equal 7.0
variable Ls        equal 19.07
variable Tw        equal 300.0
```

- **`variable case string Kn100_zD25`** names a case that rarefiedPlume's
  `generate_cases.py` wrote: `rarefiedPlume/cases/plate-unigas-2/Cases/Kn100_zD25/case.yaml`.
  A `string` variable holds text; SPARTA itself never uses this one. It is there so the
  tools can find the case.
- **The physics guard** (`tests/test_physics_guard.py`) reads that case and holds
  the input to it, as tutorials 01–04 are held to the exit state:
  - the stand-off `H`, domain length `Lx` and half-span `Ls`;
  - the wall temperature `Tw`;
  - `Kn` itself.

  Edit `Tw` to 350 and the guard fails, naming the case.
- **`run.sh` writes the plate's surface file from the same case** (`write_surfaces`,
  which runs `python -m spartaplume.surfaces Kn100_zD25 $RUN`). No surface file is
  written by hand.

## Surface files

A 3d SPARTA surface is a list of points and a list of triangles:

```
plate.surf for case Kn100_zD25, written by spartaplume.surfaces

6642 points
13280 triangles

Points

1 5 -17.07 -5.9400000000000004
...

Triangles

1 1 43 42
...
```

- **Each triangle is three point indices, counted from 1.** Its order fixes its
  normal by the right-hand rule: **N = (p2 − p1) × (p3 − p1)**.
- **The normal points to the outside of the object.** Gas lives on that side, and
  particles collide with that face. Reverse the order of a solid's triangles and
  SPARTA thinks the gas is inside the plate.
- **The file is the whole plate**, a closed box 0.25 m thick, centred on the x axis:
  - the upstream face is tiled with 80 × 40 rectangles of two triangles each across
    its full span: one rectangle for each of the study's 40 × 20 spanwise bands in
    each of the plate's four quarters;
  - the back face is tiled the same way;
  - the four sides share those edge points.
- **The box is *watertight*:** every triangle edge belongs to exactly two triangles.
  SPARTA requires that of every solid surface, so that inside and outside are well
  defined.

## `read_surf ... clip`: the quarter plate

```
read_surf          plate.surf clip group plate
```

The domain is a quarter (y ≥ 0, z ≥ 0), as in tutorial 03, but the file is the whole
plate. **`clip`** cuts the surface to the box:

1. Triangles that straddle a face of the box are cut there.
2. Points outside are projected onto the face.
3. Triangles that end up lying in the face are removed.

The log reports the result:

```
  13280 triangles
  clipped to 3320 tris
```

- **Why 3320:** the plate's tiling has edges exactly on y = 0 and z = 0, so clipping
  removes whole triangles and never cuts one. A quarter of each face remains: 1600 on
  the upstream face, 1600 on the back, 80 and 40 on the two outer sides.
- **Why the clipped plate is still legal:** its open edges lie in the mirror planes,
  and SPARTA's watertight rule allows edges that lie in a face of the box.
- **`group plate`** names these triangles, so later commands can refer to them.

**`clip` renumbers the triangles.** The IDs in the dump are not the line numbers of
`plate.surf`. That is why `check.py` never uses an ID to mean a place on the plate.
`classify_rectangles` places each triangle by its dumped corners: a triangle is on the
upstream face if it sits at x = H with its normal along −x, and its band rectangle is
the one its centroid falls in. A unit test shuffles the triangles and checks that the
answer does not change.

## `surf_collide diffuse`: how molecules leave the wall

```
surf_collide       wall diffuse ${Tw} 1.0
surf_modify        plate collide wall
```

- **`surf_collide wall diffuse 300 1.0`** defines a collision model named `wall`. A
  molecule that hits the wall forgets its velocity. It leaves with a new one drawn
  from a 300 K Maxwellian, in a random direction into the gas. The `1.0` is the
  accommodation coefficient: every reflection is diffuse, none specular. This is the
  study's plate: fully diffuse at 300 K.
- **`surf_modify plate collide wall`** assigns that model to the `plate` group. A
  surface without a collision model is an error.

## The exit cylinder ends at x = 0

```
region             exit cylinder x 0 0 $(0.5*v_D) -1.0 0.0
```

Tutorial 03 used `... INF INF`, a cylinder of infinite length. Here the cylinder
stops at x = 0. Points on its end count as inside, so the face x = 0 still emits
exactly through the disk. Ending it there cut this tutorial's run from about 12
minutes (projected from a 162 s fill) to about 1.5. The reason is a bug in SPARTA 24Sep2025:

- **How `fix emit/face` with a region works.** For each grid cell on the face, it
  picks random points over the cell's whole face, and keeps only those inside the
  region.
- **The bug.** To skip cells far from the region, it checks each cell against the
  region's bounding box (`fix_emit.cpp`). It skips a cell only if the cell lies
  outside that box in every direction. The correct test skips the cell if it lies
  outside the box in any one direction.
- **The cost here.** An infinite cylinder's box spans all of x, so every one of the
  1681 cells on the 19 × 19 m face counts as a candidate. Each draws about 44,000
  points a step to keep about 1600 in all: 74 million wasted draws a step.
- **What ending the cylinder at x = 0 changes.** The box's x range becomes [−1, 0],
  so no face cell overlaps it in x. Only the cells along the y = 0 and z = 0 edges
  still overlap in y or z: about 20 times fewer draws.
- **Tutorials 03 and 04 are unaffected.** Their face is 1 × 1 m and the waste was
  small, so they keep `INF INF`.

The emitted rate is the same either way. The fill reports 160,024 particles against
160,000 at 100 steps, within the Poisson noise.

## `compute surf`, `fix ave/surf` and `dump surf`

```
compute  loads surf plate plume n nflux_incident mflux_incident press shy shz ke
fix      ave   ave/surf plate 1 100 100 c_loads[*] ave one
dump     plate surf plate 100 dump.plate.* id v1x v1y v1z v2x v2y v2z v3x v3y v3z area f_ave[*]
```

**`compute surf`** tallies, for each triangle in the group, what the molecules of a
mixture do to it each step. From SPARTA's documentation (`doc/compute_surf.txt`):

| value | meaning | sign |
|---|---|---|
| `n` | molecules that hit the triangle, a count | — |
| `nflux_incident` | incident molecules per m² per s | — |
| `mflux_incident` | incident mass, kg per m² per s | — |
| `press` | normal momentum given to the triangle, Pa | positive pushing into the surface |
| `shx shy shz` | tangential momentum given to it, Pa | along x, y, z |
| `ke` | kinetic energy the molecules lose there, W/m² | positive heating the wall |

- **`n` and the two incident fluxes count only the incoming molecules.** `press`,
  the shear and `ke` count the incoming molecule and the one that leaves: they are
  differences, before minus after the collision.
- **What that means for a diffuse wall:**
  - `press` is the incident normal momentum flux plus the re-emitted one;
  - `ke` is the incident energy flux minus the 2 k Tw carried away per re-emitted
    molecule, i.e. the heat flux **q** into the plate;
  - the shear is the incident tangential momentum flux. Re-emitted molecules carry
    none on average, only noise.
- **Cai's loads (`caiplate.plate_loads`) are defined the same way**, term for term.

**`fix ave/surf plate 1 100 100 ... ave one`** averages those values over 100
consecutive steps (sample every step, 100 samples, output every 100 steps). Each
output is one **batch**.

- **`n` becomes a mean count per step.** The check multiplies it by 100 to get hits
  per batch.
- **The fluxes are averages over the batch.** This holds because the formulas
  normalise by the time step themselves.

**`dump surf`** writes one row per triangle: its ID, its three corners, its area and
the 7 averaged values.

- **A dump also writes at the step it is defined: step 600, before any averaging.**
  That snapshot is all zeros.
- **`readers.batches` keeps only the snapshots after the fill.** It insists on
  exactly 20 of them, so a truncated run reads as incomplete rather than short.

## Why the comparison with Cai is exact

The gas is collisionless, so every molecule moves in a straight line from the exit.

- **The plate's upstream face is flat**, and a molecule re-emitted from it moves away
  (v_x < 0). It never comes back to the plate: it leaves through the outflow face
  at x = 0, as at uniGasFoam's deleting patches.
- **So every hit on the plate is a molecule straight from the exit**, and the
  incident fluxes are Cai's. The re-emitted half of each load follows from the wall
  temperature alone.
- **Two rows are exact zeros.** No molecule can reach the back face, because it
  would have to move upstream. None can reach the sides either. A side faces away
  from the axis, so a molecule can hit it only from beyond the plate's edge, moving
  back towards the axis. In the full, unmirrored picture every molecule leaves the
  exit within 0.1 m of the axis and flies in a straight line, so one that is beyond
  the edge (17.07 m or 5.94 m off the axis) is moving away from the axis, and only
  gets further out. (The reflecting y = 0 and z = 0 faces of the domain are that
  picture's mirrors.)

## The check

| row | reference | allowed |
|---|---|---|
| x of the triangles facing −x, minus H | 0 | < 1e-9 m |
| upstream triangles after clip | 2 × 40 × 20 = 1600 | exact |
| hits on back and side faces, all batches | 0 | exact |
| p, τ_y, τ_z, q per band rectangle | Cai averaged over the rectangle | max \|z\| and rms z, as in tutorial 03 |
| F_x, ṁ_inc and Q for the whole plate (×4); the shear forces on the quarter face | Cai summed over the rectangles | \|z\| < 4.59 (5 rows, 1e-3 false alarms) |

- **Only rectangles with enough hits are compared:** those averaging at least 100
  hits per batch, 144 of the 800, all near the axis. Further out, the 20-batch
  standard errors become unreliable estimates of their own size.
- **The totals include every rectangle.**
- **Cai is averaged over each rectangle**, with 4 × 4 Gauss–Legendre points, the
  same as the plate loads SPARTA reports.

The last run, for scale:

- totals: F_x = 1.0744e-4 N against Cai's 1.0742e-4 N; Q = 0.02728 W against 0.02729 W;
- rectangles: rms z 1.15 (p), 1.12 (τ_y), 1.01 (τ_z), 1.10 (q);
- capture: 99.0 % of the injected mass reaches the plate.

## The figures

- **`plate_maps.png`.** Pressure and heat flux over the quarter face: SPARTA, Cai
  over the same rectangles, and each compared rectangle's z-score.
- **`plate_profiles.png`.** p, τ and q along the strip next to each mirror plane,
  with Cai as a line. Filled points are compared; hollow points have too few hits.

Far from the axis a rectangle sees only a few molecules a batch, so its mean is
noisy. In the heat-flux map some rectangles even average q < 0: a slow incident
molecule followed by a fast re-emitted one. Those are hatched, because a log scale
cannot show them. Their totals are still right: the whole-plate Q includes them.

## Try this

Make the wall specular: `surf_collide wall specular`. A specular wall reflects each
molecule like a mirror, keeping its energy and its tangential velocity. Rerun and
check. The check fails, and how it fails shows what each value measures:

- **τ_y, τ_z and q drop to exactly 0** in every batch. A mirror takes no tangential
  momentum and no energy, so SPARTA tallies nothing.
- **F_x rises 44 %** (1.54e-4 N against Cai's 1.07e-4 N for the diffuse wall).
  A mirror sends each molecule back with its full normal velocity: about 800 m/s,
  averaged over the molecules that arrive. A 300 K diffuse wall sends them back at
  √(πkT_w/2m) ≈ 313 m/s on average.
- **The incident mass rate still passes.** Nothing about what *arrives* changed.

Restore `diffuse ${Tw} 1.0`.

## What this tutorial establishes

- **Established:**
  - surface files written from the generated case are read, clipped and placed where
    the case puts the plate;
  - a diffuse 300 K plate gets Cai's collisionless pressure, shear and heat flux in
    every well-sampled band rectangle;
  - the whole-plate force, incident mass rate and heat load agree with Cai's within
    their statistical errors (0.05 to 0.09 % each);
  - no molecule reaches a face it cannot reach.
- **Not established:**
  - anything collisional: at Kn < 100, gas re-emitted by the plate meets the incoming
    plume, and Cai is no longer exact;
  - grid resolution: the 0.47 m cells don't matter here, because without collisions
    a molecule's path does not depend on the grid. Tutorial 07 adds the study's
    resolution rules;
  - the flow away from the plate. Tutorial 06 measures the plume's angular spread.
