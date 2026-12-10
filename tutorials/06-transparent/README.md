# Tutorial 06: transparent probes

**Concept:** transparent surfaces, elements that let every particle through and count
what crosses them. This is the study's **Kn = 100 free twin**: tutorial 05's plume
with no plate. It is measured the way plate-unigas-2 measures its free twins:

- **hemispheres of radius 1, 2 and 4 m** about the exit, split into 1° bins of θ (the
  angle from the plume axis);
- **a virtual plate**, a transparent rectangle the size of the real plate at its
  stand-off.

Without collisions, Cai's solution gives every one of these flows exactly, and the
check compares SPARTA with it.

```bash
source sparta/env.sh
bash tutorials/06-transparent/run.sh && python tutorials/06-transparent/check.py   # about 2.5 minutes
python tutorials/06-transparent/plot.py
```

## The free twin

```
variable case      string Kn100_free
```

`Cases/Kn100_free/case.yaml` has `plate: null` and one virtual plane, at x = 5 m and
the plate's size. The guard therefore refuses `Tw`, `Py` or `Pz` in this input: a
free twin has no wall. `run.sh` writes eight surface files from the case:

| file | what | normals | counts |
|---|---|---|---|
| `sphere{1,2,4}m_outward.surf` | hemisphere x ≥ 0 | towards the exit centre | crossings outward |
| `sphere{1,2,4}m_inward.surf` | the same hemisphere | away from it | crossings inward |
| `plane_forward.surf` | the virtual plate, 80 × 40 rectangles | −x | crossings in +x |
| `plane_backward.surf` | the same rectangle | +x | crossings in −x |

## Transparent surfaces

```
read_surf          sphere1m_outward.surf transparent clip group probes
...
surf_collide       probe transparent
surf_modify        probes collide probe
```

- **`transparent`** marks every element of the file as transparent: particles pass
  through unchanged. SPARTA leaves transparent elements out of the grid's cut-cell
  geometry (the log reports `0 = cells overlapping surfs`).
- **They need not be watertight.** A solid must enclose something; a transparent
  surface is only a counter. The virtual plate is an open sheet.
- **`clip` works on them too.** Each 12,888-triangle hemisphere becomes a
  3222-triangle quarter.
- **`surf_collide probe transparent`** is the collision model they need: it does
  nothing to the particle. `surf_modify` assigns it to the `probes` group, as in
  tutorial 05.

### One-sided: which way a probe counts

**A transparent element counts only the particles that arrive on its outward side,
the side its normal points to** (SPARTA's how-to, section 6.15). Think about which
side a particle *comes from*:

- **A particle leaving the exit** meets a hemisphere from the inside. To count it, the
  normal must point **inward**, towards the exit. So the "outward" file has inward
  normals.
- **To count crossings both ways**, use two copies of the surface with opposite
  normals. Each particle is counted once, by the copy whose outward side it arrives on.

The first two rows of the check test exactly this, with answers that must be zero:

- **inward crossings of every sphere = 0.** Every molecule starts at the exit, inside
  every sphere, and moves in a straight line. It crosses each sphere once, outward.
  Mirror reflections at y = 0 and z = 0 don't change that: a reflected path is the
  mirror image of a straight path from the mirror image of the disk.
- **backward crossings of the plane = 0.** `emit/face` gives every molecule v_x > 0,
  and nothing here changes v_x: no collisions, no solid surfaces.

If a transparent element counted particles arriving on both sides, these rows would
read the whole plume instead of 0.

## The cost of probes: `surfmax`, and why this grid is finer

- **Every step, SPARTA checks each particle against every surface element in its
  cell, transparent ones included.** On tutorial 05's 0.47 m cells, the cell around
  the pole of the 1 m sphere holds about 1550 probe triangles (the in and out copies
  of every ring up to θ ≈ 21°). Most of the plume passes through it. The first try
  of this tutorial made 33 million surface checks a step and would have taken about
  13 minutes.
- **The fix is smaller cells where the probes are**: each then holds fewer triangles,
  and fewer particles share a cell with them. `create_grid ... levels 2 subset 2 1*10
  1*10 1*10 3 3 3` splits each of the 10 × 10 × 10 parent cells that hold the
  hemispheres into 3 × 3 × 3 children, 0.16 m across. That brings it to 3.1 million
  checks a step: cells a third the size cut the checks 10.6 times.
- **Without collisions the grid changes only the cost, never the answer**: a
  molecule's straight path does not depend on the cells it passes through.
- **`global surfmax 1000` must come before `read_surf`.** It is the most elements one
  cell may hold (default 100). Remove it and SPARTA stops while reading the first
  sphere: `ERROR: Too many surfs in one cell - set global surfmax`. On this grid
  400 is too few and 800 enough.

## What is tallied

```
compute            flow surf probes plume n mflux norm flow
fix                ave ave/surf probes 1 100 100 c_flow[*] ave one
```

- **For a transparent element, `compute surf` tallies the incoming particle only**,
  "as if it had struck the surface". The outgoing one is the same particle and is
  ignored.
- **`n`** counts the crossings.
- **`mflux`** is the mass crossing per second. With **`norm flow`** it is not divided
  by the element's area, so it comes out in kg/s per element. Summing elements is then
  a plain sum.

## From triangles to dṁ/dΩ

- **The rings sit on the bin edges.** The hemisphere's rings are every 1° of θ, at
  the edges of the study's 90 bins, so every triangle lies in exactly one bin.
- **The meridians are every 5°.** A flat triangle sags inside the sphere between
  them, by at most 0.03° of θ. The meridian count is a multiple of 4, so y = 0 and
  z = 0 are meridians and `clip` removes whole triangles.
- **The angular mass flux of the whole plume in bin j** is

      dṁ/dΩ_j = 4 · ṁ_j / Ω_j,   Ω_j = 2π (cos θ_lo − cos θ_hi)

  with ṁ_j the quarter's mass rate through the bin. That is how
  `plumetools.plateugf.diagnostics.angular` defines it for uniGasFoam.
- **Cai's reference is averaged over each bin's solid angle** (`cai.angular_mass_flow`),
  because SPARTA's number is such an average. `plumetools` compares with Cai's value
  at the bin centre instead. Below 60° the two differ by under 0.07 %, far less than
  a bin's noise, but the average is the exact counterpart.
- **θ50 and θ90**, the cones holding half and 90 % of the flow, interpolate the
  cumulative flow on the bin edges, exactly as plumetools' `_interp_angle` does. The
  same function is applied to SPARTA's bins, batch by batch (that spread gives the
  SE), and to Cai's bins.

## The check

| row | reference | allowed |
|---|---|---|
| inward crossings, all spheres, all batches | 0 | exact |
| backward crossings, virtual plate, all batches | 0 | exact |
| outward mass rate through each sphere (whole plume) | Cai's injected rate | \|z\| < limit for 3 rows |
| dṁ/dΩ per bin, each sphere | Cai's bin average | max \|z\| and rms z over bins averaging ≥ 100 crossings per batch |
| θ50 and θ90, each sphere | the same interpolation on Cai's bins | \|z\| < limit for 6 rows |
| capture fraction: forward flow through the virtual plate / injected | Cai over the plate's band rectangles | \|z\| < limit for 1 row |

- **dṁ/dΩ is compared where the bins average at least 100 crossings per batch**: the
  63 bins below 63° at every radius. Past that the plume thins quickly (the figure's
  hollow points), and 20 batches no longer estimate their own error well.
- **The outward rate needs no Cai integral at all.** Every molecule that is injected
  crosses every sphere once, so the rate through each sphere is the injected rate.
- **The capture fraction's reference is the same rectangle average as tutorial 05's
  plate**, summed and divided by the injected rate. The incident mass flux does not
  depend on the wall, so a plate that is not there is measured by the same numbers.

The last run, for scale (about 2.5 minutes on 4 ranks: 32 s filling, 115 s sampling):

- inward and backward crossings: 0 in every batch;
- outward mass rate: 9.7562e-8, 9.7562e-8 and 9.7564e-8 kg/s through the 1, 2 and 4 m
  spheres, against Cai's injected 9.7504e-8 kg/s (all within 1.7 SE; the three are
  the same molecules, so they move together);
- dṁ/dΩ: rms z 1.05, 1.13 and 1.16, inside the band 0.74 to 1.43 that 63 bins allow;
  the largest |z| 2.76, 3.58 and 3.92, against a limit of 5.73;
- θ50 = 20.92°, 20.69°, 20.63° against Cai's 20.92°, 20.68°, 20.62°; θ90 = 39.10°,
  38.81°, 38.75° against 39.06°, 38.78°, 38.71°; each ± 0.02°;
- capture: 99.03 % ± 0.03 % of the injected mass crosses the virtual plate, against
  Cai's 98.98 %. Tutorial 05's real plate caught 98.99 %.

## The figure

- **`angular.png`.** For each sphere:
  - dṁ/dΩ against θ, SPARTA as points with 2-SE bars, Cai as 1° stairs;
  - beneath it, the fraction of the flow inside θ, with θ50 and θ90 marked.

  The three spheres show nearly the same distribution: a collisionless plume from a
  0.2 m disk looks almost like a point source from 1 m out. Near the axis, dṁ/dΩ
  grows by about 3 % from 1 m to 4 m, as the disk's finite size fades.

## Try this

- **Delete the `global surfmax 1000` line** and rerun. SPARTA stops while reading the
  first sphere: `Too many surfs in one cell - set global surfmax`. Restore it.
- **Turn the 1 m sphere's counting copy around.** Add `invert` to its line:

      read_surf          sphere1m_outward.surf transparent invert clip group probes

  `invert` reverses every element's normal, so both copies of the 1 m sphere now face
  away from the exit. A molecule leaving the exit arrives on the back of both, and
  neither counts it. Rerun and check:
  - the R = 1 m outward rate reads 0, no θ bin has crossings to compare, and θ50 and
    θ90 have nothing to interpolate (`nan`): those rows FAIL;
  - the inward row still reads 0, although the 1 m sphere now has two copies counting
    inward crossings. No molecule crosses a sphere inward, so there is nothing to count;
  - the 2 m and 4 m rows are unchanged. Each probe counts on its own.

  The check sorts elements by the way their normals face, not by file name, so
  renaming the files would change nothing. Remove `invert`.

## What this tutorial establishes

- **Established:**
  - transparent elements count crossings one way only, on the side their normals
    face: both reverse tallies are exactly zero;
  - SPARTA's plume carries Cai's mass flow through every sphere, spread over θ as Cai
    spreads it, with Cai's θ50 and θ90;
  - the fraction of the plume that crosses the virtual plate is Cai's, the same
    fraction that hits the real plate in tutorial 05.
- **Not established:**
  - collisional plumes: at lower Kn the gas scatters, the spread widens, and the
    inward tallies are no longer zero;
  - grid resolution, which only matters once there are collisions. Tutorial 07 adapts
    the grid by the study's rules and reruns 05 and 06 on it.
