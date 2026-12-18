# Refining diffuse gas around an evolved disc

Grammar job 1781665 compiled the cell loop from a5102c7e with bounds and
floating point checks. The 18 and 19 variable fixtures gave identical
counts. Job 1781648 gave the same results before a change to avoid an
array temporary. The fixtures supply a single active grid and a stub
mass criterion. They exercise the actual sub_userflag_fine routine,
including initialisation, late activation, level ceiling, overlap and a
pre-existing flag outside the disc. They do not advance gas or gravity.

For a 100 Mpc/h box with h=0.6736 at a=1, the test followed each sample
through levels 8 to 21. It used 720 azimuths, 22 radii from zero to 21 kpc
and heights of 0 and ±400 pc. The centre crosses two periodic seams in
projection. No sampled point lost an ancestor for either orientation.
The counts below assume the entire region already has level 14 coverage.

| Unit normal | New octs to L21 | New octs to L22 |
|---|---:|---:|
| (0,0,1) | 502438 | 3838942 |
| (2,3,6)/7 | 594943 | 4170378 |

Each oct replaces one leaf with eight. These estimates omit neighbour
buffers, other physics flags, holdback and the time needed to create
successive levels. Inclination changes the cost even at fixed radius.

For a short late-time interval, set rar_disc_level, rar_disc_center(1:3)
in fractional periodic coordinates, rar_disc_normal(1:3) as a unit
vector, rar_disc_radius_kpc and rar_disc_halfheight_kpc in proper kpc,
and rar_disc_start_a in REFINE_PARAMS. Omit all six to disable. The
test uses a=0.9 for activation. No production onset has been chosen.
An evolving mesh and multiple regrid calls are necessary. The selection
adds flags even outside r_refine. Check that the entire cylinder and
its buffers lie inside uncontaminated zoom material before use.

Measure each disc centre and angular momentum independently with the
same estimator. The centre and direction remain fixed during a segment.
Check drift and tilt against the margin around the comparison rings,
and update the selection between segments when needed. Confirm actual
leaf coverage, force convergence and memory on both evolved meshes
before interpreting rotation curves. The fixture does not test MPI,
namelist parsing, the cooling holdback or the composite gravity solver.
