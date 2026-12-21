# Does a refinement boundary affect acceleration differences in a live zoom?

This is a post-processing test of the earlier l_PP cosmological pilot.
We use the first stored output at a = 0.01007596192292711. The
[QUMOND and Newtonian comparison](results/peak_cut13_compare_1778168/summary.json)
and [ΛCDM control](results/peak_cut13_filter_1778205/summary.json)
already tested a central region. Here we compare positions near the
actual edge of the finest patch. No new snapshots are requested.

Use the paired L13 and L14 realizations of each model. Q denotes
the baryon-only QUMOND experiment, N its Newtonian baryon-only
control, and L the ΛCDM calculation with particles. The first two
share the baryon-only GR transfer and Λ background. They do not
represent a relativistic MOND theory. Do not mix this hierarchy
with the newer nested zoom.

For each parent under the L14 patch, average the eight stored
accelerations by volume. Outside that patch use the native L13
leaf acceleration. Compare to the run that ends at L13 on the
same lattice. Check all octets, positions, expansion factors and
the previous central L13 versus L14 comparison before interpreting
the edge. Count lost neighbours. Keep all positions with both forces
in both runs. Report any differences in the masks.

Define the acceleration increment as the vector on the positive
side of a face minus the one on the negative side, with separation
one L13 cell. This cancels uniform acceleration. Group faces by
whether they cross the L14 mask, touch the first interior layer,
or are farther inside. Count depth by face neighbours to the nearest
unrefined L13 cell. Compare to exterior pairs touching the interface.
Use the ratio of rms change to the rms increment of the finer run,
also report both dimensional values and the changes parallel and
perpendicular to the face normal. Check longer separations of two,
four and eight cells using the whole line segment. Use separately
the exact same central 48³ cells as the prior zero-width filter.

The two runs may contain different short waves, density evolution,
particle discreteness, integrator steps and mesh operations. A large
localized change does not by itself measure solver truncation error.
The experiment tests a young expanding region before disc formation.
No galaxy rotation curve or force convergence at z = 0 follows from it.
