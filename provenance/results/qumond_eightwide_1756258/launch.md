# Two-axis boundary displacement at fixed gas initial conditions

Grammar 1756258 uses ca58f5e and the d8827b5 executable with one CPU,
48 GiB and two hours. The effective file is
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_wide_from_1756061/l8/seed/effective.nml.
The script checks the namelist, executable, stellar tables, gas fields
and other masks against [1756061](../qumond_liveeight_1756061/failure.md).
The only modified initial file is the level 7 refinement mask. The
eight synchronized 0.05 updates have zero scheduled dumps and backups.
The namelist retains the original minmod slopes and no pressure fix.

The finest box moves from [126,146) cubed to [124,148) in x and y
while keeping [126,146) in z, in fine cell indices. This increases
the L8 grid count from 1000 to 1440. The dense initial block remains
[128,144) cubed. The inner dense faces are four cells from the x and y
mesh boundaries and two from the z boundaries. Changing the extended
grid can also change the force field and stochastic star formation.

Grammar 1756273 uses bed953e and runs after termination, including
physics rejection. The analysis requires all eight phase-zero ledgers
and reports completion status separately. It matches physical positions
inside the overlapping region. It partitions the dense shell into cells
touching x or y only, z only and both sets of faces. The remaining
cells are either interior or exterior. The 43 originally affected
positions are fixed by the baseline energy sign. This test diagnoses
sensitivity to moving the boundary in two directions. The z faces
are not an independent random control.
