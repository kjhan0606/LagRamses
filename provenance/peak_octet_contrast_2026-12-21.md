# Local force differences in the two zoom volumes

The enlarged ΛCDM and Newtonian baryon runs reached a = 0.0100022282.
[ΛCDM](results/peak_tier_first_l_1800693/summary.json) initialized
79,708,700 CDM particles, including 51,603,968 at L14. The
[Newtonian control](results/peak_tier_first_n_1800695/summary.json)
used 75,596,823 leaf cells. The initial samples cover 770,560 sites
in each run after removing 35,496 extra ΛCDM buffer sites. The rms
peculiar accelerations over the expanded sample are 4.5330 × 10⁻¹¹
and 2.0333 × 10⁻¹³ m s⁻², respectively. The expanded sample spans
a different volume from the original spherical sample.

## Local comparison at fixed positions

The [overlap measurement](peak_ellipsoid_overlap_2026-12-21.md)
matches 17,568 original groups of eight adjacent L14 cells. In each
group subtract the mean acceleration separately for each model and
zoom. The remaining eight vectors describe relative acceleration
over 90.44 physical pc cell spacings at z = 99. Equal weights here
correspond to equal sampled volumes.

For each model pair, take the rms of their vector difference over
the eight cells in each geometry. Use the smaller of the two rms
values as the local separation. Report the measured change in the
difference vector, and separately the sum of the two individual
rms changes. The triangle inequality makes the sum an upper bound
on the change in the difference across these two realizations.
Report zero separations separately. Count the groups with summed
changes below the local separation, and those below one tenth of
it. These counts describe spatial variation in one realization.
They assign no statistical errors and cannot establish convergence
to an exact solution. In particular the ΛCDM input fluctuations
also change when the zoom changes. Compare QUMOND with Newtonian
gas to isolate the choice of gravity at fixed initial conditions
within each geometry. The [analysis](tools/peak_octet_contrast.py)
keeps the central seven parent cells and the original distance
bands identifiable. The calculation uses existing force samples.
