# A common sampling plane for the G451 gas at redshift 58.832

The [paired outputs](../g451_pair_update_1899844/measurements.json) give
gas velocities and radial forces at two locations, the density maximum
in the fully covered region of each simulation. At each location the
two models define their own axes from the angular momentum of gas within
2 proper kpc. A difference in radial acceleration can therefore depend
on which directions the rings sample.

[The comparison](../../tools/g451_same_plane.py) uses the ΛCDM axis at
each location because the [native ΛCDM replay](../g451_force_clock_pair_1900233/)
measured the refreshed forces on precisely those circles. It checks
the archived centres, axes and radii against that replay. The code
reads the QUMOND field at step 480, checks its source generation and
reproduces the original QUMOND rings before it compares the two planes.
Each velocity is relative to the local gas bulk velocity of its own
model. The two simulations share an expansion factor and differ in
elapsed time, matter content and initial gas perturbations.

We report the signed peculiar acceleration and the relative acceleration
at proper separation separately. The latter includes the homogeneous
term from each background. The radial velocity includes the Hubble flow.
The analysis separates the effect of refreshing the ΛCDM force from
the effect of changing the QUMOND plane. It flags circles smaller than
twice the largest sampled cell width in either model and circles that
intersect the central cell. Neither simulation has stars at this epoch.
The inferred speed from a positive inward force does not establish
circular motion or a stellar RAR.

Grammar accepted [job 1919689](registration.json) with revision
`209d8b56cfea894a8e0ba7128745f736d88359cb`. The spooled script
matched the submitted copy. Two CPUs check the existing checkpoints
in parallel. The [job](../../tools/g451_same_plane.sbatch) requests
3 GiB for ten minutes and writes no new snapshot or backup. The job
was waiting for priority at registration.
