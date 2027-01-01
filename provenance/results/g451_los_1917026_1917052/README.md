# Line-of-sight velocity structure in G451

The sky analysis now measures the velocity residual around the
fitted first harmonic. Each finite-beam projection also measures
the flux-weighted bulk dispersion inside sky pixels. It convolves
cool-hydrogen mass and the first two velocity moments separately.
The dispersion uses the convolved mean square minus the square
of the convolved mean. The comparison at the same baryonic
acceleration reports these diagnostics for the sightlines used
to fit rotation. The reported speeds are line-of-sight quantities.
The dispersion uses the bulk velocities and local Hubble term.

Grammar job [1917026](los-replay.json) ran for 73 seconds and used
0.72 GiB peak task memory. It read the original G451 snapshots
at redshift 48.98211 in their archived gas-centre frames. There
were zero stars in both outputs. The previous rotation values and
fit statuses agreed exactly in the replay. In the ΛCDM output,
the 1.0 kpc beam yielded a median centroid residual of 1.80 km/s
and a median bulk line-of-sight dispersion of 106.72 km/s across
the 88 qualified annuli and views. The QUMOND output had zero
qualified fits at this epoch. The replay verifies the measurement
on pre-stellar gas. It provides no stellar-frame galaxy comparison.

Thirty-one regression tests passed. The analytic controls recover
the known first harmonic and measure a separate imposed second
harmonic. The Gaussian-beam fixture checks the velocity-moment
broadening against its analytic value.

The two primary L13 writers, 1915476 and 1915477, keep their
submissions. Planner [1917052](planner.job) waits on both and
uses the new projection source. The redshift-71, redshift-49
and redshift-39 resolution registrars [1917054](z71.job),
[1917056](z49.job) and [1917058](z39.job) keep their respective
L12 dependencies and follow planner 1917052. An initial
replacement reservation, 1917047, was withdrawn when Slurm
reported a dependency wait in place of the expected hold state.
We verified the four final replacement reservations before
cancelling their pending predecessors.
