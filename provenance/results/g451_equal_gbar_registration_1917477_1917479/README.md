# Comparing G451 resolutions at the same baryonic acceleration

The four profiles supply adjacent pairs of resolved annuli in
their own stellar frames. We interpolate the native gravitational
acceleration and the acceleration inferred from rotation in
logarithmic space. Each sample lies inside the range of all three
baryonic source meshes in ΛCDM and QUMOND at both L12 and L13.
The four interpolated radii can differ.

At each shared baryonic acceleration we compute the QUMOND minus
ΛCDM difference in log acceleration. We subtract the L12
difference from the L13 difference. The reported ranges span
independent source mesh choices. The comparison includes changes
in spatial and mass resolution and the removal of small-scale
initial perturbations in L12. The table also identifies the
interval below the empirical acceleration scale on outward-declining
segments in all four profiles.

Grammar jobs 1917477 and 1917479 register the redshift-39 and
redshift-29 comparisons. Both depend on L12 registrar 1916930
and L13 planner 1917396. The source is revision
711d41d05e2143c1e601c8ea472d3c80d3cc57a5. Later registration
can advance the verified L12 redshift-29 checkpoint to the
selected shared L13 epoch. The continuation chooses common
intermediate outputs if the available wall time requires them.

Seventy-one regression tests passed. An analytic fixture recovered
a 0.15 dex change in the model contrast with four distinct
interpolated radii. The simulated scheduling check followed a
redshift-7 L12 restart and passed the four verified writer IDs to
the comparison. The [live scheduler record](live.psv) verifies the
registration. The code requires the evolved checkpoints to
measure a G451 galaxy.
