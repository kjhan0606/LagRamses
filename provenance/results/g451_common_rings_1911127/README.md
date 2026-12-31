# Gas motions in a common frame for the G451 solver comparison

The comparison samples six proper radii at each of two gas
density peaks. At each centre the angular momentum of the
original Lambda CDM HLLC gas defines one plane for all three
snapshots. Each run supplies a separate bulk velocity from
the same two-kpc aperture. The analysis records signed
azimuthal and radial velocities, velocity dispersion and
inward gravitational acceleration. The pressure and radial
momentum gradients require distinct AMR samples at adjacent
radii.

Grammar job 1911127 verified the calculation on the common
native snapshots at redshift 48.982113. The verification
reads the same Lambda CDM input twice, so every measured
solver contrast is zero. The new reference velocities and
accelerations reproduce the earlier independently stored
Lambda CDM profiles. The original QUMOND gas in the self-check
uses its archived settings. The test does not compare two
evolved Lambda CDM solvers. The magnitude of the mean
azimuthal velocity falls below the streaming criterion on
every sampled ring in the self-check.

Grammar job 1911145 repeats the analysis at redshift 39 when
both the original pair 1910332 and the matched LLF pair
1910387 have passed. The output gives the fixed-frame Lambda
CDM solver contrast and both Lambda CDM–QUMOND contrasts.
The pending analysis uses the same inputs as the original
comparison job 1910401.
