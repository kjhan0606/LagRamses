# Common L14 acceleration differences

Grammar 1777574 tested the estimator with two shifted grids. One has
a missing cell. The fields have a known factor of two and a uniform
relative acceleration. The code recovered the input ratio and direction
cosine and counted exactly the same pairs as a direct path enumeration
for all nine cuts. This verifies the estimator on synthetic data.

Grammar 1777577 requests the measurement on the first matched zoom
snapshots. We use tagged L14 leaves common to both simulations. We
exclude L15 children and their parents. Consequently the measurement
does not describe the full high-resolution mass. A pair contributes
only if both endpoints and every intervening cell pass the cut. The
distance thresholds of 1, 3 and 6 remove zero, two or five layers next
to missing L14 leaves, respectively. Distance is measured independently
on each mesh before intersection. The tracer threshold applies along
the path but does not define the boundary distance.

For each positive Cartesian direction we take the vector difference
between accelerations at cells separated by 1, 4 or 16 cell widths.
We combine all directions with equal weight per pair. The ratio compares
the RMS vector increment in QUMOND with that in ΛCDM. The cosine uses
the dot product summed over the matched pairs. A uniform acceleration
cancels. Overlapping pairs are correlated and cannot serve as independent
galaxies. These early snapshots also differ in mass content and initial
transfer functions. This comparison alone cannot isolate the gravity law.
