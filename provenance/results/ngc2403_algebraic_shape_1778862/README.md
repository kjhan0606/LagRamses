# NGC 2403 and the radial acceleration relation

Grammar 1778862 used the [FR02 periodic fields](../ngc2403_table2_1751183/)
in a 256 kpc box. For each of 64 rings, the algebraic diagnostic A uses
the inward midplane baryonic acceleration g and a0 = 1.2e−10 m/s².
We verified A²/(A+a0) = g. Q denotes the 3D QUMOND solution and H
the photometrically assigned spherical NFW halo plus the baryonic field.
These fields do not describe a live cosmological halo.

On the 62.5 pc grid, Q minus A in circular speed spans −4.94 to +1.31
km/s for stellar M/L 0.5, and −4.80 to +1.17 km/s for M/L 0.7.
Both largest absolute differences occur at 1.16 kpc. The maximum change
in the difference from the 125 pc grid is below 0.12 km/s for both
mass models. This isolates one mesh change at fixed box size.

The shape distance D is the norm of the difference in log acceleration
after whitening and removing a power law over the full radial range or
within each interval. We reproduced the [270 baseline scenarios](../ngc2403_mesh_shape_1751698/)
on each mesh. We also verified the squared norm identity for Q−H =
(Q−A) + (A−H) in each set of shape coordinates.

| M/L | Interval width | D(Q,A) | Cases with D(Q,H) > D(A,H) |
|---|---|---:|---:|
| 0.5 | Full | 3.00–3.74 | 26/27 |
| 0.5 | 2 kpc | 0.47–1.03 | 45/54 |
| 0.5 | 4 kpc | 0.62–1.20 | 45/54 |
| 0.7 | Full | 2.02–2.38 | 18/27 |
| 0.7 | 2 kpc | 0.41–0.88 | 36/54 |
| 0.7 | 4 kpc | 0.53–1.00 | 36/54 |

Each row uses the finer grid. Counts span nine halo choices, three
covariance assumptions and two bin origins for local measurements.
The cases reuse the same galaxy. Their frequency has no probability
interpretation. A larger distance measures separation between predictions.
The pilot data have large residuals under each prescription, so the
distances cannot establish observational preference or a detection.
