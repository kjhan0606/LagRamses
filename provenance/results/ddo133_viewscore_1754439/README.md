# DDO 133 halo spacing and fixed-sky projection

Grammar job 1754378 used [revision 0d4851c](https://github.com/kjhan0606/LagRamses/tree/0d4851c9430e82665d3f953cefb2adfe4ef83a1e).
That job wrote the projection and audit files before stopping at
a halo index decoding error during ranking. Job 1754439 used
[revision 6919c4c](https://github.com/kjhan0606/LagRamses/tree/6919c4ca64ecc512e4ad126cc2682a77a07dc908)
to verify the pinned file hashes, correct the decoding, recompute
all ranks and check all 108 coarse minima against the previous results.
The [previous comparison](../ddo133_pairflow_1754317/README.md)
defines the annulus, force maps, two radial density profiles,
two boundary conditions and the 1st and 3rd velocity harmonics.
The calculation uses no measured velocities.

## Halo and viewing grids

The stellar mass assignment offset runs from −0.15 to +0.15 dex
in 0.075 dex increments. The concentration offset runs from −0.11
to +0.11 dex in 0.055 dex increments. Each family now has 25 halo
assignments. The original nine form a subset. Each assignment uses
a fresh gas evolution. The [audit](products/audit.csv) indexes 204
histories at twelve times, including four QUMOND histories.

The reference geometry uses inclination 38.9 degrees and position
angle 20 degrees. The sky coordinates of 128 points on each reference
ring remain fixed. For each alternative orientation the calculation
deprojects those coordinates into the trial disc plane, bilinearly
samples the radial and total tangential velocity fields, projects
onto the line of sight and measures harmonics against the original
reference azimuths. A solid body rotation test checks the analytic
linear sky field. At the original orientation all 5472 previous
complex coefficient pairs must agree within 1e-10 km/s.

The [projected arrays](products/projected.npz) have axes of audit
index, viewing angle pair, harmonic order (1, 3) and ring radius.
The angles array contains offsets in inclination and position angle
in degrees. Both offsets take values 0 and ±2 degrees. These choices
provide a sensitivity test with a fixed intrinsic disc. The trial
orientations do not propagate through the sky photometry, inferred
mass distribution or gravity solver. No measured uncertainty or
probability prior attaches to these offsets.

## Reading the distances

Each [nearest alternative](products/nearest.csv) compares a QUMOND
source at the reference orientation with one halo at one orientation
shared across all six rings and both complex orders. Ages, smoothing
and boundaries may differ between source and alternative. The
[minimum table](products/minimum.csv) selects the closest pair
among four QUMOND gas choices at each source age.

Coarse and dense keep the reference viewing geometry. Inc and pa
vary one angle at a time on the dense halo grid. Free varies both
on the same grid. The search checks the expected ordering of
distances for these nested sets. Raw retains the full projection.
First_flat removes constant and log radius terms in each quadrature
of order one. Both_flat repeats the projection for order three.
All distances are Euclidean norms in km/s. The ideal pairwise σ90
assumes independent equal Gaussian errors per retained quadrature.
It excludes beam convolution, correlated errors and uncertainty
from fitting many alternatives.

## Results

The dense halo grid recovers the same raw minima as the coarse grid
at all twelve QUMOND ages for the reference view, to the precision
shown. The comparison below uses both halo families. Each column
allows its own nearest pair. The last column removes both radial
trends at all trial orientations.

| Myr | Coarse raw | Dense raw | Dense raw with viewing offsets | Both_flat with viewing offsets |
|---:|---:|---:|---:|---:|
| 60 | 3.379 | 3.379 | 3.262 | 0.447 |
| 80 | 3.515 | 3.515 | 3.299 | 0.503 |
| 120 | 2.872 | 2.872 | 2.689 | 0.315 |

For the 80 Myr source at index 7, the reference match is NFW
index 187 at 80 Myr with offsets (−0.15, 0) dex. Changing only
inclination gives 3.432 km/s and changing only position angle gives
3.408 km/s. Varying both selects NFW index 714 at 70 Myr with
offsets (0, +0.055) dex and viewing shifts (−2, +2) degrees.
This combination requires the finer concentration grid.

With both angles free, the raw minimum ranges from 2.618 to
3.323 km/s across sampled ages. The closest halo uses the lower
inclination limit at every age. Several reference fits also touch
a halo offset limit. Extending the physically supported ranges,
propagating the geometry into the source maps and varying the
orientation continuously could change these distances. The finite
grid gives no lower bound on separation over that wider family.
