# QUMOND field comparisons at the stellar site

Grammar 1755882 uses 81f90c6 on the [three evolved meshes](../qumond_livepad_1755533/README.md).
At each even export from 0 to 16 we compare one fixed cube of side
1/16 box centred at (0.53125, 0.53125, 0.53125) and its eight equal
subcubes. These are the regions of the [stellar aperture test](../qumond_aperture_1755558/README.md).
The subcube indices run from 0 to 7 in increasing x, y, z octant
order with z changing fastest. The larger offset probe repeats the
[previous comparison](../qumond_livecheck_1755551/README.md) at both
endpoints. The stellar apertures are fixed in comoving coordinates.

For each run let C be the compiled acceleration averaged over the
aperture, P the uniform reference averaged first over each AMR leaf
and then over the aperture, and U the direct uniform average. All
three averages use the same volume, with the source density held
piecewise constant on each leaf. The checks require each parent
vector to equal the average of the eight child vectors. Export
clocks and gravity constants must match across runs.

The [vectors](vectors.csv) give field (C−P), averaging (P−U) and
total (C−U) discrepancies normalized by the norm of U. The shift
uses U at half the stated reference resolution. The [pairs](pairs.csv)
compare each new mesh to original L5. The change in C is the vector
sum of the change in C−P, the change in P−U and the change in U
from the realized source. The columns give norms divided by the
original reference norm. The scalar magnitudes need not add.

## Cancellation in the common cube

At the initial epoch the direct mean in the pool cancels to roundoff.
The pooled ratios in the raw tables and summary are ill-conditioned,
including the ratios of differences between runs. Use the vectors
and normalize by the RMS of the eight subcube vectors for that region.
The largest individual subcube discrepancy at epoch 6 is 32.90% for
original L5, 12.60% for extended L5 and 4.08% for nested L6. The
maximum reference change is below 0.90% there. These apertures
align with leaf faces so that averaging contributes negligibly at
subcube scale. This comparison holds for the synthetic source only.
