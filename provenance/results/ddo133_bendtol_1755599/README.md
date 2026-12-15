# DDO 133 bend mismatch at finite speed tolerance

Grammar 1755599 (f5b83c2) used the P3 reference profiles with 1024 azimuths
from [1755580](../ddo133_bendmesh_1755580/README.md). At ten radii we
constrain the speed of the baryons plus a free spherical halo to lie
within a chosen distance of QUMOND. We minimize the largest absolute
difference among 20 broad signed bends in log10 acceleration.

| Speed allowance (km/s) | 125 pc (dex) | 62.5 pc (dex) | 31.25 pc (dex) |
| --- | --- | --- | --- |
| 0.5 | 0.015950–0.015951 | 0.020623–0.020625 | 0.021362–0.021363 |
| 1 | 0.012254–0.012757 | 0.015258–0.015703 | 0.015766–0.016192 |
| 2 | 0.006760–0.009396 | 0.009877–0.012422 | 0.010403–0.012918 |
| 4 | 0–0.013772 | 0–0.014458 | 0–0.014228 |

These bounds require nonnegative, radially nonincreasing shell densities.
The lower limit comes from a linear relaxation of the logarithm with a
secant and 17 tangents and a residual-adjusted dual bound. The upper
limit uses the actual log ratios of one feasible halo (witness.csv).
A tighter speed constraint also supplies a valid upper bound at a
looser constraint. The zero lower limit at 4 km/s leaves exact matching
unresolved by this relaxation. With nonnegative shells alone all three
profiles admit exact equality at the sampled radii.

The speed allowances are sensitivity tests. No measured velocities or
observational error model enter this calculation. The result depends on
the [centre and mass map](../ddo133_bendmaps_1755594/README.md) and
does not measure a preference between cosmological models.
