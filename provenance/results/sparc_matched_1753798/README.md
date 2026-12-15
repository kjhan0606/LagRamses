# SPARC sampling at matched baryonic acceleration

Grammar job 1753798 used [revision 9873295](https://github.com/kjhan0606/LagRamses/tree/9873295ca94eef0a6e9e835dfe83aa6902aba6a8).
The input columns are radius and the gas, disc, and bulge
contributions from the archived mass models. We excluded the
observed speed and speed error columns. Earlier project work used
SPARC kinematics. A candidate outside the three pilots therefore
does not automatically qualify as an independent validation target.

We reused the [pilot algorithm](../../tools/rar_pilot_equal_gbar.py)
for disjoint triplets of equal stride. The radius starts at 1 kpc,
each span lies between 0.5 and 4 kpc, and every baryonic circular
speed is at least 10 km/s. Disc M/L varies continuously from 0.3
to 0.7 and bulge M/L stays at 0.7. Each squared baryonic speed
is positive and affine in the common disc M/L, so the ratio of
central accelerations takes both extrema at the endpoints.

For a triplet let C denote the centre minus the interpolated log
baryonic acceleration at fixed log radius. Let p be the product
of adjacent log radius spacings. The statistic is twice the
difference between p_in C_out and p_out C_in divided by the sum
of the two spacing products. The six weights annihilate every
quadratic in log radius. At each of 128 subintervals in M/L we
bound each weighted log acceleration by both endpoint values.
Adding lower and upper bounds separately encloses the full
contrast. A positive floor certifies a fixed sign within the
prescription. A zero floor is inconclusive.

The [inventory](products/inventory.csv) gives one row per galaxy
and tolerance. We retain the largest guaranteed absolute contrast,
breaking ties by smaller worst mismatch. The [counts](products/summary.csv)
include the earlier nearby cuts of distance at most 15 Mpc,
inclination from 30 up to 70 degrees excluding 70, and quality
1 or 2. The three pilot exclusions are NGC 2403, NGC 7793,
and DDO 154. Distances and radii use Mpc and kpc respectively.
The minimum angular spacing includes the gap between triplets.
No cut on beam size or noise has been applied. The score measures
baryon structure alone. Model separation requires separate gravity calculations.

## Candidates for a resolution check

At 0.03 dex, 24 of 175 galaxies admit a matched pair and 22
admit a pair with a certified sign. Among 45 nearby galaxies
outside the pilots, 28 have eligible disjoint triplets and five
pass both tests. The [shortlist](products/shortlist.csv) retains
separate selections at every tolerance.

| Galaxy | Central radii (kpc) | Maximum mismatch (dex) | Absolute contrast floor (dex) | Minimum spacing (arcsec) |
| --- | --- | ---: | ---: | ---: |
| NGC 1003 | 23.67, 27.73 | 0.02763 | 0.03771 | 13.93 |
| NGC 2903 | 1.92, 3.20 | 0.00625 | 0.02800 | 10.00 |
| KK98-251 | 1.40, 2.46 | 0.01892 | 0.01753 | 5.16 |
| UGC 07524 | 1.38, 2.41 | 0.02878 | 0.01505 | 14.80 |
| UGC 00731 | 7.28, 10.00 | 0.00868 | 0.00717 | 14.85 |

At 0.01 dex the NGC 2903 and UGC 00731 pairs remain unchanged.
UGC 07524 admits a different pair at larger radii with a much
smaller floor. Use the same radii when comparing sensitivities.
The minimum spacing in the table is a radial separation converted
to angle before foreshortening. The beam, inclination, noncircular
motion, and prior exposure to velocities require separate checks.
