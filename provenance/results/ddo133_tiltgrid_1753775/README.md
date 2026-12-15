# Angular sampling and mesh sensitivity

Grammar job 1753775 used [revision b426950](https://github.com/kjhan0606/LagRamses/tree/b4269501647c36a36a05ffbb4980327359025477)
with the [extended projection grid](../ddo133_refine_1753766/README.md).
We reproduced the [coarse three-angle distances](../ddo133_tiltfit_1753755/README.md)
and inserted the two midpoints. The 432 pairs per family compare the
same source and halo offset across discretizations. The [summary](products/summary.csv)
counts pairs reaching 90 per cent optimal recovery after minimizing
over either shared or separate inclination nodes. The robust count
requires success in all four mesh and angle combinations.
The [paired table](products/pairs.csv) records every minimum distance.

With five angles and independent errors, halving cell size from
125 to 62.5 pc changes shared counts from 213 to 210 for NFW and
431 to 432 for DC14. Independent choices give 22 to 21 and 342 to
350. For independent inclinations 20 NFW and 342 DC14 pairs cross
the threshold on all grids. Mesh sensitivity remains near the
threshold. The comparison does not establish absolute force accuracy.
