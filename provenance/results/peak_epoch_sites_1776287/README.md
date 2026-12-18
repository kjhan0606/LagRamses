# Overlap in the Newtonian acceleration of the gas at z near 49

Jobs 1776276 and 1776287 use the 28-step LCDM snapshot 1775998 and
the 621-step QUMOND snapshot 1774530 at a = 0.020007157295234.
We recompute the LCDM potential from the gas and displaced CDM using
cloud-in-cell deposition. The stored potential predates the final
gravity update. The native energy checks and six pilot values are
reproduced. We solve QUMOND from the evolved gas and verify the global
RMS against its final solver log.

Within each sphere we subtract the mean vector acceleration separately
for each field. The RMS of the remainder measures local differential
acceleration. The radial statistic averages the inward component over
all cells except the central one. Positive values indicate compression.
Neither statistic assumes a circular orbit. We evaluate the same
periodic positions selected at z = 99 in 1773452.

| Selection | Radius in cells | Median Q / LCDM total RMS | Opposite radial signs | Median gas RMS, Q / LCDM inputs (m/s²) |
|---|---:|---:|---:|---:|
| Baryon-only peaks | 2 | 0.0752 | 25 / 54 | 7.71e-14 / 8.51e-13 |
| LCDM peaks | 2 | 0.0406 | 6501 / 13610 | 6.81e-14 / 1.51e-12 |
| Random | 2 | 0.0752 | 3725 / 8192 | 6.85e-14 / 8.52e-13 |

For all three selections and both radii (2 and 4 cells), no same-site
pair of Newtonian gas RMS values agrees within 0.1 dex. If we allow
different positions, the largest possible one-to-one matches at that
tolerance number 0, 0 and 10 respectively at radius 2, and 0, 3 and 9
at radius 4. Sorting the two lists gives this maximum. When their
smallest entries cannot match, the smaller one has no feasible match.
Otherwise matching them first cannot reduce the count, since crossed
pairs can be uncrossed within the same tolerance.

The median total-to-gas ratios are similar even though the gas force
ranges barely overlap. The two backgrounds and initial transfer
functions differ. Neither the shared primordial phases nor the common
scale factor fixes the gas distribution. These measurements concern
one 100 Mpc/h box, with spatially correlated samples. They cannot
establish an RAR for galaxies or isolate the gravity law.

Grammar 1776297 repeated the comparison with seven LCDM steps in
place of 28 and the same QUMOND output. The first six columns of
support.tsv are byte-identical across all 18 rows. This tests the
counts, not the identities of the matches. The independent QUMOND
time-step check 1776298 depends on the 1242-step field analysis.
