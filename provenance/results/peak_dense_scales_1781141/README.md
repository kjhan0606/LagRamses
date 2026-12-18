# Dense gas at several smoothing lengths in the pilot box

Grammar 1781141 repeated [1781110](../peak_epoch_overlap_1781110/)
at three quantiles and four Gaussian widths on the same 256³ grid.
At each epoch and width we rank the two fields separately. The
percentage divides the common cell count by the count in one field.
Widths are comoving. This changes the statistic at fixed resolution.

| Width (Mpc/h) | Top 1% at z = 99 | Top 5% at z = 48.982 | Top 1% at z = 48.982 | Top 0.1% at z = 48.982 |
|---:|---:|---:|---:|---:|
| 0 | 2.35% | 8.93% | 2.75% | 0.72% |
| 0.390625 | 3.74% | 11.63% | 4.30% | 1.40% |
| 0.78125 | 5.42% | 14.82% | 5.99% | 2.00% |
| 1.5625 | 8.87% | 21.07% | 10.11% | 0.55% |

For a one-cell width, 69273 of 167773 Q cells in the initial top
percentile are still there at the later epoch, compared with 137782
in LCDM. Of the 7206 common final locations, 2125 were initially in
both sets, 3961 only in LCDM, 417 only in Q and 703 in neither.
These are fixed positions. Gas can move through them.

The periodic cross-correlation counts overlap under all 16777216
integer translations of one mask. The final one-cell top percentile
gives a mean count of 1677.74 and a maximum of 8358. Only 3274 offsets
give at least the unshifted count. The code checks integer closure,
the exact sum over shifts and two direct intersections. Translations
preserve clustering but share cells. They are neither independent
cosmological realizations nor a test of the two gravitational laws.

The decline in overlap at the highest threshold and the dependence
on smoothing argue against using a single shared density threshold
to define zoom membership. Separate halo searches, followed by
tracing the Lagrangian regions, are still required. The fixed-solver
pilot and recalibrated repeats are Grammar 1781163 and 1781164.
