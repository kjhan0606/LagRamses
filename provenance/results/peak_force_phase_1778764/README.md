# Dependence of early LCDM acceleration on the grid origin

Grammar 1778764 fixed the evolved particles of each zoom separately.
We shifted the cloud-in-cell (CIC) grid by zero or half a spacing along
each axis. The 343 physical centres stayed fixed. We used the same
[compensated acceleration](../peak_cut13_localforce_1778547/) with
outer radius 1458 pc. The native origin reproduced every archived CIC
vector within the specified tolerance. The sum of the squared bias and
the variance across origins matched the mean squared error in each case.

Errors are vector norms over all sites relative to direct CDM summation
in the same catalogue. The last column compares the two mean vectors
relative to the norm of the L14 mean.

| Radius (pc) | L13 native | L13 mean | L14 native | L14 mean | L13 vs L14 after averaging |
|---:|---:|---:|---:|---:|---:|
| 365 | 17.00% | 10.06% | 7.86% | 2.88% | 10.49% |
| 729 | 13.50% | 6.69% | 5.54% | 1.38% | 6.91% |

Let T be the L13 minus L14 difference of the saved AMR field after
filtering, and X the corresponding native CIC difference minus the
eight-origin mean difference. X·T/(T·T) is 0.837 at 365 pc and 0.927
at 729 pc. These signed projections do not partition the variance.
Gas and the solver also enter T. Shifting the assignment grid after
evolution cannot correct forces already used to advance particles.

At z about 98.25, even the averaged difference exceeds the direct
particle difference (3.10% and 1.44%). Repeat at later epochs before
adopting any inner radius for rotation curves. The 343 centres sample
a single region.
