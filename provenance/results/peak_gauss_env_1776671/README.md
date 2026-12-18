# Coherent Newtonian gas field and the fixed-gas comparison

Grammar 1776671 uses the same z ~ 49 LCDM snapshot and the common inward
l subset from 1776646. We require positive gas monopoles at radii two and
four L8 cells for log matching. At each radius the gas acceleration comes
from a Gaussian of sigma 1.5 cells. The independent FFT convolution
reproduces the direct gas integral from 1776618 at l_PP.

We define the environment by the magnitude of the Gaussian-filtered
Newtonian gas acceleration vector (width 8 or 12 cells). This includes
some local contribution. We match peaks from the upper and lower thirds
within each box octant by the maximum absolute difference in log10 gas
acceleration across the two radii. We take the nearest available pairs
first without replacement. The two tolerances are in dex. The peak
samples across widths and tolerances overlap.

In environment.json the high and low arrays list medians by smoothing
sigma (1, 1.5, 2 cells). Columns are the inner multiplicative scale on
LCDM, outer relative L2 error and signed residual at four cells in m/s^2.
The paired array gives the median of within-pair differences (high minus
low). The primary comparison uses sigma 1.5, matching both gas inputs.
summary.json and total.tsv describe the single pilot regression only.

At width 8 and tolerance 0.01 dex, the 2399 pairs have a median
field ratio of 2.66. At sigma 1.5 the high and low median scales are
0.502 and 0.751, with paired difference -0.248. Median outer errors
are 1.80% and 1.92%. The paired outer error changes sign among octants.
At width 12 the 2330 pairs give a scale difference of -0.227.
Both settings at tolerance 0.025 give similar scale differences
(-0.248 and -0.228). The environmental association is strongest in
the fitted amplitude. The comparison alone does not separate changes
in the QUMOND force from changes in the CDM mass distribution.

These associations share a periodic realization. Matching gas monopoles
leaves halo structure, local tides and higher multipoles uncontrolled.
No independent external field was imposed in this analysis.
