# Gas torque with the shorter QUMOND time step

Grammar 1776869 stopped when the same LCDM gas passed through the
QUMOND solver gave a different torque in 50 of 65586 components for
the first kernel. The QUMOND snapshot times differ in the last digits.
Their code values of a0 differ by about 1.9e−13 fractionally.

Grammar 1778459 repeated the crossed calculation with the original
a0 as a control and with the actual snapshot a0 for the results. The
control passed the original per-component test at both widths with
no change of tolerances. Varying only a0 reproduced the 50 mismatches
and gave 113 at the second width. The relative norms of the changes
were 1.92e−13 and 2.48e−13. The independent [fixed-source table](../peak_fixed_source_1776481/cross.tsv)
agrees byte for byte with cross.tsv.

At 8192 random positions halving the time step changed the QUMOND
specific torque direction by a median of 0.000321 and 0.000211 degrees
for the two kernels. The 95th percentiles were 0.00934 and 0.00363
degrees. The [symmetric decomposition](../peak_torque_1776848/)
gives gas projections of 0.808 and 0.805. Changing gravity at fixed
LCDM gas gives projections of 0.384 and 0.390, while changing it at
fixed QUMOND gas gives 0.000091 and 0.000102. The split includes gas
weighting and depends on the path. It cannot establish causal shares
of a galaxy's angular momentum. The uniform cells span 11.58 kpc
at this early epoch.
