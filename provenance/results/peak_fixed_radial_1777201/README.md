# Radial forces on the same gas at z = 48.98

Grammar 1777201 uses the gas from the 28-step LCDM parent 1775998.
[1777202](../peak_fixed_radial_1777202/) uses the seven-step parent 1774585.
The expansion factors agree to 2e-15. Both runs use the 343 centres and
two radial windows of [1776904](../peak_gravity_pair_1776904/).
The original LCDM table from 1776896 reproduced byte for byte at 28 steps.

The Newtonian calculation includes the particles and gas. The periodic
QUMOND solver uses only the same gas, with the mean removed. Both
calculations integrate the peculiar acceleration against the gradient
of the same window. We compare that estimate to the weighted integral
of the Poisson source. We also replace the deposited particles in the
LCDM source with a direct sum over particles. The QUMOND source includes
the effective density from the second field equation. The source and
force estimates share inputs and are correlated.

The columns in fixed.tsv after x, y, z and radius (all in grid cells)
give the gas monopole and the inward acceleration in m/s^2 for each
estimate. The log ratio columns in summary.json compare QUMOND with
LCDM using the two fluxes, the two sources, and the QUMOND source
against direct particles plus gas. Rows give the 10th, 50th and 90th
percentiles. We require all estimates and the gas term to be positive
before taking logarithms.

| Window radius (physical kpc) | Positive across methods | Median log ratio from flux (dex) | QUMOND lower in all methods |
|---|---:|---:|---:|
| 92.65 | 152/343 | -0.1700 | 134/152 |
| 185.29 | 167/343 | -0.1641 | 156/167 |

These are weighted peculiar accelerations in overlapping regions of
one periodic parent volume. The fixed gas comparison isolates the effect
of changing the force calculation and removing CDM together. It cannot
predict an evolved QUMOND gas distribution. The windows are much larger
than a galactic disc and give no measurement of a rotation curve or RAR.
