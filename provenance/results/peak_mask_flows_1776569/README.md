# Initial gas fields in the l_PP zoom at z = 99

Grammar 1776569 compared the gas fields used by the two L14 readers. The
seven pairs of white noise hashes in ../peak_pilot_l14_1775743/products.sha256
match at L8 through L14. The LCDM birth mask and QUMOND reference map agree
cell by cell. The mask selects 30,114,000 cells. The ratio of gas masses
(QUMOND / LCDM) is 0.96883 because the same volume has different mean
density contrasts. Both models use the same present baryon density.

The analysis subtracts the volume average separately in each model.
The RMS density contrasts are 0.090225 (LCDM) and 0.00003442 (QUMOND).
The corresponding RMS peculiar speeds are 11.896 and 0.08495 km/s.
The normalized inner product of the velocity fields is 0.319. Even the
best nonnegative scalar multiple of the LCDM field leaves 94.79 percent
of the QUMOND RMS speed unexplained. Using velocity differences across
89,990,904 interior faces increases the relative residual to 99.59 percent.

This is a single selected patch. The cells are correlated. These values
are descriptive and provide no population significance. This pair tests
the joint effect of the adopted initial conditions, background, matter
content and gravity. To isolate the gravity response, compare the
Newtonian baryon control and QUMOND on identical gas inputs. Keep the
LCDM run with dark matter as the cosmological comparison. None of these
initial peculiar speeds measures an evolved rotation curve.
