# Paired wavelength controls for Group 451

Grammar 1890940 completed in 59 seconds on one CPU at redshift 99.
The [generator](../../tools/g451_wave_pair.py) evaluated a common
Fourier sum at the actual gas cell centres of levels 8 through 12.
Both controls use the [extended signed transfers](../qumond_z99_l13_transfer_1767533/)
and the original level 8 white noise. For $k_f=2\pi/L$ the cutoffs
are $8k_f$ and $32k_f$. The second adds wavelengths from 0.78125
up to, but excluding, 3.125 comoving Mpc/h. Neither control represents
the full spectrum. The Eulerian gas seed has no particle displacement
input. We used the separate velocity transfer and checked the sign
and amplitude of the Fourier divergence.

All 40 GRAFIC files passed a header and record check on readback.
The base-grid Fourier coefficients common to the two fields differ by
at most $4.62\times10^{-10}$ in relative norm across four components.
Out-of-band leakage is below $2.79\times10^{-8}$ of the in-band norm.
The two Fourier checks apply to the periodic base grid. The code
reads the finest grids at all 2,015 original parent locations. The
intermediate patches have no independent periodic spectrum.

## Gas in the original trace

The table gives rms differences after removing regional means.
Peculiar speeds are three-dimensional. The last columns give rms
values after removing a mean and a linear gradient per parent.

| Quantity | Density contrast | Speed (km/s) | Residual contrast | Residual speed (km/s) |
| --- | ---: | ---: | ---: | ---: |
| Saved zoom | 1.7692e-5 | 0.011213 | 3.1574e-9 | 3.4359e-6 |
| Added waves, extended table | 5.7031e-9 | 4.7804e-7 | 5.3784e-11 | 5.5194e-9 |
| Saved zoom minus original table through 32 | 2.0621e-9 | 1.8689e-6 | 3.6062e-10 | 2.0936e-7 |
| Rounding through 32, original table | 4.2010e-12 | 3.3641e-9 | 4.1990e-12 | 3.3624e-9 |

The saved zoom contains additional waves and uses a different spatial
solver. The third row combines both effects. Even the GRAFIC rounding
in the last column is comparable to the signal from the added waves.
A regional speed difference alone cannot identify the origin.

## Spectra at the original periodic resolution

In the band $8<|\mathbf j|\le32$, the recorded base velocity differs
from the direct prediction for the **same original table** by 34.57,
30.95 and 48.94 times the predicted norm along x, y and z. The density
difference is only 0.01382 times the expected norm. For the long
velocity waves the relative differences are below 0.00055. The large
ratios therefore concern a very weak part of the spectrum. They
require comparison with an unrefined box and with the spatial
distribution of the residual before inferring a dynamical bias.

The [report](control.json) stores mean squares per component and rms
values for the combined fields. The [hashes](grafic.sha256) identify
all generated files. The job removed each temporary file after the
readback and saved no snapshots. No hydrodynamic evolution or
lagRamses reader test took place. The original zoom files are unchanged.
