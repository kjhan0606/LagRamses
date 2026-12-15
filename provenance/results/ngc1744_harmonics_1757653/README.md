# NGC 1744 projected harmonics on a common mask

Grammar 1757653 used [the frozen estimator](../../tools/ngc1744_harmonics.py) at a729381d with the [24 resolved stellar configurations](../ngc1744_sky_1751511/README.md) and [H I intensity](../ngc1744_disc_1751472/README.md). No measured line velocities entered. The three predictions use the QUMOND force plane, Newtonian baryons plus the nominal spherical NFW halo, and the empirical scalar RAR applied to the inward baryonic acceleration. The gas follows a cold circular-speed proxy. Streamlines need not be circular in the actual non-axisymmetric field.

We transfer the fine H I intensities to the r10_t00 beam, discarding any sightline with missing flux coverage or undefined speed at any contributing emitter within the five-sigma kernel in any of the 72 predictions. Require the opposite direction as well. Fit a constant and harmonics one through three with equal angular weights at the surviving directions. Retain rings with at least 48 of 64 samples and design condition number at most five. The [coverage table](products/coverage.csv) preserves the mask. These criteria address angular sampling only. They do not ensure radial independence, equal baryonic acceleration or force convergence.

For each comparison fit a constant and linear trend in physical radius to ln(C1_Q/C1_control). Multiply the control C1 by the exponential of this fit and keep the residual in km/s. The script checks that the log residual equals the projection onto the row space of the second differences with unequal spacing. The third harmonic stays in the original projected velocity units. Integrating over uniform azimuth gives half the mean squared coefficient difference for each sine or cosine. Orthogonality then adds the squared RMS contributions. This identity measures template differences and cannot establish incremental classification power with noise. Neither the ring spacing nor the sky variants represent independent measurements.

## Conditional forecast

Six rings at 5.41 to 9.02 kpc retain all 64 directions. All seven inner rings fail. The [fits](products/fits.csv) yield the following median LOS RMS gaps in km/s, comparing QUMOND with each control. Paired uses the same stellar configuration for both fields. Crossed permits all 576 pairs, including the 24 matched pairs.

| Control | Maps | Original C1 | Detrended C1 | Third | Detrended C1 plus third |
|---|---|---:|---:|---:|---:|
| NFW | Paired | 2.337 | 0.215 | 0.675 | 0.710 |
| NFW | Crossed | 2.349 | 0.219 | 0.687 | 0.718 |
| Empirical | Paired | 3.916 | 0.074 | 0.290 | 0.300 |
| Empirical | Crossed | 3.916 | 0.092 | 0.312 | 0.326 |

The minimum crossed shape gaps are 0.100 and 0.010 km/s respectively. The third harmonic dominates the residual template distance for both controls across all tested pairs. The medians summarize each column separately. A common field rescaling could change the third harmonic too. Test that sensitivity and noncircular flows before interpreting the signal. This object was previously used for static forecasts and failed the opposing-ray acceleration criterion. It is a transfer check outside DDO 133, not a new confirmatory sample.

[All gaps](products/gaps.csv) · [Extrema and medians](summary.txt)
