# Box dependence of the signed gas velocity covariance at z = 99

Grammar 1774352 used the signed baryon velocity transfer of each model.
We fixed the comoving cell size at 100/256 Mpc/h and restricted all
inputs to 0 < k ≤ 7.03717 h/Mpc. Here relative velocity means the vector
difference across a comoving separation of 1.5625 Mpc/h along one axis.
The report also includes 3.125 Mpc/h. Each correlation divides the
expected cross moment by the geometric mean of the two expected powers.

| Side (Mpc/h) | Q speed rms / reference | Q relative rms / reference | Speed r | Relative r |
| ---: | ---: | ---: | ---: | ---: |
| 25 | 0.00451 | 0.08063 | 0.64774 | 0.26785 |
| 50 | 0.06073 | 0.56733 | −0.69850 | −0.22505 |
| 100 | 0.07025 | 0.44066 | 0.57573 | 0.13383 |
| 200 | 0.25393 | 0.86338 | −0.32749 | −0.02296 |
| 400 | 0.38552 | 0.91200 | 0.15142 | −0.00211 |
| 800 | 0.73885 | 0.98891 | 0.28992 | 0.00036 |
| 1600 | 0.91608 | 0.99922 | 0.31053 | 0.00057 |
| 3200 | 0.97791 | 0.99996 | 0.31384 | 0.00058 |

The continuum reference integrates the same transfer functions from
1.1e-5 h/Mpc to the common upper cutoff. The Q and LCDM rms speeds are
28.254 and 69.347 km/s. Their rms differences across 1.5625 Mpc/h are
0.3563 and 17.243 km/s. The corresponding correlations are 0.31494 and
0.000584. We integrated the trace of the vector power. The angular
average for the difference is 2[1 − sin(kr)/(kr)]. Doubling the lower
cutoff changed the reference Q speed by 0.00015 km/s. The JSON records
the effect of halving the quadrature resolution.

For every discrete box we convolved the counts of squared integer
coordinates and weighted one axis by 4 sin²(k_x r/2) for differences.
Direct enumeration at 25, 50 and 100 Mpc/h reproduced the shell weights.
There is no continuum approximation to the high-frequency tail of these
sums. This extends the [smoothed single-model estimates](../peak_parent_volume_1772729/README.md)
to a common sharp cutoff and signed cross moments. Changing the box
changes the discrete set of wavelengths. Removing long waves inside a
fixed box is a different experiment.

The convergence of relative speeds does not establish convergence of
the absolute field or nonlinear QUMOND response. The large-scale modes
use the prescribed GR transfer in the baryon-only background. Their
interpretation requires a consistent relativistic theory. These are
initial statistics, not halo matches, resolved galaxies or an RAR.
