# Conditional circular-speed contrasts in WALLABY J100426−282638

Grammar 1778630 combined the [five-ring accelerations](../rar_p2_j100426_1778614/)
with the [DR1 halo prescription](../rar_p2_wallaby_nfw_1769197/).
No resolved velocities entered the calculation. The CMB-frame redshift
and a 300 km/s peculiar velocity dispersion give an angular diameter
distance of 20.87 Mpc with 16th and 84th percentiles 16.42 and 25.11 Mpc.
This is a conditional flow estimate. Group membership remains unknown.

We drew 4096 paired predictions per stellar prescription. Each pair
shares a distance and stellar mass. The NFW halo follows the stellar
mass proxy and abundance prior. We did not fit a halo to QUMOND.
The median QUMOND minus NFW speed changes sign between 75 and 105
arcsec for both prescriptions. The table reports medians of the rms
differences over radii in km/s for the 512³ grid spanning 32 beams.

| Stellar prescription | Rings | Full | After removing a quadratic |
|---|---:|---:|---:|
| Constant SFR | 5 | 13.74 | 0.95 |
| Formed mass | 5 | 15.07 | 1.03 |
| Constant SFR | Outer 4 | 12.61 | 0.82 |
| Formed mass | Outer 4 | 14.10 | 1.13 |

The projection keeps the two independent contrasts orthogonal to a
quadratic on five equally spaced rings, or one on the outer four.
We verified the projected norm using third differences and their full
covariance. Across all four force setups the five-ring median residual
ranges from 0.93 to 1.06 km/s. A quadratic absorbs real large-scale
model differences. This exercise isolates the smaller local signal.

## Mock classification from the projected speeds

For each model we integrate over an equal mixture of stellar prescriptions,
using the first 2048 draws of each. We add independent Gaussian errors
to the orthonormal contrasts of the remaining draws, equivalent to
equal independent errors per intrinsic speed. We choose the higher
likelihood with equal model weights. Each entry averages correct
classification rates for 2048 QUMOND and 2048 NFW mocks at fixed
generating stellar prescription. Rows reuse the same draws at each
noise scale. The known-pair calculations in shape.csv are separate.

| Assumed error per ring (km/s) | Constant SFR, 5 | Formed mass, 5 | Constant SFR, outer 4 | Formed mass, outer 4 |
|---:|---:|---:|---:|---:|
| 1 | 81.3% | 85.0% | 77.9% | 84.9% |
| 2 | 68.0% | 70.0% | 65.6% | 71.7% |
| 5 | 58.0% | 57.3% | 55.9% | 59.7% |

These are simulated circular speeds for one flagged target. The
assumed errors do not describe the survey. The experiment omits beam
smearing, channel response, pressure support, correlated errors,
external fields and stripping. Neither a halo drawn from this prior
nor the mock error model represents a full hydrodynamic zoom.
Quality flag 4 and the distance and identity checks remain open.
No inference about the observed galaxy or preference for a gravity
model follows from these mock success rates.
