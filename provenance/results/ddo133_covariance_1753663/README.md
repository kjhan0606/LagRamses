# Conditional error correlation and third harmonic response in DDO 133

Grammar job 1753663 used [revision 4255cdb](https://github.com/kjhan0606/LagRamses/tree/4255cdb80e6eeaeaffdeae79f9be26e79b22b6a2).
We kept all observed velocities sealed. Inputs comprise the positive
robust H I intensity image, the two restoring beam covariances,
the [synthetic speeds](../ddo133_velocity_1753559/README.md),
and the [six-ring baseline](../ddo133_contrast_1753646/README.md).

## Error model

Let T map line of sight velocities at the emitting pixels to six
deprojected first cosine coefficients. The rows combine the Gaussian
beam, brightness weighting, local normalization, and azimuthal fit.
Independent pixel errors of common variance give a covariance
proportional to T times its transpose. The scale column of
[kernels.csv](products/kernels.csv) contains each row norm. Dividing
by the outer product of the norms gives the six by six correlation
matrix C in the rho columns for each centre, angle, and beam.

We compare covariance s² C with s² I at the same marginal standard
deviation s in km/s on each ring. We use only the correlation
pattern from the pixel model. Actual cube fitting, channel correlations,
pressure corrections, and uncertain inclination can all change the
covariance. The calculation does not measure instrumental noise.

## Velocity components and optimization

The two interior tangential speeds each vary within ±5 km/s.
We add sin(i) times [a cos(3 phi) + b sin(3 phi)] to the projected
QUMOND field before convolution. The coefficients are constant over
the emitting disc and have separate bounds of 0, 1, 5, or 10 km/s.
The resulting amplitude can reach the bound times the square root
of two. A nonuniform tracer and the beam can mix the third harmonic
into the fitted first coefficient. The test covers one class of
noncircular motions and gives no estimate of gas streaming in DDO 133.

For each pair we whiten the speed difference and response vectors
using the Cholesky factor of C or I. We project away a fitted
constant and slope in log radius. We then solve the bounded linear
least squares problem on every face, including the interior.
A synthetic test compares the residual with a direct SciPy fit of
all six coefficients. With independent errors and no third harmonic,
all 18 minima reproduce the prior five km/s results within 1e-11 km/s.
Recomputed interior response coefficients must also agree with
the archived weights.

[summary.csv](products/summary.csv) reports the minimum distance
over 432 matched pairs per family and the count below 1e-10 km/s.
For two fixed predictions with common Gaussian covariance and equal
prior probabilities the optimal recovery probability is Phi(d/(2s)).
The s90 column divides the minimum distance by twice the 90th
percentile of a standard normal. The closest pair sets a necessary
precision scale for uniform discrimination over the grid. Model
selection with unknown nuisance parameters can perform worse.
The median is descriptive and gives no population probability.

## Conditional results

At the P3 centre and position angle 0 degrees the predicted
correlation between 110 and 121 arcsec is 0.323 for the robust
beam and 0.666 for the natural beam. At equal marginal error,
a common component cancels from adjacent differences.

The table reports s90 in km/s on the 62.5 pc mesh for the natural
beam. Bounds apply separately to each third harmonic coefficient.
Both interior shifts remain free within ±5 km/s.

| Error structure | Bound (km/s) | NFW | DC14 |
| --- | ---: | ---: | ---: |
| Independent | 5 | 0.03760 | 0.02896 |
| Beam correlation | 0 | 0.05847 | 0.06473 |
| Beam correlation | 1 | 0.05745 | 0.06107 |
| Beam correlation | 5 | 0.05339 | 0.04736 |
| Beam correlation | 10 | 0.04844 | 0.03453 |

For a 5 km/s bound and beam correlations, the minimum
requires both third harmonic coefficients to reach
the allowed edges on the fine grid for the natural beam.
The base and wide grids give s90 of 0.05032 and 0.04986 km/s
for NFW and 0.04700 and 0.04670 km/s for DC14. No pair falls
below the numerical zero threshold on the tested grid. The
distances depend on the imposed bounds. Additional freedom in
radial structure or source geometry could change the minima.
These synthetic thresholds cannot establish an observational
preference between the gravity models.
