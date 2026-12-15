# Bounds on classification with unknown DDO 133 mass maps

[Analysis revision 9f81e09](https://github.com/kjhan0606/LagRamses/tree/9f81e09425108bcf21ee11d6be45bafe779f5b8d)
uses the six outer rings and the [published error scale](../ddo133_errors_1753697/README.md).
No observed speeds enter. For each halo family separately the two
hypotheses have equal prior probability. We assign equal weight to 48
baryon configurations and, for the halo, nine offsets per configuration.
Each angle node has equal weight in both classes. The single node is
38.9 degrees, and the three nodes include the endpoints at ±2 degrees.
These are discrete sensitivity priors. They are neither a measured
inclination distribution nor a calibrated halo population.

The errors are Gaussian with adjacent correlation rho and correlation
rho to the power of ring separation. We whiten the six speeds, then
optionally discard the direction of a constant velocity offset (offset)
or both that direction and a slope in log radius (shape). The shape
test uses four velocity components. It does not assume that errors
in log speed are Gaussian.

## Bounds for the optimal decision rule

For a lower bound we project onto the mean difference, the inverse
pooled covariance weighted mean difference, and the eigenvectors of
the covariance difference. On each axis we integrate every Gaussian
between adjacent bin edges and in both tails. Assigning each bin to
its more probable class gives a realizable classifier. We report the
best of those lower bounds.

Revealing the source, angle and offset index to a classifier gives
the paired upper bound. We draw a redundant offset index on the
QUMOND side. Conditional recovery for equal priors is Phi(d/2)
at whitened separation d. The upper bound averages those probabilities,
not the distances.

For a second upper bound approximate each class by a unit Gaussian
at its own mean. The linear term in the translation expansion
averages to zero. For a unit direction the L1 norm of the second
derivative of a unit Gaussian is E|Z²−1| = 4 phi(1) for standard
normal Z. Integrating the remainder gives at most 2 phi(1) times
the mean squared displacement per class. Equal-prior accuracy is
one half plus one quarter of the L1 distance. Thus the moment
column adds half phi(1) times the sum of both within-class traces
of component means to the mean-only accuracy. This loose bound
can exceed unity. We use the smaller of the paired and moment
bounds.

Tests include two single Gaussians, identical mixtures with permuted
labels and a symmetric variance difference. The single-angle runs
reproduce the earlier maximum recovery and 90 per cent counts for
each metric, mesh, halo and noise choice. The [table](products/bounds.csv)
gives bounds on the population accuracy under the specified priors,
without any sampling of mock observations.

## Grammar job 1753925

On the 62.5 pc mesh with independent errors and fixed inclination,
the optimal classification probability lies within these intervals
in per cent, rounded outwards.

| Comparison | Full | Offset removed | Shape |
| --- | ---: | ---: | ---: |
| QUMOND and NFW | 71.51–87.94 | 71.27–71.36 | 52.30–52.46 |
| QUMOND and DC14 | 97.75–99.33 | 62.35–62.51 | 52.41–52.56 |

For shape alone, even at adjacent correlation 0.9 the upper bound
on that mesh stays below 55.71 per cent for both halo families.
Strong full-speed separation for DC14 depends heavily on the
absolute speed level. These forecasts do not identify which gravity
model the observations favour.
