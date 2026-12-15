# Six-ring mixture separation for DDO 133

[Revision 03e9032](https://github.com/kjhan0606/LagRamses/tree/03e9032098862570b58f8de8aa61b9dfba32712a)
uses the [same discrete class priors and speed errors](../ddo133_mixture_1753925/README.md).
The calculation integrates the two densities without drawing mock
observations or reading the measured speeds. The target is the optimal
probability of correct classification under those priors. It equals
one half plus one quarter of the L1 distance between the two densities.

## Approximation and bounds

After whitening the six speeds, centre and rotate both prediction sets
together. Use the leading two principal axes of the pooled means with
equal class weight. Bin these axes with common width h. Integrate each
component over every rectangle by normal CDF differences. The class
mass difference in each bin is A. Using only these two coordinates gives
a lower bound of 0.5 plus a quarter of the sum of |A|.

Retain the other four coordinates continuously. Write B for the signed
sum of the residual mean vectors weighted by each component's bin
probability and prior within its class. The first-order expansion of
a translated unit Gaussian about zero gives a bin density difference
of the standard density times A + B dot z. Its L1 norm is the folded
normal expectation with location A and scale ||B||. The omitted
terms change recovery by at most phi(1)/2 times the sum of the two
class averages of squared residual mean length, by the translation
bound in the parent analysis. Here phi is the standard normal density.

Binning can only lower optimal recovery. To bound the loss, reconstruct
a continuous density by applying a triangular kernel of unit integral
and support ±h at each bin centre. This randomization cannot improve
on observing the bin. In one dimension its L1 discrepancy is at most
h²/4 times the L1 norm of the second derivative. Linear interpolation
of exact centre values costs at most h²/8 times this norm, from the
integral of the linear interpolation error kernel. Replacing centre
values by cell averages costs at most another h²/8 times the norm,
by integrating the Taylor remainder on the two half cells. The first
derivative cancels by symmetry. Both reconstruction operators on the
two axes contract L1, so their errors add. For each class and each
axis the second derivative norm is at most 4 phi(1). Including the
quarter factor for recovery gives phi(1) h² for both axes and classes.
Discarded bins beyond seven standard deviations of every component
add at most twice the one-sided Gaussian tail to the upper bound.
These are analytic approximation bounds evaluated in floating point.
They do not include uncertainty in the physical priors.

The [results](products/bounds.csv) intersect the parent bounds with
successive bounds at h = 0.10 and 0.05. Tests cover identical mixtures,
single Gaussian pairs and a shift solely in a residual coordinate.
The paired upper bound must agree with the parent to 1e-11.

## Grammar job 1753939

On the fine mesh at 38.9 degrees, independent ring errors give
78.68–78.90 per cent for QUMOND versus NFW and 97.76–97.98 per cent
for QUMOND versus DC14, rounded outwards. The 125 pc mesh with three
equally weighted orientations yields 76.87–77.06 and 95.75–95.96 per
cent respectively. These comparisons change mesh and angle sampling
together. The effect of inclination requires matching the meshes.
The reported accuracy uses the full six speeds and does not isolate
a local curvature signal.
