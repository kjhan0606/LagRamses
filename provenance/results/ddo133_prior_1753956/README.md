# Unknown weights on the DDO 133 halo grid

[Analysis revision 5a01527](https://github.com/kjhan0606/LagRamses/tree/5a0152721138005f9c7d460e2e926909dacfedea)
tests each halo family separately on the fine mesh. It retains equal
class priors, uniform weights on the baryon configurations, and the
[six outer speed uncertainties](../ddo133_errors_1753697/README.md).
No observed speed enters.

A single vector of nine nonnegative weights summing to one applies at
every baryon configuration and inclination. It can correlate the two
offsets arbitrarily. Stellar offsets of −0.15, 0 and +0.15 dex refer
to stellar mass at fixed halo mass. At fixed observed stellar mass
the positive offset lowers the inferred halo mass. Concentration offsets
are −0.11, 0 and +0.11 dex. The grid is discrete. The bounds do not
cover other halo profiles, intermediate values or weights that depend
on the source configuration.

## Method

After whitening we project onto two common axes chosen from all
components with equal weight within each class. For each halo offset j
we integrate the class probability differences D[j,b] over bins b
of width 0.1 on both axes. Let r[b] lie between −1 and 1. Assign a
measurement to QUMOND with probability (1+r[b])/2, and toss a fair
coin outside the retained bins. For pure offset j the accuracy is
1/2 + sum_b D[j,b] r[b]/4. Its minimum over j guarantees this
accuracy for every mixture by linearity.

We minimize a smoothed L1 distance between the class distributions
over the weight simplex. At each smoothing scale the normalized
density difference gives a trial rule r and hence a valid lower
bound. Any feasible mixture gives an upper bound on the worst
optimal accuracy. We use the [six-dimensional integration](../ddo133_jointprob_1753939/README.md)
for this upper bound with the trial mixture that minimizes the binned
distance among the iterates. These inequalities do not require the
optimizer to locate the exact minimum.

The [summary](products/summary.csv) reports both bounds, the gap in
the binned problem and the original uniform comparison. The
[weights](products/weights.csv) are examples that make discrimination
difficult. They carry no observational probability estimate.
The tests check a known two-component cancellation and reproduce
the uniform-weight calculation before varying the weights.

## Grammar job 1753956

The earlier job 1753947 failed a uniform-weight check by 4.71e-8
when the weighted calculation recomputed the integration basis.
The revision holds the centre, axes and bin edges fixed across priors,
including offsets with zero weight. It passed the original tolerance of
1e-9 and additional analytic tests of nonuniform and zero weights.

At fixed inclination 38.9 degrees the worst recovery intervals in
per cent are rounded outwards below. The error correlations are
sensitivity assumptions.

| Adjacent correlation | NFW | DC14 |
| --- | ---: | ---: |
| 0 | 70.31–70.54 | 95.64–95.87 |
| 0.5 | 68.04–68.29 | 89.17–89.42 |
| 0.9 | 77.31–78.13 | 84.58–85.31 |

At zero correlation the NFW trial puts over 99 per cent on the
negative stellar offset at nominal concentration. The DC14 trial
favours that stellar offset with the highest concentration. At
correlation 0.5 the DC14 trial is enough to bring the optimal
accuracy below 90 per cent, even though the uniform prior gives
more than 94 per cent. The distinction uses full speed levels and
does not establish a curvature detection or a ranking on real data.
