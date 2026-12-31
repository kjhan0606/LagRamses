# Can wavelength-dependent growth account for the gas response in G451?

At redshift 84.471 an isotropic filter accounts for much of the spatial variation in the difference between Newtonian gravity and QUMOND. It predicts far less of the variation among sites with similar initial densities and gas flows. We tested the [same two gas runs](../g451_fixed_n_1891724/README.md) that enter the [conditional measurement](../g451_translation_1898963/README.md). They share the initial gas fields and expansion history. Neither contains cold dark matter.

## What we fit

Let B(s) be the change in gas mass from redshift 99 to 84.471 for the initial 2,015-cell region translated by s. All positions use the same volume, so differences in volume-averaged density in units of the cosmic mean are proportional to B. For each squared lattice wavenumber we fit a single real multiplier to the Newtonian Fourier coefficients of B. We minimize the squared difference from the QUMOND coefficients over all directions on that shell, counting both members of each conjugate pair. We fit the spatial mean separately.

The fit uses all periodic positions and both final fields. It has 33,742 nonempty shells. It cannot rotate phases arbitrarily or assign different responses to different directions at a given wavelength. The [plan](plan.md) also specifies one multiplier for the entire box and a separate fit to the final mass.

## Two measurements with different denominators

Across the box, the ratio of mean squared residuals to the mean squared difference between the two centred B fields is 0.04486. A single multiplier gives 0.05042. The fundamental modes contribute 96.59 per cent of the QUMOND variance in B. They contribute only 0.82 per cent of the residual variance after fitting each wavelength.

Within the sample matched on initial density contrast and net mass inflow we measure f = B/M_initial. The table gives the 90th percentile minus the 10th percentile, denoted by W. The final column divides the rms of the residual by the standard deviation of f in QUMOND. The fit still uses the whole box.

| Tolerance | Positions | W of f in QUMOND | W after subtracting the fit | Width ratio | Normalized rms |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.10 | 612,014 | 6.713 × 10⁻⁵ | 5.896 × 10⁻⁵ | 0.878 | 0.898 |
| 0.05 | 302,137 | 6.429 × 10⁻⁵ | 5.851 × 10⁻⁵ | 0.910 | 0.906 |
| 0.01 | 56,771 | 6.456 × 10⁻⁵ | 5.929 × 10⁻⁵ | 0.918 | 0.909 |

At the primary tolerance of 0.05 the width ratios are 0.992 with one multiplier on B and 0.962 with wavelength-dependent multipliers on the final mass. The width ratio is descriptive. It cannot be subtracted from one to infer a fraction of variance explained. All [quantiles and residuals](response.json) and [long-wave coefficients](shells.csv) are available here.

## What remains open

Overlapping positions in one box share modes. A fit to the full box need not be optimal in this subset. The calculation tests one real isotropic multiplier per wavelength for one input field. Initial shear, several coupled fields, ordinary tides, nonlinear modes, finite resolution and the initial transfer can all affect the residuals. A causal interpretation needs a separate intervention. One test would rotate a spatially uniform external Newtonian field at fixed initial gas and tidal tensor, and compare the direction dependence of the mass change in both gravity laws. A claim about prediction would also require independent volumes.

Grammar job 1908041 stopped while checking the coordinates of the reference cells. Job 1908048 at revision `513370737084df42aa2de79a9b5d21c944d1fb88` supplied those coordinates and passed the [checks](tests.log) on the Fourier fit, the independent density measurements and all matched samples. It read the two existing outputs and wrote no hydro checkpoint. The [analysis source](g451_growth_filter.py) and [job](job.sbatch) give the exact estimator and file checks.
