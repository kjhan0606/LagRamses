# DDO 133 projected rotation and noncircular motions

Grammar job 1754317 ran [revision 7f7cdd3](https://github.com/kjhan0606/LagRamses/tree/7f7cdd35cc1786492d90326335a4f0a82fcc65f4).
The [third harmonic analysis](../ddo133_age_1754249/README.md)
defines the fixed forces, two gas profiles, two boundaries and
18 spherical halo assignments. This calculation repeats all 76
histories through 120 Myr at the same time step. The [audit](products/audit.csv)
indexes the resulting 912 sampled states. The test requires agreement
with all 5472 previous complex third harmonics to 1e-10 km/s.

## Observables

The line of sight velocity includes the equilibrium speed V supported
by rotation and the gas pressure gradient, together with radial and
tangential perturbations u and w. For inclination i,

    v_los = sin(i) [u sin φ + (V+w) cos φ].
    C_m = 2 mean(v_los exp(−i m φ)).

The [ring table](products/rings.csv) gives C1 and C3 at 110 to 165 arcsec.
An independent projection checks that restoring V adds V sin(i) to
C1 and leaves C3 unchanged. Rotation uses the real part of C1, which
includes streaming. First and third use both quadratures. Joint uses
both complex orders with the same age and halo assignment for both
orders within each model. Each model can select its own gas profile,
boundary and age. No observed velocity data enter the test.

Raw retains the full coefficients. Detrend_first removes a constant
and a slope in log radius independently from both quadratures of C1.
Detrend_both applies the same projection to each order. This tests
the role of broad radial trends. It does not model a warp or provide
a physical prior on inclination.

The [nearest alternatives](products/nearest.csv) and [summary](products/summary.csv)
report Euclidean distances in km/s. Source and match index the audit.
The Q rows minimize over the sampled halo alternatives. H rows reverse
the search. The first and third columns refer to the same selected pair.
Separate minima can involve different pairs. In the joint statistic
the squared distance equals the sum of both squared distances.
The ideal pairwise σ90 benchmark assumes independent Gaussian errors
of equal variance per quadrature, as in the earlier analysis. Beam
convolution, brightness weighting, correlated errors, continuous
halo parameters and uncertain geometry could change the results.
A large separation on this finite grid is insufficient to infer
observational distinguishability.

## Results

The following minima run over four QUMOND gas choices at each
indicated time and all sampled halo choices and times. Each column
allows a new closest pair. Units are km/s.

| Myr | Rotation | First | Third | Joint | Joint after removing C1 trend | Joint after removing both trends |
|---:|---:|---:|---:|---:|---:|---:|
| 60 | 2.106 | 2.391 | 1.963 | 3.379 | 2.017 | 0.458 |
| 80 | 2.171 | 2.550 | 2.154 | 3.515 | 2.176 | 0.513 |
| 120 | 1.668 | 2.188 | 1.605 | 2.872 | 1.681 | 0.319 |

At 80 Myr the raw joint minimum pairs QUMOND state 7 with NFW
state 139 at the same age. Their first and third differences are
2.561 and 2.408 km/s. The raw third harmonic alone selects DC14
state 574 at 110 Myr. Removing both trends selects NFW state 475
at 80 Myr. The projection changes which halo is most competitive.

Across the twelve QUMOND ages, the minimum raw joint distance at
each age ranges from 2.765 to 3.515 km/s. The corresponding ideal
pairwise precision thresholds span 1.079 to 1.371 km/s. Removing
both trends gives 0.319 to 0.513 km/s and thresholds of 0.124 to
0.200 km/s. Much of the gain depends on retaining the broad rotation
trend. The discrete halo grid could exaggerate that gain. Several
closest pairs use a limiting offset. Further checks should resolve
halo parameter spacing and projection uncertainties before assigning
observational significance to these separations.
