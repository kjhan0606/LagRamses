# DDO 154 gas rotation after 20 Myr

Grammar 1772613 compares native LLF runs 1768536_0 (NFW, 20.072 Myr)
and 1768536_1 (QUMOND, 20.025 Myr). The input H I and stellar profiles
and angular data have identical hashes. The gas starts with a separate
vertical structure and velocity field in each potential. The comparison
therefore measures the persistence of an initial difference. It does
not measure the growth of a difference from identical 3D initial states.

The [seven pilot rings](../ddo154_force_grid_1749741/profile.json) span
120 to 300 arcsec at 4.04 Mpc. The table gives the uncorrected observed
rotation speed and final mass-weighted azimuthal gas speeds in km/s.
The native estimator averages the full gas column in an annulus one
cell wide. No mock H I cube or beam convolution enters the comparison.

| Radius (kpc) | Observed | NFW | QUMOND | QUMOND minus NFW |
|---:|---:|---:|---:|---:|
| 2.35 | 33.92 | 33.65 | 29.10 | -4.54 |
| 2.94 | 38.35 | 36.44 | 33.73 | -2.71 |
| 3.53 | 43.02 | 37.92 | 37.38 | -0.54 |
| 4.11 | 44.89 | 38.64 | 41.17 | 2.53 |
| 4.70 | 46.08 | 36.63 | 42.26 | 5.63 |
| 5.29 | 45.96 | 35.41 | 42.89 | 7.48 |
| 5.88 | 45.26 | 35.11 | 43.89 | 8.78 |

At every selected radius each model changes by less than 0.43 km/s.
The sign of the difference reverses between 3.53 and 4.11 kpc both
initially and at the endpoint. Both models underpredict the speed near
3.53 kpc by more than 5 km/s. The bound on evolution applies only to
the seven rings. At 7.64 kpc the NFW speed rises from 7.42 to 22.90 km/s.

For each archived weight vector w the contrast between curves A and B
is the sum of w_i times 2 log10(A_i/B_i). For gas rotation, QUMOND
minus NFW changes from (0.02356, 0.01423) to (0.01633, 0.01481) dex.
The first contrast changes appreciably despite small individual speed
shifts. For the final midplane circular speeds from sqrt(R g_total),
the contrasts are (0.02052, 0.00929) dex. Against the pressure-corrected
observations, QUMOND has the smaller absolute residual in the first
contrast and NFW in the second. These overlapping contrasts cannot
establish a model preference. A longer evolution, resolution and
boundary checks, and independent data with observational modelling
are needed before interpreting the crossing as a gravity diagnostic.

[Ring data](rings.csv) use km/s for vc and cgs for accelerations.
[Summary](summary.json) separates rotation and circular speed.
The [runner](../../tools/ddo154_live_pair.sbatch) checks the input
tables against their native manifests. Directories 0 and 1 contain
compact records only. Run sha256sum -c results.sha256 here to check
the archived files. Native snapshots remain on Grammar.
