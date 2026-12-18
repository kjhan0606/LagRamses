# Radial sampling for a future z=0 comparison

Grammar 1781347 used the original three radii for each of the 43 galaxies
in the [exploratory SPARC screen](../sparc_baryon_feature_screen_20261203/).
Only radii and gas, disc and bulge contributions enter the calculation.
The code reproduces every tabulated contrast for disc mass-to-light ratios
0.3, 0.5 and 0.7 with the bulge fixed at 0.7. The observed rotation speeds
and errors do not enter. The 1161 rows match the table from 1781344, which
failed while serializing the summary counts.

We average the signed Newtonian baryonic acceleration over annuli of width
one, two or four cell widths, weighting by radius. We integrate piecewise
linear and shape-preserving cubic interpolants separately. We then subtract
the straight line in log radius and log acceleration through the outer
two samples from the central log acceleration. Each reported error is the
worst absolute change over both interpolants and all three stellar masses.
The fractional error divides each change by its own original absolute
contrast. The illustrative 10 percent and 0.01 dex criteria are separate.
The field within_01dex refers to 0.01 dex. The first passing level in
required.csv also passes at every finer level tested. A blank indicates
no qualifying level in the range sampled.

| Level | Cell width at z=0 (pc) | Covered | Within 10% | Within 0.01 dex |
|---|---:|---:|---:|---:|
| 19 | 283.2 | 29 | 8 | 19 |
| 20 | 141.6 | 29 | 24 | 29 |
| 21 | 70.8 | 29 | 28 | 29 |
| 22 | 35.4 | 29 | 29 | 29 |

The table uses two cell widths in a 100 Mpc/h box with h=0.6736.
The full annuli extend beyond the profile for 14 galaxies including
DDO 154. We exclude those cases without extrapolating or replacing the
selected radii. At level 21 the sole covered galaxy above 10 percent is
UGC 07866. NGC 2403 changes by 10.54 percent at level 20 and 4.97 percent
at level 21. NGC 7793 changes by 9.95 and 4.96 percent respectively.

For a spatial convergence test, compare the same physical regions at
levels 20, 21 and 22. Check actual leaf coverage, accelerations, and
common angular resolution before inferring a model difference. Level 14
corresponds to 9.06 kpc at z=0 and 90.6 pc at z=99. These windows estimate
only radial averaging of interpolated catalogue profiles. They omit beam
smearing, force discretization, particle sampling, feedback, and galaxy
formation. The interpolation cannot recover structures below the original
radial sampling. A level in this table is a planning scale and gives no
guarantee that an AMR solver can reach or resolve it.
