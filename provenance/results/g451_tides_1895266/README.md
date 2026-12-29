# How uniform is the exterior Newtonian field at G451?

At redshift 58.83 the exterior gas field in the QUMOND run varies by only
1.95 per cent of its mean magnitude across G451. The same variation is
92.5 per cent of the rms variation of the field from the interior gas.
A comparison with the mean alone can therefore hide a tide comparable
to the acceleration differences that drive internal motions.

[Tidal field figure](../g451_tideplot_1895275/tides.pdf) ·
[Site and radius comparison](../g451_tideplot_1895275/sensitivity.csv) ·
[All fits](tides.csv) · [Poisson checks](checks.csv) ·
[Field histories](../g451_env_1894990/README.md)

## Residuals at the last common epoch in this analysis

The first two columns give the rms residual of the exterior field divided
by the rms variation of the interior field. Both fields use the source
named in the row. The final column gives the fraction of the exterior
variance explained by the fitted tidal shear.

| Run and source at G451 | Uniform field | Uniform field plus shear | Fraction |
| --- | ---: | ---: | ---: |
| ΛCDM gas | 0.424 | 0.060 | 0.9798 |
| ΛCDM gas and CDM | 0.456 | 0.061 | 0.9819 |
| QUMOND gas | 0.925 | 0.037 | 0.9984 |

Grammar 1895266 used seven saved outputs and the same 256³ parent mesh
as the earlier field measurements. For the table, sources beyond eight
parent cells (19.35 proper kpc) define the exterior field. We fit the
gradient of acceleration with respect to proper position across 257
cell centres within four cells (9.67 proper kpc). We subtract the volume
mean and then the symmetric traceless part of the fitted gradient acting
on the displacement from the centre. The residual includes the trace,
the antisymmetric part and higher spatial orders. The internal rms also
uses a volume average after subtraction of its own mean.

Changing the source cut to four, eight and sixteen cells gives residual
ratios after subtraction of the shear of 0.065, 0.037 and 0.037 for
QUMOND gas. For ΛCDM gas they are 0.164, 0.060 and 0.041. Across six
sites, the gas median for the eight-cell cut falls from 2.064 to 0.065
in QUMOND and from 0.584 to 0.102 in ΛCDM. Grammar 1895275 tabulates
these comparisons. The six sites share one volume and were selected
from the ΛCDM realization. They cannot establish galaxy population
statistics. The later QUMOND output at redshift 48.98 gives 0.984
and 0.041 at G451 and has no paired ΛCDM output in this analysis.

These fields describe the Newtonian source in each run. The ratios
measure spatial variation on the parent mesh. They do not estimate
errors in the final nonlinear QUMOND force or the accuracy of the AMR
solution. No stellar disc or rotation curve enters the measurement.
Future comparisons should measure both the local field and its gradient
in each run before matching environments.
