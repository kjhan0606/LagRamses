# DDO 154 gas anisotropy at the quoted rotation and line width intervals

Grammar 1751382 completed in 13 s on grammar110 with one CPU and a peak
RSS of 131,924 KiB. The [runner](job.sbatch) pinned revision
5c50e340811cc9a6f196c3ab52d4a3608aebf4fe and checked both manifests
from [Grammar 1751317](../ddo154_balance_1751317/README.md).
The calculation reused the saved force moments and H I profiles.
No new force solve, snapshot, or backup was required.

## Result

We kept the squared-speed intervals at t = 1. At every radius we
allowed a separate nonnegative in-plane variance u. The same fitted
halo and gas motions must satisfy all 14 pressure windows and all
42 observed intervals within each optimization. The fitted halo has
spherical, nonnegative, nonincreasing density. The [envelopes](envelopes.csv)
take the smallest lower and largest upper limit on σ_R/σ_z across the
four grids at fixed gas height. The following endpoints round outwards.

| Height (kpc) | 120 arcsec | 270 arcsec |
| ---: | ---: | ---: |
| 0.20 | 1.307 to 1.964 | 2.323 to 3.539 |
| 0.65 | 0.405 to 0.712 | 0.825 to 1.348 |

The intervals at the two radii do not overlap for either height.
A common dispersion ratio across all radii therefore fails even for
a freely fitted spherical halo. A different halo may attain each
endpoint. A profile assembled from separate endpoints need not fit.
We chose the displayed pair after examining the seven window centres.
No significance calculation or independent galaxy test follows.
The constraints assume a steady layer, no radial flow or vertical
shear, equal in-plane variances, inclination 67.9 degrees, and a local
interpretation of the published line widths. The two alternative
heights change both the mass profile and the vertical equilibrium.
The comparison does not measure the dispersion tensor directly.

## Calculation and checks

For each endpoint divide the squared speeds x, radial variances u,
nonnegative ball coefficients a, and unity by the total vertical
variance Z_j at ring j. The equality Z_j / Z_j = 1 fixes the scale.
The baryonic vertical moment is positive. A homogeneous solution
with zero inverse scale would require zero rotation, radial variance,
and halo from the upper speed and width constraints. Such a solution
violates the normalization. Minimize each sign of u_j / Z_j separately.

The [solver](../../tools/ddo154_anisotropy.py) starts with a subset
of halo columns. Each trial yields a feasible upper bound on the
signed objective. For a lower bound, let η weight the pressure
equations and β weight the native squared rotation and projected
variance intervals. Let s = sin² i, c = cos² i, p = η M, and
q = c β_width − l e_j for a trial lower bound l. Enforce

    β_rotation ≥ p
    s β_width + sign e_j ≥ η P
    p R + q D ≥ 0
    p G_b + q Z_b ≥ max over the measurement box of β y.

Here R and D contain radial and vertical responses for every ball.
G_b and Z_b denote the baryon moments. Multiplying by the nonnegative
variables and substituting the pressure equations gives sign u_j ≥ l Z_j.
The solver adds restrictive columns until the numerical gap closes.
The endpoint check uses the original dimensional responses for all
balls. The two signs at 21 radii and eight settings give 336 checks.

The largest gap in the variance ratio was below 1.0e−6. The largest
residual in a pressure equation and largest measurement interval
overrun were below 1.5e−7 and 2.1e−7 km² s⁻², respectively.
See [bounds.csv](bounds.csv), [profiles.json](profiles.json), and
[analysis.log](analysis.log). Run `sha256sum -c results.sha256`
here. The original input manifest also covers the staged code and
tables in the run directory. The [figure script](../../tools/plot_ddo154_anisotropy.py)
reads only the verified envelope table.
