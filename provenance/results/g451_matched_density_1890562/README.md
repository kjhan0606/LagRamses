# How smooth is the gas inside the G451 parent cells?

The [common grid comparison](../g451_matched_density_1890450/README.md)
separates the variance between parent cells from the variance within
each parent. A smooth gradient across a parent can contribute to the
second term even if no gas clump is present.

We divided the density by the cosmic mean gas density of each run.
Within each of the same 2,014 parent cells, we subtracted the mean
and fitted a linear function of the three Cartesian coordinates. We
gave all 4,096 fine cells in each parent equal weight. The centred
coordinate vectors are mutually orthogonal on a complete cube.
The residual variance and the variance of the fitted gradient sum
to the original variance within parents. We report the rms residual
and the fraction of the within-parent variance left after subtraction.

| Redshift | ΛCDM residual rms | QUMOND residual rms | ΛCDM fraction | QUMOND fraction |
| ---: | ---: | ---: | ---: | ---: |
| 99 | 0.06928 | 3.157e-9 | 0.8411 | 6.293e-6 |
| 84.471 | 0.06536 | 2.501e-8 | 0.7662 | 1.174e-4 |
| 71.082 | 0.06869 | 3.144e-8 | 0.7161 | 2.599e-5 |
| 58.832 | 0.07436 | 4.917e-8 | 0.6683 | 9.092e-6 |
| 48.982 | pending | 1.247e-7 | pending | 1.144e-5 |

At redshift 58.832 a linear gradient accounts for nearly all of the
variance within a parent in QUMOND. Only 0.00091 per cent remains,
compared with 66.8 per cent in ΛCDM. The denominator in each case is
the variance *within* parents, after subtracting a separate mean in
each cube. A contrast of similar magnitude was present at redshift 99,
before the nonlinear gravity solvers began to advance the gas.

The initial fields therefore provide a direct alternative explanation
for the lack of small scale density structure in the QUMOND zoom.
The two runs differ in transfer functions, expansion and matter content
as well as gravity. We have no resolution or roundoff bound on the small
residual in QUMOND. The change in the residual cannot by itself measure
the production of short wavelength modes by modified gravity.

The fit measures departures from a local linear density profile.
Curvature in a smooth field can contribute to the residual. A nonzero
value alone does not demonstrate gravitational collapse. Each sample
uses fixed comoving positions selected in ΛCDM. The measured fractions
cannot establish a formation rate or an abundance of galaxies.

The [estimator](https://github.com/kjhan0606/LagRamses/blob/580be3adf515d86d2f5539f92f5a2af986e68bf0/provenance/tools/g451_matched_density.py)
first checked a synthetic mixture of linear gradients and quadratic
terms. Grammar job 1890562 ran for 125 seconds on one CPU and reproduced all earlier measurements exactly
before writing [the extended table](matched.json). The original and
extended analyses use the same input fields. Run `sha256sum -c artifacts.sha256` for the compact files.
