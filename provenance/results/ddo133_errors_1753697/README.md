# DDO 133 discrimination at the published circular speed error scale

Grammar job 1753697 ran [revision 8e0e27c](https://github.com/kjhan0606/LagRamses/tree/8e0e27c9a63978c379a91369240d27074f084fca).
The code validates the checksum and header of the Iorio et al.
finalrot.zip archive. From the DDO 133 table the loader decodes
only the angular radius and err_Vc columns (zero-based 0 and 7).
The [six outer uncertainties](products/errors.csv) set a precision
scale. We used no measured speed values and performed no fit to
the observed rotation curve. Future tests should disclose access
to the errors and the exploratory choice of radii.

## Estimator and scope

[Iorio et al.](https://arxiv.org/html/1611.03865#S3) modelled the
spectral cube with instrumental resolution and propagated the
asymmetric drift correction into circular speed errors. We use the
[unblurred circular speeds](../ddo133_velocity_1753559/README.md)
from the mean force, with a halo assignment at each stellar mass.
We exclude the synthetic centroid kernels and interior velocity
perturbations. The published errors cannot calibrate the covariance
of a synthetic first moment.

The six marginal errors s enter a trial covariance with entries
s_i s_j rho^|i-j|. We test independence and two positive correlation
scenarios. No scenario estimates the true ring covariance. The
fixed profile of errors also applies to shifted geometries as a
sensitivity test. A changed geometry would require new measurements.

For each pair we whiten the speed difference and the nuisance
terms using the same Cholesky factor. The full metric retains all
six values. The offset metric removes a constant in km/s. The
shape metric also removes a slope versus log radius. The code
checks each distance against direct least squares and the
quadratic form with the inverse covariance.

For two fixed alternatives, equal priors and common Gaussian
noise, recovery probability is Phi(distance/2). The column
error_factor90 gives the factor multiplying every error to
reach 90 per cent recovery for the closest fixed pair. Counts and
medians describe a finite grid. The probabilities do not measure
posterior support for gravity laws.

[power.csv](products/power.csv) separates 108 matched pairs at
the Iorio centre and 0 degree orientation, 432 matched pairs
including all geometries, and 20,736 independent pairs. Source
IDs follow [the source list](../ddo133_response_1753579/products/sources.csv).
The last case includes different sky positions and tests sensitivity
to the input assumptions.

## Results

The published errors span 2.90 to 5.12 km/s at 110 to 165 arcsec.
The table gives the minimum and maximum predicted recovery across
432 matched pairs on the 62.5 pc grid for independent errors.
Each row uses the same trial noise for both members of a pair.

| Halo | Metric | Minimum (%) | Maximum (%) | Pairs reaching 90% |
| --- | --- | ---: | ---: | ---: |
| NFW | Full | 67.24 | 99.36 | 234 |
| NFW | Offset removed | 66.35 | 76.81 | 0 |
| NFW | Shape | 51.09 | 56.00 | 0 |
| DC14 | Full | 91.69 | >99.99 | 432 |
| DC14 | Offset removed | 53.75 | 69.27 | 0 |
| DC14 | Shape | 51.06 | 55.75 | 0 |

With adjacent correlation 0.5 the full counts fall to 94 for NFW
and 394 for DC14. At 0.9 the counts fall to 77 and 324. The shape
counts remain zero in both cases. Even the best shape separation
at correlation 0.9 gives only 62.63 per cent for NFW and 62.12
per cent for DC14.

The full speed comparison depends on absolute normalization.
Independent validation needs an external constraint on the
amplitude and its uncertainty, including inclination and halo
assignment. DDO 133 offers little leverage from the outer bends
alone under the tested error models. No result ranks the models
against the measured rotation curve.
