# How much third-harmonic separation survives weak halo distortions?

Grammar 1753977 used 62.5 pc fields and the same 1602 baseline weak settings for each beam and halo family as the [spherical calculation](../ddo133_mode_forecast_1753959/README.md). The [unrestricted fits](../ddo133_oval_1753970/README.md) often use large perturbations. Here we cap the quadrature amplitude of the added radial and tangential forces at 10 per cent of V²/R and the full perturbed velocity amplitude at 20 per cent of V on every ring. The caps are exploratory assumptions. The centre, tracer and geometry remain matched. [Precision figure](../plot_ddo133_bounded_1754005/precision.pdf) · [Fit parameters](products/sensitivity.csv) · [Log](analysis.log)

Each halo has four real free coefficients in the annular oval and tidal potentials. The objective is half the squared Euclidean norm of the projected velocity difference after removal of the first harmonic and the first-harmonic boundary modes. Each squared norm constraint is convex. The feasible solution gives an upper bound on distance. Minimizing the quadratic Lagrangian with nonnegative multipliers gives a lower bound. The largest numerical bracket was 9.43e-13 km/s. The named halo and fitted potential independently reproduced every fitted distance and both peak amplitudes. Earlier job 1753973 reused a pattern index in place of a halo index and is invalid. Only the corrected 1753977 enters the table.

For equal priors and independent Gaussian errors with common standard deviation per measured line-of-sight coefficient, the table gives the median largest standard deviation (km/s) allowing 90 per cent optimal classification between two fixed predictions. Each adjusted prediction is the closest allowed alternative to the QUMOND model in the projected space. The counts use a hypothetical error of 0.2 km/s and agree at both optimization bounds.

| Beam | Halo | Spherical | Bounded quadrupole | Pairs at 0.2 km/s |
|---|---|---:|---:|---:|
| Robust | NFW | 0.471 | 0.146 | 157 / 1602 |
| Robust | DC14 | 0.405 | 0.159 | 251 / 1602 |
| Natural | NFW | 0.465 | 0.131 | 63 / 1602 |
| Natural | DC14 | 0.392 | 0.146 | 220 / 1602 |

No bounded pair reaches 90 per cent at 0.5 km/s. Grid counts describe one galaxy and do not estimate a population fraction. The nearest fixed pair sets an optimistic scale for a composite test. The fit does not infer a physical halo population or the noise in the H I cube. Subsequent work requires gas dynamics and a measured joint covariance before using observed third harmonics. The calculation uses no measured velocity.
