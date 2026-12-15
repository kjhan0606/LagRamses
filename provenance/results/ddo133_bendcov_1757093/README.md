# Resolution of DDO 133 quadrupole bends

Grammar 1757093 at e485014b completed in 15 seconds. Ratios below
compare RMS particle sampling error with the RMS remaining difference
between gravity models for the same normalized force contrast.

| Centre | Level | Radial bend | Tangential bend |
|---|---:|---:|---:|
| P3 | 12 | 26.85% | 9.86% |
| P3 | 13 | 9.49% | 3.49% |
| Iorio | 12 | 40.29% | 10.54% |
| Iorio | 13 | 14.25% | 3.73% |

Ignoring correlations between the six radii overestimates the radial
bend sampling RMS by a factor of 1.75–1.78 and the tangential bend
sampling RMS by 14.87–15.34. The tangential response is particularly
smooth across neighbouring radii. The small relative particle error
in the full quadrupole does not imply the same precision for radial
curvature. Compare both the force and its local contrasts at matched
physical radii in the actual zoom resolution test.

## Calculation

Use [the complex particle covariance](../ddo133_particleforce_1757082/README.md)
at the six positions of the H I mock experiment. At each radius divide
the complex force harmonic by the positive inward QUMOND monopole.
Apply weights (−1/2, 1, −1/2) to adjacent normalized coefficients.
The four windows overlap. The weights annihilate an affine radial
trend on this grid. No logarithm is taken of a signed complex force.

For each component and contrast matrix T including normalization,
compute the average of the diagonal of T C T* and take its square
root. Compare to the same expression after discarding off-diagonal
terms in C. The diagonal factor is the latter RMS divided by the
former. It measures the consequences of ignoring the shared particles.
The relative column divides the propagated RMS by the RMS of the
corresponding normalized QUMOND minus baryon and fitted halo force
contrasts. Raw applies only the normalization.

The script verifies that the original total error divided by the
residual norm is reproduced, and that the two covariances scale in
proportion to the assumed particle mass. That scaling follows from
the sampling model. It does not measure gravitational convergence.
These are force contrasts in simulated density fields. Gas response,
velocity projection, instrumental resolution and observational errors
are separate effects.

[Detailed table](products/contrast.csv)
