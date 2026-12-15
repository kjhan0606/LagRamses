# DDO 133 ten-ring discrimination against declining spherical density

Grammar 1755737 used e706927. The initial run 1755728 stopped at an
input-count check because [the shell table](../ddo133_shellbound_1754588/README.md)
saves detailed profiles only for nine orientations. We rebuilt speeds
from the gravity fields and checked all 144 minimum peak speed errors
against the archived values before accepting the sweep. The only
columns selected from the published DDO 133 table are radius and
err_Vc. This extends [the six-ring error test](../ddo133_errors_1753697/README.md)
inwards to 66 arcsec. No measured speed entered the analysis.

## Distance and bounds

For a given baryon map let b be the Newtonian baryonic contribution
to squared speed, v the equivalent QUMOND speed, and u the total
speed with a spherical halo. For ten rings, define A_ij proportional
to min(r_i,r_j)^3 / r_i with each column normalized to a unit maximum.
Nonnegative combinations of the columns represent uniform spheres
truncated at the sampled radii. Their superposition represents any
nonnegative, nonincreasing shell density at this sampling. Thus
D(u²−b) ≥ 0 with D the inverse of A. Squares act element by element.

We minimize (u−v)ᵀP(u−v) with P the inverse of a trial covariance
C_ij = s_i s_j ρ^|i−j| using published marginal errors s. Iterated
nonnegative least squares gives feasible speeds and an upper bound.
For any nonnegative multiplier λ subtract λᵀD(u²−b) from the objective.
When P−diag(Dᵀλ) is positive definite, the unrestricted quadratic
minimum bounds the squared distance from below. The reported limits
are numerical bounds in distance units. The code checks the density
constraints and takes zero distance for matching profiles within
numerical tolerance.

For two known means with equal priors and common Gaussian noise the
optimal recovery probability is Φ(distance/2). The feasible halo
gives an upper bound on recovery against the closest member of this
family. The scale90_upper column gives an upper bound on the multiplier of
all errors that still allows 90% recovery. This calculation uses the
full speed vector, including normalization and slope. A statistic of
its bends alone cannot improve optimal discrimination for that pair.

## Findings

The ten errors range from 2.40 to 5.12 km/s. Across 432 comparisons
(144 mass and grid settings times three correlations), the largest
distance interval width is 9.67 × 10⁻⁸ or less. On the 62.5 pc mesh,
the 12 Iorio cases at PA 0 degrees all admit equality. Across both
position angles, 22 of 24 Iorio maps admit equality. The following
are the largest recovery upper bounds among the 24 maps per centre,
rounded upwards to 0.01 percentage point.

| Adjacent correlation | Iorio | P3 |
|---|---:|---:|
| 0 | 50.06% | 55.60% |
| 0.5 | 50.08% | 55.48% |
| 0.9 | 50.19% | 60.92% |

At P3 with independent noise even the most separated map needs
errors at most 0.110 times the published scale for 90% recovery.
The shifted geometries borrow the same error scale for sensitivity
only. Each would require its own velocity extraction. Correlations
are hypothetical. This conditional test cannot assign odds to
cosmologies. The halo profiles have no abundance or equilibrium prior.
For DDO 133 the radial bends alone have little leverage against this
family. An independently restricted halo distribution or additional
kinematic information is needed.

[Errors](products/errors.csv) · [Distances](products/bounds.csv) · [Profiles](products/profiles.csv)
