# Allow the primary force to vary with azimuth

Grammar 1793519 reproduced the [single harmonic analysis](../peak_ddo154_companion_1793503/)
and tested a more flexible family on the same planar fields. The
companion centre stays fixed at (32, 0) kpc. Its in-plane field
may have arbitrary strength along the line to that centre at
every sample, a relaxation of the spherical mass model.

## Bound on the sampled vector field

Use the same perpendicular vector n = (y/D, 1 − x/D). For the
primary force write the radial and azimuthal components as separate
Fourier series through order m, with free coefficients on each
ring. Since n · e_R = sin φ and n · e_φ = cos φ − R/D, the projected
field is a trigonometric polynomial of order at most m+1. A uniform
field also lies in this space. We allow the full polynomial space
even when the force family occupies only part of it.

For each ring fit this polynomial to n · g, dividing both data and
basis by |n| times the mean isolated QUMOND radial gradient. The
residual is a lower bound on the vector error in these units because
the perpendicular projection has unit norm after division by |n|.
We report the rms over all 12 rings with equal weights and 512
azimuths per ring. The force basis need not come from a positive
density or even a conservative field. This broadens the comparison.

## Lower bounds, per cent of the local isolated field

| Field | m ≤ 0 | m ≤ 1 | m ≤ 2 | m ≤ 4 |
|---|---:|---:|---:|---:|
| Joint QUMOND, 250 pc | 1.752 | 0.963 | 0.511 | 0.192 |
| Joint QUMOND, 125 pc | 1.743 | 0.938 | 0.496 | 0.169 |
| Joint QUMOND, wider refined region, 250 pc | 1.748 | 0.957 | 0.513 | 0.191 |
| Joint QUMOND, larger box, 250 pc | 1.770 | 0.966 | 0.514 | 0.193 |
| QUMOND disc alone, 125 pc | 0.072 | 0.070 | 0.039 | 0.038 |
| Joint Newtonian, 125 pc | 0.016 | 0.016 | 0.008 | 0.008 |

The m ≤ 2 family includes a linear tide. Its 0.496% bound uses
all the remaining harmonics. The 0.350% bound in the earlier test
uses only the radial variation of one harmonic, so the two estimates
need not be ordered by the flexibility of the model alone. At
256 azimuths the m ≤ 2 value is 0.4954%. Subtracting both isolated
QUMOND solutions from the combined field gives 0.4962% for this
order and 0.1641% for m ≤ 4 on the 125 pc grid.

An analytic test with a shifted radial field, a tide, a constant
acceleration and independent second harmonics gave an rms residual
of 1.29e−14. Adding a fourth harmonic raised this to 0.0286 in the
test units. The order-four fit removed that added term.

The numerical values describe a controlled force calculation.
Freedom in the primary matters, especially at higher angular order.
The m ≤ 4 bound shifts more with cell size and the isolated disc
already shows small departures from axial symmetry on the mesh.
The two sampled planes bracket the mid-plane. These gradients cannot
be read directly from an azimuthally averaged rotation curve. The
test places no limit on a general cosmological halo.
