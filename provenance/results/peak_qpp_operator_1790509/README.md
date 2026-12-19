# Predict the L8 velocity change from the lagMUSIC solvers

Grammar 1790509 applied the fourth-order gradient and Laplacian symbols
from [lagMUSIC fb3cd8c1](https://github.com/kjhan0606/lagMUSIC/blob/fb3cd8c1a888c1841f1764438cab5b0547f3bdee/src/poisson_hybrid_kernel.hh)
to the parent gas velocities. The uniform parent uses a Fourier solver.
The zoom uses multigrid and a hybrid correction at the finest resolution.
For each velocity component we multiplied its Fourier coefficients by
the ratio of the fourth-order to spectral gradient times the ratio of
the spectral to fourth-order Laplacian on L8. The test has no fit
parameters. It undoes the integer translation and holds the original
gas density fixed for angular momentum.

| ΛCDM at q_PP | Specific angular momentum magnitude (physical kpc km/s) |
|---|---:|
| Uniform parent | 2.248384 |
| Prediction with fourth-order operators | 1.221373 |
| Zoom centred at distant l_PP | 1.221372 |
| Zoom centred at q_PP | 1.249013 |

The norm of the residual vector divided by the norm of the change is
1.82e−6 in the distant control and 0.433 at the zoom centre. The
agreement in magnitude at the centre conceals a vector discrepancy.
Across the full q_PP box, the RMS residual in each ΛCDM velocity
component is 2.75–2.85% of the original RMS change. For QUMOND almost
all of the much smaller difference remains. The original RMS change
in each QUMOND component is only 0.043–0.059% of the parent RMS.

This test explains the dominant ΛCDM change away from the refined
region. It does not model local refinement or correct the initial
conditions. The [aperture tests](../peak_qpp_moments_1790489/) exclude
the initial voxel-based direction as a reference for disc alignment.
