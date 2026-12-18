# How box size changes the input fields at z=99

Grammar 1772729 used the signed CAMB transfers of 1768731 and 1772684.
Each entry is the square root of the expected discrete variance divided
by its own continuum variance, under a common Gaussian smoothing of
25/256 comoving Mpc/h. The velocity difference spans six such cells.
The density column refers to gas in both cosmologies. The acceleration
column refers only to the linear Newtonian source from those baryons.

| Box side (Mpc/h) | Baryon-only density | Relative speed | Peculiar speed | Newtonian acceleration | LCDM gas density | LCDM relative speed |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 0.08187 | 0.08106 | 0.00451 | 0.00469 | 0.98823 | 0.98403 |
| 200 | 0.86173 | 0.86345 | 0.25392 | 0.26117 | 0.99985 | 0.99987 |
| 400 | 0.91523 | 0.91205 | 0.38552 | 0.40213 | 0.99999 | 0.99999 |
| 800 | 0.99055 | 0.98892 | 0.73885 | 0.76011 | 1.00000 | 1.00000 |
| 1600 | 0.99935 | 0.99922 | 0.91608 | 0.92489 | 1.00000 | 1.00000 |
| 3200 | 0.99996 | 0.99996 | 0.97791 | 0.98011 | 1.00000 | 1.00000 |

We integrate k^3 P(k)/(2 pi^2) over log k from 1.1e-5 to 80 h/Mpc.
The comparison uses k^0.965 times the squared density transfer.
For velocity and acceleration the exponent decreases by two. The
velocity difference includes 2[1 - sin(kr)/(kr)]. Common normalizations
cancel separately for each column. The continuum quadrature agrees with
a half-resolution evaluation to relative tolerance 1e-6. Discrete sums
use all integer triplets inside a sphere in Fourier space and an integral
for the densely sampled upper tail. The report includes sensitivity to
halving the matching wavenumber and Gaussian variance scatter.

The fraction of continuum power below the box fundamental is distinct
from the discrete variance error. Near sharp transfer features discrete
modes can partially compensate for missing power. The [25 Mpc/h
realization](../peak_l13_environment_1772693/README.md) has an unusually
strong dependence on its six longest modes.

The 800 and 1600 Mpc/h boxes are diagnostic scales for an environment
comparison. Matching density RMS does not establish converged external
accelerations. The largest wavelengths also require a consistent
relativistic choice of variables and dynamics before use in a physical
MOND cosmology. The calculation supplies no nonlinear QUMOND force,
galaxy counterpart or justification for a production box on its own.
