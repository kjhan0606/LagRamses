# What survives subtraction of a quadratic trend in the six DR1 pilots?

Grammar 1778368 used imaging and synthetic spectra only. The code
projects each circular-speed vector on the span of 1, R and R².
The QUMOND and NFW residuals are then added to a common quadratic
trend drawn from either fit or their midpoint. We apply pressure
support, projection, beam convolution and the spectral response
after recombination. The setup follows the [three-way experiment](../rar_p2_wallaby_threeway_1778347/).
Astropy warned about legacy FITS PC keyword spelling.

Five galaxies have three radial samples. The quadratic spans their
entire data space. We verified the residuals vanish to 1e-10 km/s.
This leaves identical predictions for either model at a common trend.
The chance rate follows analytically and requires no noise draws.

Only J124350-003344 has four samples. For equal spacing the residual
is the vector (−1, 3, −3, 1) times the third difference divided by
20. We checked this identity and the original first moments. The
median absolute difference between model third differences is 13.25
or 17.44 km/s under the two stellar prescriptions. These numbers
are differences of weighted sums, not individual speed residuals.

| Input stellar prescription | Common QUMOND trend | Common NFW trend | Midpoint |
|---|---:|---:|---:|
| Constant SFR | 63.49% | 63.75% | 63.69% |
| Formed mass | 67.95% | 69.41% | 68.79% |

The table gives the probability of a correct binary decision with
equal weights and Gaussian noise, averaged over 768 draws. For each
draw we supply the true nuisance parameters and rotation sign to the
classifier. We use the normal CDF at half the whitened model distance.
The three-way test instead integrates over unknown parameters. Its
accuracy cannot be subtracted from this table to assign a fraction
of information to curvature.

A smooth quadratic can absorb real physical curvature. This exercise
tests the narrower claim that localized structure is distinguishable
after allowing this smooth component. It does not eliminate information
from overall rotation curve shape. For this test an independent sample
needs at least four distinct radii, with more than four to check the
location of a feature using multiple third differences. Beam covariance
and errors in the baryonic map can further limit sensitivity. No
observed velocities were examined.
