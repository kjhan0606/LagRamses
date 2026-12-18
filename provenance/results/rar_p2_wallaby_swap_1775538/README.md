# Does the spectral contrast survive an exchange of rotation curve trends?

Grammar 1775538 verified all 24 individual full and affine probabilities
from [the earlier analysis](../rar_p2_wallaby_shape_1773750/). We used
the same six pilots and 768 evaluation draws. No measured rotation
velocities entered. The analysis conditions on the true draw, stellar
prescription and rotation sign. It is an idealized sensitivity test.

At each draw we fit a straight line in circular speed versus radius for
each model. We add the residuals of either model to each of three lines
(the two fits and their midpoint) and also use the three lines alone.
Every change of trend preserves the discrete second differences. We
apply pressure support, the spatial beam and the channel response before
constructing six odd spectral weights per ring. We whiten these data
with the beam and Hanning covariance. The largest fraction of model
flux with negative predicted squared streaming speed is 0.000596.
The streaming prescription sets those speeds to zero.

In whitened coordinates the starting contrast is QUMOND minus NFW
at the midpoint trend. We project it perpendicular to the four changes
caused by replacing this trend by either fitted line under each model.
The neutral test also removes the three differences between the straight
spectra and the midpoint of the two reference spectra. We verify the
two signed scores for every trend and the zero straight scores in the
neutral test. These restrictions can remove physical information along
with nuisance variation. They do not cover arbitrary rotation trends.

For equal class probabilities and unit Gaussian noise the conditional
probability of a correct decision is the normal CDF at half the norm
of the projected contrast. We combine squared norms at shared draw
indices and then average probabilities.

| Six-galaxy test | Constant SFR | Formed mass |
|---|---:|---:|
| Common midpoint trend | 87.34% | 90.64% |
| Invariant to trend exchange | 76.24% | 80.71% |
| Also neutral on straight curves | 56.76% | 58.67% |
| Neutral, omit group 42847 | 52.84% | 53.14% |

The neutral statistic depends heavily on J124350-003344. The omission
uses the same draws and does not justify selecting or removing a galaxy.
These results concern the chosen linear statistics in synthetic spectra.
They do not establish a ceiling for a nonlinear estimator or a preference
for either gravity law. Astropy warned about legacy PC keyword spelling.
The input manifest refers to the original Grammar directory.
