# Do comparable large-scale accelerations imply comparable gas motions?

[Grammar 1795083](zoom.csv) reads the native level-14 acceleration
and gas velocity in the calibrated l_PP zoom at z = 98.25 and 84.47
(epoch 0 and 1 in the table). Each comparison includes ΛCDM (L),
QUMOND (Q) and Newtonian baryons (N). We checked the three sets of
peculiar velocities and their three pairwise rms differences against
[1793614](../peak_gas_impulse_1793614/summary.json) at all four radii
and both epochs. For this check we accounted for the earlier table's
factor a_start/a_end on the initial velocities. Here each velocity
uses the scale factor of its own snapshot.

All cells have equal volume and carry the high-resolution tag.
We subtract the mean within the sphere and apply the same
[decomposition](../peak_align_1795066/) as in the parent calculation.
Gravity is in m/s² and velocity in m/s. The columns compression_l,
compression_q and compression_n give minus the trace of the fitted
spatial gradient. The units are Myr⁻² for acceleration and Myr⁻¹ for
velocity. The tide columns measure the symmetric trace-free component
of the fit. For velocity this is shear. The rest includes the
antisymmetric component and nonlinear spatial structure.

## What the two epochs show

At the largest radius, 244.14 comoving kpc/h, there are 268,096
cells. At z = 84.47 their rms peculiar speeds about the local mean
are 3,856.66 m/s (L), 50.02 m/s (Q) and 19.45 m/s (N). The rms of
the Q − N vector difference is 30.68 m/s. The rms difference between
Q and L is 3,841.98 m/s. The relative change in the squared distance
from L is G = 1 − ‖Q − L‖² / ‖N − L‖².

| Redshift | Field | rms Q/L | cos(Q,L) | G | Isotropic share of squared Q − L error |
|---|---|---:|---:|---:|---:|
| 98.25 | Acceleration | 1.431% | 0.330 | 0.819% | 69.5% |
| 98.25 | Velocity | 0.566% | 0.256 | 0.025% | 66.8% |
| 84.47 | Acceleration | 1.587% | 0.341 | 0.952% | 69.7% |
| 84.47 | Velocity | 1.297% | 0.299 | 0.491% | 69.1% |

At z = 84.47 the two smaller radii (48.83 and 97.66 comoving kpc/h)
have positive acceleration cosines (0.200 and 0.053) and negative
velocity cosines (−0.095 and −0.069). The velocity gains are −0.113%
and −0.079%. The sign of the acceleration cosine alone fails to
predict the sign of the velocity cosine here. At the largest radius
the acceleration and velocity differences have similar isotropic
shares, but this observation does not establish a causal relation.

These are native fields as stored, including the solver's timing and
coarse–fine boundary conventions. They do not provide an independent
AMR force convergence test. Different initial flows, transfer
functions and backgrounds enter the Q versus L comparison. The
baryon-only control uses the Q initial conditions. These fixed
spheres probe pre-stellar gas and contain no measured disc rotation.
The parent test uses a different epoch and much larger apertures.
We should not interpret the two calculations as a time sequence.
Grammar 1795090 is scheduled to repeat the zoom measurement at q_PP
after the independent velocity check 1793615.
