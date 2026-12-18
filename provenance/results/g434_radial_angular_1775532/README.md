# The boundary changes the apparent angular momentum of Group 434

Grammar 1775531 and 1775532 used f576502d. Both runs reproduced the
[earlier angular momentum vectors](../g434_angular_control_1775507/README.md)
from all AMR leaves in each selected parent voxel. Here we also select
individual leaf centres by distance from the same point and give them
either unit weight or a smooth weight (1 − r²/R²)³ inside R and zero
outside. We recentre position and velocity using each window's own gas
mass weights. All radii below are in parent cell spacings. Entries are
magnitudes of specific angular momentum in physical kpc km/s.

| Redshift | Inner window, R = 5 | QUMOND | Newtonian baryons | Third field |
|---|---|---:|---:|---:|
| 94.52 | Parent voxels | 2.7725e−5 | 3.7412e−9 | 2.7728e−5 |
| 94.52 | Sphere | 9.7372e−8 | 7.7294e−11 | 9.7378e−8 |
| 94.52 | Smooth | 9.2283e−8 | 1.7042e−11 | 9.2292e−8 |
| 85.87 | Parent voxels | 1.4948e−4 | 4.3829e−9 | 0.06719 |
| 85.87 | Sphere | 1.3701e−6 | 9.4398e−11 | 0.14887 |
| 85.87 | Smooth | 6.7545e−7 | 2.0462e−11 | 0.07538 |

The third field uses twice the QUMOND step after step eight at z = 94.52
and LCDM at z = 85.87. For the latter epoch and the inner sphere the
QUMOND magnitude divided by radius times RMS speed about the bulk is
1.02e−6. This small residual is sensitive to cancellation. The large
QUMOND to Newtonian ratio mainly reflects the tiny denominator. A
coherent rotating galaxy cannot be inferred from it. At the earlier
epoch all six time-step vector differences were below 0.09% of the
corresponding gravity differences. The outer sphere uses R = 10 to
stay inside the mask, whereas the outer voxel selection uses R = 11.
Changing the window also changes which material enters the moment.

As a quadrature test we integrated the gradient of x³y, whose total
moment vanishes in a continuous radial window of uniform density.
At 8, 16, 32 and 64 samples per radius the sharp sphere gave nonmonotonic
residuals. The smooth window residual fell from 4.17e−6 to 2.12e−11.
A rigid rotation test recovered the expected vector. Neither synthetic
test bounds the error of a particular simulated velocity field.

[Early results](../g434_radial_angular_1775531/summary.json) and
[later results](summary.json) give all three components, volume weighting
and physical radii. Check artifacts.sha256 in each directory.
