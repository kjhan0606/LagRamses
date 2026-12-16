# Group 434 gas density and Jeans resolution at z = 94.521516

Grammar job 1765520 completed at revision `05f4c5c3` in 68 s. It
read the matched LCDM and QUMOND checkpoints from jobs 1765207 and
1764616 and wrote no new simulation output. The analysis verified
the same original zoom mask and registration, and matched the total
AMR leaf volume to the mask volume. It used the physical units from
the executable's snapshot information files.

The reported scale is the gas-only Newtonian reference
lambda_J = sqrt(pi c_s^2 / (G rho_gas)), with adiabatic sound speed
from the conserved gas state. Divide it by the physical leaf width.
This scale describes resolution relative to local gas pressure and
Newtonian gas self-gravity. The result leaves the dispersion relation
for an expanding QUMOND background and the response of collisionless
CDM outside its scope.

| In original zoom mask | LCDM | QUMOND |
| --- | ---: | ---: |
| Maximum hydrogen number density (cm^-3) | 0.256655 | 0.167696 |
| Maximum density divided by mean baryon density | 1.52988 | 0.999608 |
| Minimum lambda_J / dx on level 12 | 4.14355 | 5.07596 |
| Fraction of volume below four cells (per cent) | 7.3164 | 12.4828 |

No leaf in either box has n_H >= 1 cm^-3, the adopted physical
density threshold for star formation, and the densest gas is below
1.53 times the mean baryon density. The finest occupied level is 12,
with a physical width of 94.68 pc in both runs. In the zoom, level-12
leaves all exceed four cells across the reference Jeans length.
The below-four volume lies on coarser levels. The two arms differ
in initial perturbations, matter content and expansion history.
This pre-collapse check cannot establish resolution after cooling,
nonlinear collapse or the onset of feedback.

The [checked result](jeans.json) includes the densest leaf on
each occupied level and its position in periodic box coordinates.
