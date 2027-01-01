# G451 before star formation at redshift 58.832

At the ΛCDM gas peak, the two simulations give opposite signs for
the median peculiar acceleration on every resolved circle. At the
QUMOND peak, even the ordering of the two medians depends on radius.
Neither site shows rotation that dominates the gas motions in either
simulation. These are two distinct positions within the fully covered
part of the same initial region.

[Grammar job 1921516](accounting.psv) measured the QUMOND force and gas
velocity at the same physical positions as the [ΛCDM gravity replay](../g451_force_clock_pair_1900233/).
Its [code](../../tools/g451_same_plane.py) subtracts the force at the
centre, then takes the median inward projection over 64 azimuths.
Positive acceleration points inward. Each centre uses its own ΛCDM gas
angular momentum within 2 proper kpc to define the common plane.
The directed gas axes differ between models by 121.66° at the ΛCDM
peak and 90.50° at the QUMOND peak. The code uses each model's own
bulk gas velocity. The two-cell criterion excludes 0.25 kpc at both
locations. The 64 samples can include repeats of the same cell.

## Dependence on the chosen centre

The table gives signed **peculiar** acceleration in units of
10⁻¹² m s⁻². The [complete table](rings.csv) includes the unresolved
radius and proper radial rms
velocities in km s⁻¹. The two numbers in each pair refer to the
refreshed ΛCDM field and the QUMOND field on the common plane.

| Radius (proper kpc) | ΛCDM peak, ΛCDM | ΛCDM peak, QUMOND | QUMOND peak, ΛCDM | QUMOND peak, QUMOND |
|---:|---:|---:|---:|---:|
| 0.5 | 1.5322 | −0.01391 | −0.09101 | −0.00938 |
| 1 | 2.6353 | −0.02672 | −0.20200 | −0.02155 |
| 2 | 6.9014 | −0.05337 | 0.26656 | −0.04103 |
| 4 | 10.163 | −0.10588 | 1.0224 | −0.08263 |
| 8 | 9.7550 | −0.21466 | −0.15598 | −0.16215 |

At the ΛCDM peak, all 64 directions give positive peculiar acceleration
in ΛCDM and nonpositive values in QUMOND at each of the five radii.
At the QUMOND peak, 23 to 36 of the 64 ΛCDM directions give
nonpositive values. At 8 kpc the QUMOND median changes from −0.15265
on its own plane to −0.16215 on the common plane. The ΛCDM value of
−0.15598 falls between them. Comparing the two medians therefore
reverses the ordering when the plane changes. To assess the directional
dependence we also need the difference at each common azimuth.

## Interpretation

Both [backgrounds](../g451_background_acceleration_20270101/) decelerate
at this expansion factor. Adding the homogeneous contribution gives
a larger median inward relative acceleration for ΛCDM on every resolved
circle at either location. This ordering differs from that of the
peculiar fields at 0.5 and 1 kpc at the QUMOND peak. Outward peculiar
acceleration alone says little about binding or rotation.

In both simulations, the mean azimuthal speed falls below the rms
proper radial speed on all ten resolved circles. Neither calculation
has formed stars. This result describes the early gas flow. It cannot
supply a galaxy rotation curve or an RAR data point. The backgrounds,
initial perturbations, matter content and ages differ, so this comparison
cannot isolate the effect of the gravity law.

## Provenance

[Original job 1919689](../g451_same_plane_1919689/) stopped during
environment setup. Its [replacement](../g451_rotation_recovery_1921516_1921518/)
verified both source checkpoints and used the [recorded revision](revision.txt).
The [full result](comparison.json) gives accelerations in m s⁻² and
velocities in km s⁻¹. The Slurm inputs and artifacts manifests refer
to the full run directory on Grammar at
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_same_plane_1921516`.
The local manifest covers only the archived files.
