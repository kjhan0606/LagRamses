# Gas dynamics during the imposed changes of field

[Grammar build 1895115](../iv_ramp_build_1895115/) adds read-only
measurements to the uniform 128³ driver used for the [initial
experiment](../iv_ramp_1895061/README.md). With a 0.05 Myr interval
the driver advances 400 steps to 20 Myr. All branches use the same
weak-field initial conditions. Job 1895121 checked the first step of
the slow history. The other branches below refer to the longer runs.

| Job | History | Effective namelist on Grammar |
| --- | --- | --- |
| 1895121 | First step | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895121/effective.nml |
| 1895126 | Fast | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895126/effective.nml |
| 1895127 | Slow | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895127/effective.nml |
| 1895128 | Weak | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895128/effective.nml |

The [first two ring profiles](rings.csv) measure the gas immediately
before lagRamses removes the old half kick. Each profile uses the new
QUMOND field at that time. The final comparison reads the saved gas
independently and solves for its field again. The recorded gas mass,
velocity components and inward accelerations agreed with these
measurements within the tolerances in [the checks](../../tools/iv_account.py).
The force stored in the snapshot itself predates the last gas update.

## Two measures of work

The [energy table](work.csv) includes the change in gas kinetic plus
internal energy relative to the initial gas energy. We estimate
gravitational work by integrating momentum density dotted with
acceleration over space and time. A second estimate sums the negative
of the mean potential at successive times times the change in density
in each cell. This uses the changing potential along the actual path.
It excludes the change in potential at fixed density. The spread
column sums the absolute half differences of the two endpoint rules
for that density increment. It cannot bound errors in the gas fluxes.

These estimates agree for a continuous fluid satisfying mass
continuity in a periodic volume. On this mesh the hydrodynamic
mass flux includes numerical diffusion. Cell momenta and a finite
difference of density need not describe the same transport. Neither
residual is an exact energy conservation diagnostic for the whole
QUMOND system in a changing imposed field. The angular momentum
comparison includes the volume torque. Material crossing periodic
boundaries and the Cartesian discretization can also affect Lz.

At 0.05 Myr the gas energy change was −3.97 × 10⁻⁷ of its initial
value. Work from the momentum estimate was +3.63 × 10⁻⁹ and work
from density transport was −8.16 × 10⁻⁵. The difference exceeds the
endpoint quadrature spread of 1.27 × 10⁻⁸. The [first-step
values](work.json) motivate checking differential errors across
histories through the final time.

## Comparison

Job 1895141 checks the analysis against the earlier 200-step results.
Job 1895142 compares both time intervals and tests the common weak
field during the first 8 Myr of the fast and constant histories. The
main statistic is the difference in mean radial velocity between the
slow and fast histories over the outer three rings. Integrating the
corresponding difference in outward acceleration provides a dynamical
comparison. Gas moves through the rings. Pressure, rotation and
transport can all contribute to the difference between that integral
and the velocity change. Two time intervals cannot establish spatial
convergence or an asymptotic error law.
