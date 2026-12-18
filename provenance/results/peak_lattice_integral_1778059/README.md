# CDM sampling on the initial L14 displacement field

Grammar 1778059 reads the z = 99 displacements of [the compact zoom](../peak_pilot_l14_1775743/).
We compare the displaced CDM lattice with continuous mass transported
by a trilinear interpolation of the same positions. We use uniform
mass in Lagrangian coordinates and the weight (1−r²/R²)³ at each
Eulerian position. No mass assignment to a new mesh enters. A bound
from the maximum displacement gives a 160³ input cube including a
guard around all 343 centres. Every input node is inside the L14 mask.

The direct particle sum agrees with an independent spatial tree at
absolute tolerance 1e−10 in density contrast. For the continuous
reference we use five Gauss points per axis between neighbouring
lattice sites. In a cell wholly inside a sphere, the integrand has
degree at most six per axis. Cells crossing the sphere boundary
require a numerical check. We repeat the integration with three
points per axis. Both discrepancies below are rms values divided by
the spatial standard deviation of the five-point contrast.

| Radius in L14 cells | Particle vs five points | Three vs five points | Particle correlation with reference |
|---|---:|---:|---:|
| 2 | 9.795% | 0.1422% | 0.996166 |
| 4 | 2.356% | 0.00452% | 0.999797 |
| 8 | 0.736% | 0.000168% | 0.999982 |
| 16 | 0.216% | 0.00000671% | 0.999999 |

At radii eight and sixteen the initial CDM structure persists under
this interpolation. At radius two the sampling convention matters.
The quadrature comparison does not bound interpolation errors or
restore power above the IC cutoff. This reconstruction does not
increase the particle count in an evolved simulation. The separate
[mesh test](../peak_particle_phase_1778035/) uses evolved particles
at a later time. Its discrepancies cannot be added to these values.
Neither test establishes convergence of the gravitational force.
