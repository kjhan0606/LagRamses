# Background sampling in the Group 434 radiative update

Grammar build 1765995 relinked the Group 434 executable with an
experimental cooling object. The relink of the original object list
first reproduced the old binary byte for byte. The experiment changes
the time at which continuous cosmological coefficients are sampled.
The integral of proper time through the step is the same in all arms.
There were no snapshots or backups. The actual near-uniform gas
calculations have the same inputs and endpoint as the prior
[homogeneous thermal controls](../g434_uniform_heat_1765987_1765991/).

| Evaluation rule | Grammar job | Log internal-energy difference, 0.170 minus 0.085 | 0.085 minus 0.0425 |
|---|---:|---:|---:|
| Original | 1765991 | +1.9101e-4 | +9.4829e-5 |
| Midpoint cooling table only | 1765996 | +7.8736e-5 | +3.9262e-5 |
| Midpoint density and temperature conversion only | 1765997 | +1.0533e-4 | +5.2450e-5 |
| Both at the same midpoint | 1765998 | -5.4765e-6 | -2.7529e-6 |

The cooling table and the physical density and temperature
conversions both contribute to the original positive drift.
Using a common epoch cuts the larger timestep difference by
a factor of 34.9. The remaining difference reverses sign and
still roughly halves with each refinement of the timestep.
The measurements do not establish second-order convergence.

The isolated test uses the native, original cooling solver
before reionization, without a Jeans or polytropic temperature
floor. The updated table is sampled at the midpoint in
supercomoving time. The code-to-physical density and temperature
conversions use the same scale factor. The experiment does
not time-center the hydrodynamic state, feedback, or AMR
scheduling. The production cooling source and the in-flight
zoom binaries retain the existing configuration.
