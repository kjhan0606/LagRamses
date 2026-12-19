# Time resolution in the dense QUMOND box

Three pairs of calculations cover the same interval of 0.4 in code
units from z = 49. They used [40](../peak_birth_release_1791358/),
[80](../peak_birth_release_1791359/) and [160](../peak_birth_release_1791360/)
intervals. All six reached a = 0.02025365478. Each pair differs only
in whether L6 parents can refine before the ordinary cooling restriction
lifts. The box is a synthetic stress test. It has no observed galaxy.

Grammar 1791364 stopped on an incorrect HDF5 attribute name. Job 1791367
checked the saved widths against the writer and read the same files.
It verified the tree, clock, cloud identity, particle masses, gas mass,
positive internal energies and total rms acceleration. Each AMR leaf
contributes its cell average over its volume on a common 128³ lattice.
This preserves the integral exactly for piecewise constant data. It
adds no independent spatial information. The central cube spans one
eighth of the box length in each direction.

The difference is the volume weighted L2 norm of the vector difference
divided by the corresponding norm in the calculation with shorter
intervals. The same formula applies to scalar fields. The L5 column
averages vectors over each L5 cell before calculating the norms.

| Case | Steps | Full box force | Full box force at L5 | Central force | Central gas density | Central thermal energy density |
|---|---|---:|---:|---:|---:|---:|
| L6 control | 40 to 80 | 0.0101% | 0.0092% | 0.0159% | 0.0375% | 16.75% |
| L6 control | 80 to 160 | 0.0055% | 0.0051% | 0.0086% | 0.0177% | 7.01% |
| L7 permitted | 40 to 80 | 0.5602% | 0.1585% | 0.0590% | 0.4372% | 13.21% |
| L7 permitted | 80 to 160 | 1.4123% | 0.4336% | 0.0527% | 0.4231% | 4.86% |

The L6 control has no stars. The runs that reached L7 formed 57, 59
and 69 stellar particles and no sinks. Their stellar mass in box units
was 0.00017319, 0.00017923 and 0.00020956. The final meshes had 4047,
4019 and 4096 leaves.
The random draws for stellar births depend on step index and cell
coordinates. The L6 and L7 histories also differ in spatial resolution.
The comparison cannot attribute the difference to stochastic sampling
alone. Stellar mass, thermal structure and the full acceleration field
have yet to show joint convergence. The relative residual in the
elliptic solve is a separate quantity from this difference.
