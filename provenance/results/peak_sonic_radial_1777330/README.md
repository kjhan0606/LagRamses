# Single-step enclosed gas changes

Grammar 1777330, 1777331 and 1777332 used revision db1f6d25 on QUMOND,
LCDM and baryon-only Newtonian parent states, respectively. Each job
verified the source snapshot and native Fortran solver build, checked
uniform and contact inputs, and compared the same initial local patch
at code time steps 0.0425 and 0.02125. This diagnostic performs one
hydrodynamic flux update without gravity kicks, cooling or sources.
No snapshots were written.

The LLF9 minus LLF0 gas mass differences for the longer trial, divided
by initial enclosed gas mass, are shown below. The spherical radii are
physical distances at z approximately 49, and each initial gas field is
that of its own model.

| Mode | 46.3 kpc | 92.6 kpc | 139.0 kpc |
| --- | ---: | ---: | ---: |
| QUMOND | 1.62e-8 | 1.28e-8 | 9.66e-9 |
| LCDM | 2.99e-6 | 2.23e-8 | -1.44e-7 |
| Newtonian baryons | 1.03e-9 | 1.15e-9 | 1.13e-9 |

Halving the trial time step approximately halves these differences.
The maximum corresponding change in the Newtonian gas monopole
G delta-M / R^2 is 6.18e-17 m/s^2, at 46.3 kpc for LCDM. This is an
idealized spherical equivalent for enclosed gas mass and does not include
the exterior gas field, dark matter, or the non-spherical QUMOND solve.
It is a local sensitivity check at one early epoch, not a cumulative error
bound, a rotation curve, or evidence of agreement in a resolved galaxy.
