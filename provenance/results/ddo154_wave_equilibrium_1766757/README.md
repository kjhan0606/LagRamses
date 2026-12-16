# DDO 154 stationary wave initialization at fixed exterior force

Grammar job 1766757 finished in 23 seconds. The compact diagnostics,
three-ring and outer-ring force comparisons, and radial wave seed
passed checksum verification. Job 1766752 completed the numerical
calculation but stopped while saving a NumPy boolean to JSON.
Revision 56fe1c8f fixed serialization and added the explicit
outer-force assertion.

We solve the radial Schrödinger–Poisson eigenproblem for a nodeless
ground state at particle mass 1e-22 eV/c². The Newtonian potential
contains the spherically integrated, finite-thickness stellar and H I
distributions and a spherical dark envelope. We choose the wave
normalization to reproduce the NFW enclosed dark mass at the
previously registered join. Outside the join the fixed envelope is
the NFW density minus the stationary wave density. The subtraction
keeps the exterior enclosed dark mass equal to the NFW value at the
initial epoch. The wave density stays below 0.926 times the NFW
density in the exterior in the finest set of calculations. The
envelope is nonnegative in every tested case. The code checks
eigenenergy and eigenfunction normalization against an analytic
test-particle point-mass solution.

| Halo photometry | Gas height (kpc) | Wave half-density radius (kpc) | Wave circular speed at 0.294 kpc (km/s) | NFW speed minus wave speed (km/s) |
| --- | ---: | ---: | ---: | ---: |
| SPARC | 0.20 | 0.6362 | 12.766 | 3.535 |
| SPARC | 0.65 | 0.6416 | 12.733 | 3.580 |
| Zhang et al. | 0.20 | 0.6569 | 12.093 | 3.620 |
| Zhang et al. | 0.65 | 0.6631 | 12.057 | 3.669 |

The ring predictions use the stationary wave and envelope mass with
the same Newtonian disk force as the prescribed soliton comparison.
The wave is evolved for 80 Myr with the envelope and baryons fixed.
In the 18 kpc runs the maximum fractional wave norm drift is
2.64e-13. The innermost speed changes by less than 1e-6 km/s.
At the native rings outside the join the maximum difference from
NFW across all saved times is below 6.3e-7 km/s. Halving the radial
spacing and time interval from 0.025 kpc and 0.025 Myr to 0.0125 kpc
and 0.0125 Myr changes the initial innermost speed by at most
0.013 km/s. Moving the outer boundary from 12 to 18 kpc at the
same resolution changes the initial inner speed by less than
2e-12 km/s.

The radial seed stores the real and imaginary parts of the wave
in units of the square root of solar masses per cubic kpc, the
fixed exterior density in solar masses per cubic kpc and the
fixed spherical potential in squared km/s. Only the real part is
populated. Integrating the tabulated radial wave densities
reproduces the four registered wave masses within 5e-13 relative.
The potential uses a spherically averaged disc. The seed is a
reference for a three-dimensional relaxation calculation with the
full disc. The stability measurement here pertains to radial
evolution in the fixed spherical environment.
