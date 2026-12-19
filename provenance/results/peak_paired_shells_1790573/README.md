# Gas contrast at two registered centres

Grammar 1790573 measured both initial conditions at z = 99 and the first
site at a = 0.01007596192292711. The L14 centres in mesh units are
(8224, 8224, 8224) at l_PP and (8224, 8224, 8160) at q_PP. Each centre
comes from the integer translation in the corresponding lagMUSIC record.
The analysis uses a 128³ cube around the centre. It checks that each
cell occurs once, lies on L14 and carries the target tag at the output.

For gas density contrast δ relative to the cosmic mean gas density, define
C(R) as mean δ inside R minus mean δ between R and 2R. The quadrature
integrates the vertical chord in each cell and samples its cross section
at 8² or 16² midpoints. Each region has its own volume normalization.
A uniform offset or a linear gradient gives zero. The same comoving
spheres are used at both epochs. They need not follow the moving gas.

## Initial excess at z = 99

| R (comoving kpc/h) | l_PP QUMOND | q_PP QUMOND | l_PP ΛCDM | q_PP ΛCDM |
|---:|---:|---:|---:|---:|
| 24.414 | 2.094e−9 | 3.014e−9 | 0.00516 | −0.03317 |
| 48.828 | 8.235e−9 | 1.157e−8 | −0.02195 | −0.02293 |
| 97.656 | 3.275e−8 | 4.682e−8 | −0.01186 | −0.01062 |
| 195.313 | 1.325e−7 | 1.870e−7 | −0.00548 | 0.00091 |

At q_PP the ΛCDM inner gas contrast at the smallest radius is −0.03063
and the shell contrast is +0.00254. The larger scale used to select
the candidate does not ensure a central gas overdensity on small scales.
The QUMOND seed has a larger central excess at q_PP than at l_PP, even
though its absolute central density is lower. Both depend on the adopted
baryon-only initial transfer functions. None of these numbers is a
contrast in total matter or a count of bound particles.

## Evolution of the first site

Let ΔC denote final minus initial C. The Newtonian baryon control
shares the QUMOND initial fields and background. ΛCDM has its own
transfer functions, CDM and expansion history.

| R (comoving kpc/h) | ΔC QUMOND | ΔC Newtonian gas | ΔC ΛCDM | (C_Q − C_N) / C_initial (%) |
|---:|---:|---:|---:|---:|
| 24.414 | −9.179e−12 | −9.785e−12 | 6.003e−4 | 0.02896 |
| 48.828 | 6.095e−11 | 5.854e−11 | 2.566e−4 | 0.02929 |
| 97.656 | 2.550e−10 | 2.451e−10 | −1.409e−4 | 0.03030 |
| 195.313 | 1.074e−9 | 1.031e−9 | −2.267e−5 | 0.03243 |

The last column normalizes by the initial baryon-only excess. The
difference C_Q − C_N ranges from 6.06e−13 to 4.30e−11. Doubling
the quadrature order changes it by less than 9e−16. The two QUMOND
runs with different source modes agree to 1.78e−15 in cell contrast
across this cube before stars or sinks form. The code also reproduced
all the block statistics in [1782601](../peak_density_growth_1782601/).

The four radii overlap. They do not supply four independent tests.
The quadrature check cannot bound time integration, force, mesh or
advection errors. A small positive difference does not imply growth
at every radius. At the smallest radius the excess falls in both
baryon-only runs. The comparison precedes galaxy formation and cannot
establish an observable difference in rotation curves.
