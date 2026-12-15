# Static gravity calculations for NGC 5068

Grammar array 1752801 completed all six tasks at revision
[4db0d0d](https://github.com/kjhan0606/LagRamses/tree/4db0d0d8a4eeaebdb5e0c9b123c8187a924ef1d5).
The [input maps and coverage](../mhongoose_n5068_1752769/README.md)
set the geometry and the two H I reductions. Each task verified the
parent manifest before computing the gravitational fields.

| Task | Plane | Origin | Elapsed |
| --- | --- | --- | --- |
| 0 | Inner | S4G photometric | 147 s |
| 1 | Inner | Optical | 147 s |
| 2 | Inner | Ring | 104 s |
| 3 | Outer | S4G photometric | 104 s |
| 4 | Outer | Optical | 107 s |
| 5 | Outer | Ring | 109 s |

Each task solves the Newtonian and QUMOND field equations on uniform
periodic grids of 256 and 512 cells per side in a 64 kpc box. The
24 combinations produce 48 sets of radial forces after inclusion of
both the original frame and the frame with the central acceleration
removed. Stellar M/L is 0.5. The comparison adds a spherical NFW halo
assigned from the stellar mass to the Newtonian baryonic field.
The measurements address fixed mass distributions. The calculations
do not model a warped disc, hydrodynamical evolution or AMR boundaries.

The products directory in each numbered folder contains the following.

- parameters.csv records the mass, halo parameters and maximum absolute
  Newtonian superposition error in metres per second squared.
- curves.csv gives inward ray counts and speeds inferred from the median
  radial force over 64 azimuths. A speed can exist without all 64 rays
  pointing inward. Use the counts for the stricter shape test.
- bends.csv distinguishes the difference between opposing sides in
  acceleration units from the logarithmic shape of the median field.
- limits.csv tests a common stellar normalization for each grid.
- fields.npz retains force samples, masks and components for reanalysis.

All task checksums passed on the original and archived files. No
observed rotation data or simulation snapshots enter the calculation.
See the [joint analysis](../mhongoose_npool_1752849/README.md).
