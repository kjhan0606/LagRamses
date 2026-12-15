# NGC 2403 spherical halo test with inner rings removed

Grammar 1751178 sampled both disc normalizations on five periodic grids.
At 64 kpc and 125 pc spacing, all six median force components per disc
agree with archived uniform-grid lagRamses forces within 2.53e-23 m/s².
The 128 and 256 kpc boxes also use 125 pc cells. Only the 64 and 128 kpc
boxes have 62.5 pc repeats. This tests the symmetric reconstruction on
one shared mesh and sensitivity to these grids. AMR remains untested.

Grammar 1751246 refits each grid separately with azimuthal means for
all columns. Entries are minimum attainable maximum component errors
in units of 1e-11 m/s² for a nonnegative nonincreasing spherical density.
At each spherical radius we use the midplane inward force, then also
the vertical restoring force at heights 0.5 and 1 kpc. The final column
allows one Newtonian M/L in [0.5, 0.7]. Its optimum reaches 0.7 in the
rows below. The midplane column keeps the stellar M/L matched.

| QUMOND M/L | First radius (kpc) | Rings | Midplane | Joint matched | Joint free |
|---|---:|---:|---:|---:|---:|
| 0.5 | 1.06 | 64 | 0.00446 | 3.455 | 1.841 |
| 0.5 | 4.47 | 34 | 0.00039 | 2.036 | 1.667 |
| 0.5 | 8.45 | 26 | 0.00039 | 1.145 | 1.115 |
| 0.7 | 1.06 | 64 | 0.00168 | 3.677 | 3.677 |
| 0.7 | 4.47 | 34 | 0.000010 | 2.062 | 2.062 |
| 0.7 | 8.45 | 26 | 0.000010 | 1.059 | 1.059 |

The table uses the 128 kpc box and 62.5 pc cells. Across all five grids
the outer 26 rings give joint free errors of 1.109–1.125 and 1.055–1.069
for the two targets, respectively. These are exploratory cuts. The
maximum error need only occur at one component of one ring. No vertical
force measurement, halo flattening, or hydrodynamic response enters
these fits. They do not provide observational evidence against ΛCDM.
