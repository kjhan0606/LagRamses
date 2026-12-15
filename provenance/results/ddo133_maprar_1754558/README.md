# DDO 133 radial forces across nine mass deprojections

Grammar job 1754558 used [revision 401fd16](https://github.com/kjhan0606/LagRamses/tree/401fd165950ca8fd4f9f1ce51672461feb0aeafc)
and the [nine field pairs](../ddo133_remap_1754481/README.md).
Each comparison shares one geometry between QUMOND and the Newtonian
disc plus a spherical halo. This calculation uses azimuthal means of
inward radial force at 256 points per ring. The reference geometry
must reproduce the previous 256-angle mean for both fields.
The radii refer to the disc plane. The selected sky positions change
when the orientation changes.

The [acceleration table](products/rar.csv) gives the mean baryon and
QUMOND accelerations in m/s² and the number of outward directions.
The residual is log10 of the QUMOND mean divided by the empirical
reference g_bar / [1 − exp(−sqrt(g_bar / g_dagger))], with g_dagger
set to 1.2e-10 m/s². The denominator uses the mean baryon acceleration.
A blank residual denotes a nonpositive input. The empirical curve
plays no part in solving either field.

The [broad](products/broad.csv) and [outer](products/outer.csv)
tables apply the [previous radius selections](../ddo133_maps_1753106/README.md).
Each labelled column gives the QUMOND bend minus the halo-model bend
in dex. The bend is the middle log acceleration minus the interpolant
in log radius between its neighbours. The 20 broad triplets start
beyond 1 kpc with spacings of at least 33 arcsec. Four exploratory
outer triplets start beyond 1.85 kpc with spacings of at least
22 arcsec. Overlapping triplets share data.

The [closest assignments](products/closest.csv) minimize either the
maximum absolute bend discrepancy for a group or the maximum absolute
log acceleration discrepancy over all rings beyond 1 kpc. A single
assignment applies to every radius. Both tables report the maximum
speed difference for that same assignment using sqrt(R g), a force
proxy. Neither criterion fits velocity data. The two choices are
diagnostics of model flexibility.

## Results

At the reference geometry, the QUMOND residual relative to the
empirical curve changes from −0.086 dex at 66 arcsec to +0.0035 dex
at 165 arcsec. At 11 arcsec the force points outward along 41
Newtonian and 23 QUMOND directions. The central ring therefore needs
particular care in any interpretation as circular motion.

| Halo | Minimized quantity | Peak force mismatch (dex) | Peak speed mismatch (km/s) | Peak broad bend mismatch (dex) |
|---|---|---:|---:|---:|
| NFW | force | 0.0918 | 4.50 | 0.0551 |
| NFW | broad bend | 0.1706 | 8.00 | 0.0520 |
| DC14 | force | 0.1488 | 6.18 | 0.0582 |
| DC14 | broad bend | 0.4212 | 15.85 | 0.0321 |

All four reference choices have the largest absolute broad bend
discrepancy at 66, 99 and 143 arcsec. Across the nine common
orientations the force-selected NFW peak speed discrepancy spans
4.37–4.61 km/s and the DC14 discrepancy spans 5.98–6.35 km/s.
Selecting on the broad bends alone gives 7.88–8.11 and
15.73–15.95 km/s respectively. This tension motivates a joint test
of amplitude and shape at fixed halo assignment. Some optima touch
the grid limits. These static comparisons omit pressure support,
noncircular motions and observational transfer. They cannot establish
a preference between gravity laws.
