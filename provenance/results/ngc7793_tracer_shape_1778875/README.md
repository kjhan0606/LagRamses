# NGC 7793 on the same Hα and H I rings

Grammar 1778875 matched 11 of the 25 compiled pilot radii to both
[original velocity tables](../ngc7793_rotation_provenance_20261202/).
The pilot itself uses 20 optical and five radio rows. Here each tracer
supplies its own complete series on the same 11 sites. The outer subset
uses the five shared radii at or beyond 240 arcsec. We used no
interpolation. shared.csv gives speeds in km/s on both meshes.

The stellar M/L is 0.5 at 3.6 μm and the distance is 3.61 Mpc. Q is the
compiled QUMOND prediction. A uses the same radial Newtonian field with
the simple algebraic formula and a0 = 1.2e−10 m/s². We reproduced the
archived outer predictions for Q and the [18 photometric NFW
assignments](../ngc7793_photometric_halo_20261203/). All 25 rings on
the 512³ mesh give Q−A between −4.83 and +1.06 km/s. Comparing with
256³ changes this difference by at most 0.331 km/s.

Unweighted rms differences on the 512³ mesh follow. For the shape
comparison, each series is log10(V²/R) after least-squares subtraction
of a constant and a term linear in log10 R over the indicated subset.

| Rings | Hα vs H I (km/s) | Q vs A (km/s) | Hα vs H I (dex) | Q vs A (dex) |
|---|---:|---:|---:|---:|
| All 11 | 4.617 | 2.508 | 0.02941 | 0.00305 |
| Outer 5 | 5.660 | 0.752 | 0.03419 | 0.00031 |

For both tracers and both subsets, Q gives a smaller speed rms than
all 18 NFW cases on both grids. The shape comparison on 11 rings gives
17 of 18 for Hα and 16 of 18 for H I. The ordering changes for the
THINGS anchor with zero stellar offset and −0.11 dex concentration
offset. The 512³ Hα rms is 0.06501 dex for Q and 0.06568 for that NFW
case. H I gives 0.05800 and 0.05783 dex. Both grids give the same
counts. In contrast, the algebraic estimate gives a smaller speed rms
than Q for both tracers, while Q gives the smaller shape rms.

These comparisons reuse a pilot galaxy. The unweighted results
describe sensitivity to tracer and statistic. They omit radial
covariance, inclination uncertainty, and the difference in orientation
treatment between the original analyses. The NFW cases share one
baryonic distribution and cannot stand in for independent hydrodynamic
zooms. Counts of lower residuals give no model probability.
