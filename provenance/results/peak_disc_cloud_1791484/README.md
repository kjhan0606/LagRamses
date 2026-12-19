# Sensitivity of the NGC 2403 acceleration profile at 31.25 pc

Grammar 1791484 repeated the [two coarser calculations](../peak_disc_cloud_1791475/)
at 31.25 pc with revision d6878dd9. The periodic cube spans 64 kpc.
Reflection symmetry reduces the 2048³ mesh to one octant. The gas
profile and the halo stay fixed as the stellar mass distribution
changes width. We solved the Newtonian and QUMOND equations at
each width and both stellar mass normalizations.

At 2.18 kpc, subtract the value of log acceleration interpolated
linearly in log radius between 1.77 and 2.57 kpc. The gap below is
the resulting contrast for QUMOND minus that for baryons plus the
photometrically assigned NFW halo. The percentages give the reduction
from zero width on the same mesh. The final column gives the largest
absolute change in QUMOND circular speed among all 64 radii.

| Stellar M/L | Width (pc) | Gap (dex) | Reduction (%) | Max speed change (km/s) |
|---:|---:|---:|---:|---:|
| 0.5 | 0 | 0.00331382 | 0 | 0 |
| 0.5 | 70.79 | 0.00326765 | 1.39 | 0.054 |
| 0.5 | 141.58 | 0.00315038 | 4.93 | 0.198 |
| 0.5 | 283.16 | 0.00277042 | 16.40 | 0.701 |
| 0.7 | 0 | 0.00141079 | 0 | 0 |
| 0.7 | 70.79 | 0.00138162 | 2.07 | 0.063 |
| 0.7 | 141.58 | 0.00130935 | 7.19 | 0.229 |
| 0.7 | 283.16 | 0.00108388 | 23.17 | 0.813 |

At 70.79 pc the reduction changes by less than 0.10 percentage point
from the 62.5 pc calculation. The gap itself still depends on the
force mesh. In fact the absolute shift in the zero-width gap between
the two finer meshes exceeds the effect of 70.79 pc smoothing on the
finest mesh for both mass normalizations. This comparison motivates a
two-cell source width on L22 in the 100 Mpc/h zoom. It does not
establish adequate force resolution on that mesh. It excludes moving
particles, adaptive boundaries, the gas response and observational
uncertainties. The assigned NFW potential does not model the formation
of a ΛCDM galaxy.

The table uses [summary.json](summary.json). The speeds at each radius
are in [curves.csv](curves.csv). Verify the compact measurements with
`sha256sum --strict -c artifacts.sha256`.
