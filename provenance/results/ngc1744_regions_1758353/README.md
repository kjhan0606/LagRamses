# NGC 1744 zoom footprints before inspecting the velocity field

Grammar 1758353 uses [the region script](../../tools/ngc1744_regions.py) at 3a25e559 and the five passing [parent candidates](../ngc1744_parent_1758264/README.md). Selection uses photometric masses, stability of the mass estimate and neighbouring groups. The predicted force pattern and the observed velocity field play no part. A small initial footprint is a computational selection and could correlate with assembly history.

The baseline consists of HOP members and the original three-radius sphere. Add the union of the spheres at five alternative centres using each centre's own R200c. For each radius multiplier check all eight corners of every inferred initial cell enlarged by four L12 layers. Repeat coverage after reading the ellipsoid parameters at binary32 precision. In [sizing.csv](products/sizing.csv), miss_r5 counts padded parent cells outside the proposed ellipsoid for the five-radius target. The minimum mass-equivalent L12 count assumes unchanged enclosed mass.

[Level sizes](products/levels.json) follow the lagMUSIC ellipsoid and convolution conventions used for [Group 1059](../g1059_phase_1756836/README.md). The test reproduces its logged L12 shift and convolution sizes. Storage estimates assume noise caches and twelve binary32 GRAFIC fields per level. A one-fluid configuration can have a different field count. The single binary64 array estimate excludes other working arrays and FFT workspace. The calculation generates geometry only. The estimated costs are not measured memory or disk usage.

## Candidate for the first convergence test

| Group | Storage at 3 radii (GiB) | 4 radii | 5 radii | Missing five-radius cells at 4 radii |
|---|---:|---:|---:|---:|
| 450 | 1823.71 | extended | extended | unavailable |
| 470 | 39.36 | 299.01 | 284.12 | 16 |
| 480 | 62.13 | 67.77 | 73.99 | 6 |
| 459 | 190.61 | 150.55 | 286.70 | 14 |
| 492 | 148.55 | 148.55 | 151.33 | 1 |

Choose [480 at five radii](products/g480_r5.ini) for a technical pilot. All 2,930 padded cells fit. The cubic convolution side is 1,912 and a single double field takes 52.08 GiB. The mass corresponds to at least 4.85 million L12 particles across the five centre choices under the assumptions above. The ellipsoid is fitted anew at each radius, so the longest grid side can shrink when adding points. Group 450 exceeds the half-box span accepted by this unwrapping method at four and five radii.

Validate the realized mask and phases before evolution. Check contamination, centring, angular sampling and force convergence at the ring radii after evolution. A collisionless pilot can test the numerical recovery of halo quadrupoles. It cannot determine the distribution of halo responses to baryons or the frequency of [the fitted distortions](../ngc1744_oval_1758197/README.md) in a cosmological population. Keep the observed velocities withheld.
