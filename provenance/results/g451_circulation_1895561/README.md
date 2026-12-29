# Can projected motion mimic rotation in the early gas of G451?

Yes. In every ring the first cosine coefficient of the planar velocity
projected along the line of sight can have either sign as the viewing
azimuth changes. The magnitude of the mean tangential speed falls below
both its azimuthal dispersion and the rms proper radial speed in every
ring. These data give no evidence for a rotation-supported disc.

| Redshift | Model | Stars | Rings | Largest absolute circulation speed (km/s) | Largest change in density-weighted speed from 64 rays (km/s) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 58.832 | ΛCDM | 0 | 12 | 0.04376 | 0.04465 |
| 58.832 | QUMOND | 0 | 24 | 0.00161 | 0.00101 |
| 48.982 | QUMOND | 0 | 18 | 0.00158 | 0.00251 |

[Ring measurements](rings.csv) · [Summary](summary.json) ·
[Algorithm](../../tools/g451_circulation.py)

## What the measurements mean

Each distinct centre in the [paired analysis](../g451_pair_update_1872055/)
and [later QUMOND output](../g451_pair_update_1880119/) supplies six
rings at proper radii of 0.25 to 8 kpc. Several selections coincide.
The roles column lists them together. The rings reuse gas in one zoom
region and do not count independent galaxies. The last row has no
matching ΛCDM measurement in this analysis.

We adopt the gas angular momentum axis within 2 proper kpc around each
centre. We split the ring where it crosses a plane of the finest occupied
mesh and integrate the angular basis functions on each arc. The estimate
uses constant Cartesian peculiar velocities within each leaf. Circulation
speed A is the line integral of velocity divided by the circumference.
The density-weighted mean uses the same arcs. Spatial resolution still
limits both estimates. The proper radial speed includes H(z)R, which
adds no circulation.

For a complete ring with uniform angular weights the first cosine
coefficient after division by sin(i) is

    A + p cos(2α) + q sin(2α) + cot(i) [u cos(α) + d sin(α)].

The angle α locates the line of nodes in the ring basis. The planar
amplitude is hypot(p,q). When it exceeds |A| the planar contribution
alone allows either sign. All velocity columns use km/s. This diagnostic
uses the full gas and the known ring geometry. A prediction for the
second harmonic of an observed H I velocity field requires an evolved
disc and a separate projection calculation.

## Checks and provenance

Grammar 1895550 stopped at the absent MOND flag in the standard build.
Job 1895561 verified both matter densities, required an active and current
QUMOND force in the baryon-only model, and reproduced the earlier
64-ray velocities and leaf counts. The tests use translation, rotation,
shear, vertical motion, a periodic velocity jump and direct projection.
The script reads existing outputs and writes no snapshots.

Jobs 1895565 and 1895566 request the same analysis after paired
kinematics jobs 1890162 and 1890199 respectively. Their results are
outside this archive.
