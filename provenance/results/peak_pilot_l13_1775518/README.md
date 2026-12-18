# Initial gas flow at the l_PP pilot site at z = 99

Grammar 1775518 generated both L8–13 hierarchies in the same 100 Mpc/h
box. MUSIC translated parent cell (210,232,191) by (−82,−104,−63).
For every level the two branches have byte-identical white noise and
identical masks. At L13 the mask marks 30,114,000 of 408³ cells.
This number counts initial cells across the patch. It does not establish
the particle count or resolved radial range of a future galaxy.

[Job 1775524](../peak_pilot_l13_flux_1775524/summary.json) integrated the
gas flux across the exterior faces of the same sets of parent voxels
at every level. Each aperture moves with the enclosed mean gas velocity.
Rates in the table are derivatives of the mean density contrast per Myr.
The radii are comoving in Mpc/h. Masses are in solar masses.

| Initial gas field | Radius | Mass at L13 | L10 rate | L12 rate | L13 rate |
|---|---:|---:|---:|---:|---:|
| QUMOND input | 0.78125 | 3.99839e10 | 1.083535e−5 | 1.083559e−5 | 1.083560e−5 |
| QUMOND input | 1.56250 | 3.11390e11 | 1.080868e−5 | 1.080893e−5 | 1.080894e−5 |
| LCDM input | 0.78125 | 4.19247e10 | 2.484445e−3 | 2.503851e−3 | 2.505606e−3 |
| LCDM input | 1.56250 | 3.17963e11 | 1.062298e−3 | 1.068113e−3 | 1.068575e−3 |

Both inputs predict initial compression. LCDM rates exceed those for the
QUMOND input by factors of about 231 and 99. This contrast exists before
QUMOND acts. The baryon-only branch uses a GR transfer function. Changes
between nested L12 and L13 rates are below 0.071% in all four cases.
This is a single site selected using the initial fields. It cannot
establish convergence of galaxy accretion or a gravity-induced difference.

[Job 1775609](../peak_pilot_noise_1775609/summary.json) compared the
[earlier L10 hierarchy](../peak_pilot_zoom_1775366/README.md) to the new
one. The base noise is unchanged. MUSIC used larger padded patches this
time. After aligning the logged origins, the relative RMS differences in
white noise over the central half-widths were 2.11% at L9 and 2.42% at L10.
Thus the table compares levels within the new hierarchy. Across the two
hierarchies, the LCDM rates at L10 differ by 0.27% and 0.16%.
Check artifacts.sha256 in each directory. Field hashes in products.sha256
refer to /gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_pilot_l13_1775518.

## Angular momentum within each aperture

[Grammar 1775605](../peak_pilot_moments_1775605/summary.json) grouped
512 L13 cells into each L10 volume and used the actual centre of mass and
bulk velocity of each group. The vector sum of the orbital and internal
terms reproduced the direct L13 moment in all four cases. The table gives
norms of specific angular momentum in physical kpc km/s. The final column
averages the internal norms before cancellation.

| Input | Radius | Total | Net internal | Mean local internal |
|---|---:|---:|---:|---:|
| QUMOND | 0.78125 | 1.91006e−5 | 1.52e−9 | 2.34e−9 |
| QUMOND | 1.56250 | 3.62627e−5 | 1.51e−9 | 2.25e−9 |
| LCDM | 0.78125 | 0.94207 | 1.33e−4 | 0.01908 |
| LCDM | 1.56250 | 0.94773 | 1.59e−5 | 0.01900 |

The net internal vector has less than 0.015% of the total magnitude
in each aperture. The LCDM local moments largely cancel. These are
initial moments of the selected volumes. Their boundaries and the
initial velocity field affect the result well before any disc forms.
