# Can the stellar isophotes resolve the gas inclination change in NGC 1672?

We used the NASA/IPAC [S4G profiles for NGC 1672](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1672/P3/). The [pipeline description](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html) identifies the fixed-centre profiles with free ellipticity and position angle. The [column definitions](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/s4g_col.dat) specify the ellipticity, formal error, image position angle, and angular semimajor axis. The 2 arcsec profiles sample all three model radii within 0.001 arcsec and all six fits have stop code zero.

| IRAC band | b/a at 120 arcsec | b/a at 152 arcsec | b/a at 184 arcsec | Formal error in b/a at 152 arcsec | Absolute PA change from 120 to 152 arcsec |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3.6 μm | 0.476 | 0.859 | 0.865 | 0.0198 | 84.2° |
| 4.5 μm | 0.455 | 0.856 | 0.825 | 0.0267 | 82.2° |

The angles are measured within each image, modulo 180°. For a thin circular ring with b/a = cos(i), increasing the inclination from 42.6° by 0.6175° reduces b/a by 0.00734 at the middle radius. The two single-isophote formal errors exceed this change by factors of 2.70 and 3.63. The comparison concerns the particular warp that produces overlap in the [velocity predictions](../ngc1672_beam_shape_1802903/). It sets neither a general discrimination threshold nor a joint inclination uncertainty. The radial and interband error covariances and the correspondence between stellar and gas geometry are unknown. Stellar structure can change an isophote even at fixed gas inclination.

The 6 arcsec profiles in summary.json use the nearest measured isophotes at 120, 150 and 186 arcsec. The middle 3.6 μm fit has stop code 2. We do not combine these fits with the 2 arcsec profiles. Job 1803453 read only the four photometry tables. The file names in inputs.sha256 are relative to the public P3 directory and to the Grammar run directory. No additional kinematic measurements entered the analysis.
