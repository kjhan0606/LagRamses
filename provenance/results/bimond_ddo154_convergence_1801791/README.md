# Do the DDO 154 branch differences survive a larger periodic box?

The [original grids](../bimond_ddo154_convergence_1801765/) and the [40 kpc](../bimond_ddo154_disc_1801790/3/) and [80 kpc](../bimond_ddo154_disc_1801790/4/) grids use the same prescribed stellar and gas profiles. For each of 13 radii from 2.35 to 5.88 kpc, we divide the ordinary circular speed of the rational positive-coefficient branch by the speed of the opposite-sign branch on the same mesh. The latter reduces to QUMOND at zero twin mass. The percentage excess is 100 times the ratio minus one, with the subtraction inside the multiplication.

| Test | Twin to ordinary mass | Excess on second grid (%) | Largest change at one radius (percentage points) |
| --- | ---: | ---: | ---: |
| 40 kpc, 128³ to 256³ | 0 | 1.327–2.162 | 0.241 |
| 40 kpc, 128³ to 256³ | 0.25 | 1.136–1.889 | 0.237 |
| 40 to 80 kpc at 312.5 pc spacing | 0 | 1.454–2.435 | 0.075 |
| 40 to 80 kpc at 312.5 pc spacing | 0.25 | 1.262–2.151 | 0.075 |

At both unequal mass ratios, the smaller branch excess in each comparison exceeds the grid-to-grid change at every radius. Both branches reproduce the Newtonian baryonic circular speed at equal sector densities. The tests bound the measured changes between the available grids. They do not determine the isolated continuum solution or a cosmological twin density.

On the [two 256³ grids](../ddo154_radial_slope_1802236/slopes.csv), an overall speed rescaling reduces the rational-to-QUMOND discrepancy to at most 0.096 and 0.108 quoted observational error widths (40 and 80 kpc, respectively). The analogous maxima for the nominal SPARC-mass NFW model against QUMOND are 2.593 and 2.680. Allowing an additional power-law slope reduces those maxima to 0.419 and 0.341. The largest adjacent-triplet values are 0.065 and 0.047. These are descriptive differences between model predictions, conditional on the adopted mass profiles and halo. The scaling and slope serve as diagnostics. [All ring speeds and photometric halo assignments](../ddo154_speed_scale_1801969/)

Grammar jobs 1801790_4, 1801791, 1801969 and 1802236 completed successfully. All four artifact manifests passed in the original directories. The 80 kpc native manifest includes the compiled shared library stored on Grammar. The compact archive includes the source revision, numerical results and its checksum.
