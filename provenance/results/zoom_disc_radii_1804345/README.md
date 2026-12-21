# Sampling the parent halo at the radii of the disc comparison

At redshift zero we counted collisionless parent particles inside spheres around the same five centre estimates used in the [halo mass inventory](../zoom_apertures_1804240/). Each halo uses the physical radii of its photometric anchor. NGC 2403 and NGC 7793 use all 73 and 46 radii in the SPARC mass-model catalogue, respectively. NGC 1744 uses six outer annuli at 120 to 200 arcsec assuming 9.3 Mpc. DDO 47 uses seven outer annuli at 120 to 210 arcsec assuming 5.2 Mpc. The two outer-annulus selections come from the baryonic map studies. The measurement uses radii only. The candidate haloes were selected by photometry and have no demonstrated galaxy counterpart.

| Group | Anchor | Outermost radius (proper kpc) | Enclosed parent count across five centres | Equivalent number of finest CDM particle masses |
| ---: | --- | ---: | ---: | ---: |
| 434 | NGC 2403 | 20.87 | 134–138 | 548,864–565,248 |
| 451 | NGC 2403 | 20.87 | 199–204 | 815,104–835,584 |
| 470 | NGC 1744 | 9.02 | 25–28 | 102,400–114,688 |
| 487 | NGC 7793 | 7.87 | 6–19 | 24,576–77,824 |
| 503 | NGC 7793 | 7.87 | 17–20 | 69,632–81,920 |
| 1059 | DDO 47 | 5.29 | 4–13 | 16,384–53,248 |

The conversion assumes the cosmic CDM fraction and multiplies the parent count by 4096 for the level-12 zoom. All six outer apertures enclose less than one million such particle masses. The one-million target applies to the whole evolved galaxy halo. Counts in the parent cannot predict the eventual counts of stars and gas or the force accuracy. The actual hydrodynamic zooms must measure radial force convergence separately.

The CSV includes every enclosed count and mass equivalent. Grammar job 1804345 verified all 30 parent counts at the halo boundary and the corresponding radii to the 245th particle against the previous job. The calculation generated no snapshots. The input manifest refers to the Grammar working directory. The output checksums cover the result and scripts archived here.
