# UGCA 442 kinematic coverage and angular resolution

UGCA 442 ranks fourth in the [baryonic feature screen](../sparc_baryon_feature_screen_20261203/README.md). Its selected Newtonian baryonic acceleration contrast is +0.171 dex at a disc mass-to-light ratio of 0.5 and ranges from +0.166 to +0.177 dex at the three tested ratios. Gas supplies 85% of the inward baryonic force at the middle ring for the nominal ratio.

| Ring | Radius (kpc) | Radius (arcsec) | SPARC speed (km/s) |
| --- | ---: | ---: | ---: |
| Inner | 1.26 | 59.75 | 28.60 ± 1.82 |
| Middle | 2.96 | 140.35 | 49.00 ± 1.91 |
| Outer | 4.65 | 220.49 | 56.40 ± 3.12 |

At the SPARC distance of 4.35 Mpc the triplet lies within the full 19.92–300.15 arcsec catalogue curve. The radii are consistent with nominal angular rings of 60, 140, and 220 arcsec. Côté et al. give a maximum rotation-curve radius of 3.64 kpc at 2.5 Mpc, corresponding to 300.32 arcsec. Their Table 2 lists a 40 × 40 arcsec ATCA beam for UGCA 442. Their final curve includes a pressure-support correction and incorporates long-slit Hα velocities in its inner part. The innermost selected ring maps to 0.72 kpc at their distance and overlaps the stated Hα radial reach. The SPARC table does not identify the tracer of each entry. [SPARC mass-model table](https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt) · [Côté et al. 2000, Section 3, Figure 2, and Tables 2–3](https://doi.org/10.1086/316883)

The SPARC observed contrast is **+0.082 dex**. It uses the middle-ring `log10(V²/R)` minus the line through the two end rings in log radius, with weights (−0.346, 1, −0.654). First-order propagation of the quoted speed errors with diagonal covariance gives **0.050 dex**. Allowing each speed to vary within its quoted error bar gives the exact corner envelope [−0.002, +0.167] dex. This envelope has no assigned confidence level. A uniform speed rescaling from a common inclination cancels in the contrast at fixed catalogue radii. At fixed line-of-sight speed, shifting the central inclination alone from 64° to 57° or 71° would change the contrast by +0.060 or −0.044 dex, respectively. This last calculation illustrates sensitivity to radius-dependent errors. It gives no measurement of a warp or prior on that error.

## Independent H I observations

The LVHIS ATCA observations report 52.2 Jy km/s, consistent with the integrated HIPASS flux of 50.1 ± 5.3 Jy km/s. Their Table 9 rotation-curve row cites Côté et al. for the 57.8 km/s maximum and 6.2 kpc extent at the LVHIS distance of 4.27 Mpc. The shared curve extends to about 300 arcsec. The independent LVHIS maps show deviations from regular rotation towards the southern, receding side. The outer selected ring is 16.5 arcsec beyond the LVHIS H I radius at the 1 solar mass per square parsec isophote. This threshold gives a gas surface-density scale. The velocity or gas coverage limit must be measured from a mask or cube. [Koribalski et al. 2018, Tables 4, 6 and 9 and Section 5.2.3](https://arxiv.org/html/1904.09648)

For the reported LVHIS cube, the Gaussian beam is 80.4 × 46.5 arcsec at PA 2.72°, and the channel width is 4.0 km/s. Projecting the beam covariance onto the disc axes and dividing the projected minor-axis width by `cos(i)` gives the following scales at the SPARC distance. The table reports marginal Gaussian FWHM, with the beam position angle and disc position angle measured east of north. [LVHIS cube metadata in Table A1](https://academic.oup.com/view-large/368011457)

| Beam and geometry | Width along disc major axis (arcsec on sky) | Widths along major / minor disc axes (kpc in disc plane) | Adjacent gaps along major axis (FWHM) |
| --- | ---: | ---: | ---: |
| Côté beam, kinematic PA 228°, inclination 64° | 40.0 | 0.84 / 1.92 | 2.02 / 2.00 |
| LVHIS beam, kinematic PA 228°, inclination 64° | 65.5 | 1.38 / 3.17 | 1.23 / 1.22 |
| LVHIS beam, H I isophote PA 43°, inclination 67° | 68.3 | 1.44 / 3.40 | 1.18 / 1.17 |

The original major-axis sampling is finer relative to the chosen interval. In the LVHIS configuration, adjacent rings have gaps of roughly one projected beam width and the deprojected minor-axis width is comparable to the full 3.39 kpc window. These geometry calculations establish the scales over which to model beam smearing. The effect on a fitted curve depends on the position-dependent H I emission, velocity gradient, line profile, and ring estimator.

The SPARC triplet is now an inspected candidate with modest statistical precision. It can test an observation model that includes the beam, survey mask, and radius-dependent geometry if the resolved H I products are obtained. Independent validation of the ΛCDM–QUMOND separation still needs a separate curve and its covariance or a new observation with a predeclared extraction and scoring rule.

## Reproduction

```sh
python3 provenance/tools/ugca442_sparc_kinematics.py /path/to/data/sparc NEW_SUMMARY.json
```

The [output](summary.json) preserves the table hashes and numerical results. The catalogue selects the radial window from the baryonic components before using the observed speeds. The reported beam widths use the published beam metadata and do not fit the H I cube.
