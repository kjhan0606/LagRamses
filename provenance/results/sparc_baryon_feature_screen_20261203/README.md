# SPARC candidate screen for local baryonic features

We ranked galaxies using the Newtonian baryonic accelerations in the SPARC mass models and the [log-radius contrast used for NGC 2403](../ngc2403_external_halo_1324385/README.md#local-acceleration-contrasts). The code reads radii and the signed gas, disc, and bulge contributions. For each component the signed square of its tabulated speed contributes to the radial acceleration, with the corresponding stellar mass-to-light factor where applicable. Observed velocities, their errors, and gravity-model fits do not enter the score. [SPARC data](https://astroweb.case.edu/SPARC/) · [Screening code](../../tools/sparc_baryon_feature_screen.py)

The exploratory subset requires distance at most 15 Mpc, inclination from 30° to below 70°, and SPARC quality 1 or 2. Of 175 galaxies, 48 meet these criteria and 43 supply an eligible triplet. The two end rings are one, two, or four row spacings from the central ring on either side. The innermost ring is at or beyond 1 kpc, and the radial span is 0.5–4 kpc. Each sampled baryonic acceleration must be inward and correspond to a baryonic circular speed of at least 10 km/s under each of the three disc M/L values, 0.3, 0.5, and 0.7. Bulge M/L is 0.7. At each triplet we require a common contrast sign across the three disc M/L choices and take the minimum absolute contrast as its score. Each galaxy is ranked by its strongest qualifying triplet. The score also responds to the curvature of a smooth profile. Observation-specific angular resolution, geometry, and velocity systematics need separate checks.

| Rank | Galaxy | Left / center / right (kpc) | Score (dex) | Signed gas force fraction at center, disc M/L 0.5 |
| ---: | --- | --- | ---: | ---: |
| 1 | ESO 444-G084 | 1.29 / 2.32 / 4.44 | 0.183 | 0.84 |
| 2 | NGC 2903 | 1.92 / 3.20 / 5.76 | 0.182 | 0.006 |
| 3 | DDO 64 | 1.09 / 1.88 / 2.98 | 0.168 | 0.63 |
| 4 | UGCA 442 | 1.26 / 2.96 / 4.65 | 0.166 | 0.85 |
| 5 | DDO 154 | 1.97 / 3.95 / 5.92 | 0.126 | 0.91 |

The SPARC score for NGC 2403 is 0.038 dex. This is the baryonic contrast in the catalogue mass model. The [archived NGC 2403 field analysis](../ngc2403_external_halo_1324385/radial_contrast.json) measures the different quantity QUMOND minus NFW using the FR02 density reconstruction. [Full ranking](ranking.csv)

## Observational priorities

**DDO 154 is the first target for the prepared fixed-source comparison.** Both SPARC and the original Carignan and Beaulieu radius scales place all three rings within the Iorio et al. velocity and gas coverage. At 4.04 Mpc the original angular radii 120″, 240″, and 360″ correspond to 2.35, 4.70, and 7.05 kpc. The published SPARC rotation velocities give a local log-acceleration contrast of +0.105 dex at the catalogue radii and +0.106 dex at the original angular radii. Linearly interpolating the Iorio pressure-corrected circular speeds in angle gives +0.104 and +0.114 dex, respectively. First-order propagation of the published diagonal ring errors gives uncertainties of about 0.017 dex for SPARC and 0.032 and 0.058 dex for the two Iorio comparisons. The estimates share observations within each curve and have unmodelled radial covariance. The agreement in sign motivates computing the effect of the reconstructed gas feature on the two gravity predictions. [Kinematic inputs and radius conventions](../ddo154_littlethings_inputs_20261202/README.md) · [Prepared matched field solves](../ddo154_fixed_source_inputs_20261202/README.md)

**ESO 444-G084 is the first new gas-rich candidate to audit.** The selected SPARC window corresponds to 1.23, 2.21, and 4.23 kpc at the 4.60 Mpc adopted by Namumba et al. Their MeerKAT curve uses 3D tilted-ring modelling and extends to 3.87 kpc. The candidate's outer ring exceeds that limit by 0.36 kpc. The overlap also crosses a warp near 1.8 kpc, with modelled radial motions as high as approximately 20 km/s farther in. The mean kinematic inclination is 49.0° compared with 32.0° in SPARC. The MeerKAT geometry and pressure correction must accompany any new comparison. The archived Table 5 CSV preserves the numerical rotation speeds, circular speeds, and authors' errors with no extra extrapolation. A separate MHONGOOSE analysis reports deeper H I surface-density profiles for this galaxy. Surface-density coverage and circular-speed coverage are separate requirements. [Namumba et al., Table 5 and Section 5](https://arxiv.org/html/2506.04101v1#S5.T5) · [Veronese et al.](https://arxiv.org/abs/2606.18104)

NGC 2903 is useful for testing whether a stellar mass feature can be distinguished from bar-driven streaming, which contaminates part of the selected window. DDO 64 remains a candidate for checking beam size and the underlying gas maps. NGC 1560 provides a literature example for testing the feature statistic on multiple reductions. It is outside the local SPARC inventory, and its reported feature depends on the reduction. [THINGS NGC 2903 kinematics](https://doi.org/10.1088/0004-6256/136/6/2648) · [Ko et al.](https://doi.org/10.1093/mnras/staf2004)

The [UGCA 442 kinematics and beam check](../ugca442_kinematics_20261203/README.md) identifies the original ATCA coverage and measures a SPARC local contrast of +0.082 dex with a diagonal uncertainty of 0.050 dex. The independent LVHIS beam is comparable to the selected ring spacing. Its published kinematic summary adopts the original rotation-curve result.

The [ESO 444-G084 mask and flux audit](../eso444_mhongoose_hi_20261203/README.md) now supplies measured H I profiles at two resolutions and both literature geometries.

The [kinematic provenance check](../eso444_kinematics_crosscheck_20261203/README.md) traced the SPARC curve to the original ATCA measurements. It found that a single speed rescaling leaves radius-dependent differences from the MeerKAT curve, and that the observed local contrast is smaller than the propagated catalogue errors.

## Reproduction

```sh
python provenance/tools/sparc_baryon_feature_screen.py /path/to/data/sparc NEW_RANKING.csv
```

The two input SHA-256 values are recorded in [sparc.sha256](sparc.sha256). The MeerKAT CSV copies the four numeric columns from the HTML figure with ID `S5.T5` in the cited version. This screen uses archived data and changes the order in which the candidates should be checked.
