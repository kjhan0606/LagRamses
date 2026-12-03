# ESO 444-G084 circular-speed provenance and overlap

The seven SPARC speeds match the pressure-corrected ATCA curve in Côté et al. Figure 2(c), page 3041, within 0.042 km/s. Their radii match within 0.010 kpc after multiplying the original 3.50 Mpc radii by 4.83/3.50. The mean of the plotted upper and lower error bars matches the SPARC errors within 0.04 km/s. We measured the data centers and error bars directly from the publisher PDF's vector paths and calibrated the axes using their plotted limits. The paper's Table 3 adopts an inclination of 32°. The figure gives the asymmetric-drift-corrected speeds, and the adopted position angle varies with radius in the warp. [Côté et al. publisher PDF](https://iopscience.iop.org/article/10.1086/316883/pdf) · [Digitized data](cote2000_fig2.csv)

At the 4.60 Mpc adopted for the MeerKAT reduction, six of the seven SPARC rings overlap the published MeerKAT curve. We compare the original SPARC speeds with MeerKAT pressure-corrected circular speeds linearly interpolated to these radii. SPARC is higher by 10.8–21.3 km/s over the six rings. Multiplying all SPARC speeds by sin(32°)/sin(49°) = 0.702 reduces the RMS difference from 16.9 to 5.30 km/s. The remaining scaled SPARC minus MeerKAT residual ranges from −5.80 to +7.09 km/s. An unconstrained single scale gives 0.666 and RMS 5.00 km/s. Both are descriptive tests of a uniform speed scaling. Applying a sine ratio to the full pressure-corrected curve does not constitute a new kinematic reduction. A revised curve needs the line-of-sight velocities, radial geometry, and a consistent drift correction. [MeerKAT kinematic model and Table 5](https://arxiv.org/html/2506.04101v1#S5)

| Observation | Radii at 4.60 Mpc (kpc) | Local log-acceleration contrast (dex) | Propagated diagonal error (dex) |
| --- | --- | ---: | ---: |
| SPARC, full candidate | 1.229 / 2.210 / 4.229 | +0.0561 | 0.0804 |
| SPARC, common coverage | 1.229 / 2.210 / 3.229 | +0.0215 | 0.0582 |
| MeerKAT, common coverage | 1.229 / 2.210 / 3.229 | +0.0105 | 0.0280 |

The last two rows use the next inward SPARC ring as the outer endpoint so both surveys cover the triplet. They quantify the contrast of `log10(V²/R)` relative to the straight line through the endpoints in log radius. For MeerKAT, the interpolation weights enter the propagation from the native ring errors. The tabulated uncertainty uses diagonal native errors and excludes warp and deprojection systematics. In all three cases the measured positive contrast is smaller than this benchmark. The earlier ATCA curve covers the 4.229 kpc endpoint and has a different radial shape from the newer MeerKAT curve. Keep the MeerKAT coverage limit for the matched ESO 444-G084 comparison, and retain the ATCA curve as a kinematic sensitivity case. [Computed comparisons](summary.json)

The exact PDF is preserved locally as `data/mhongoose/eso444-g084/cote2000_AJ120_3027.pdf`. Its hash, the SPARC archive hash, and the MeerKAT input hash are included in the summary.

```sh
python provenance/tools/eso444_kinematics_crosscheck.py \
    /path/to/cote2000_AJ120_3027.pdf /path/to/Rotmod_LTG_official.zip \
    provenance/results/sparc_baryon_feature_screen_20261203/namumba2025_table5.csv NEW_OUTPUT
```
