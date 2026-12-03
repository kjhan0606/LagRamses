# DDO 154 feature in the published THINGS curve

We recovered 61 velocities and their plotted errors at 6.5″ intervals from the vector paths in de Blok et al. Figure 15. The velocity bounds drawn in the separate Figure 46 mass-model panel reproduce those speeds and errors within 0.102 and 0.032 km/s, respectively. The plotted errors average 2.398 km/s, consistent with the 2.40 km/s total error in Table 7. The corresponding secondary corpus contains a mean error of 0.131 km/s, consistent with the paper's formal fit error of 0.13 km/s. Its velocities also differ from the original figures by up to 5.01 km/s at 383.5″. The analysis uses the Figure 15 velocities and errors. [De Blok et al., Figures 15 and 46 and Table 7](https://arxiv.org/html/0810.2100) · [Secondary corpus](https://zenodo.org/records/19563417)

The same two preselected radius sets enter the comparison. Reconstruct physical radii at 4.04 Mpc and interpolate each reduction's speed linearly from its angular grid before forming the three-point contrast in $\log_{10}(V^2/R)$. The error box varies each contributing native THINGS speed within its plotted error and takes the extrema of the full logarithmic contrast. [Contrast and error convention](../ddo154_feature_uncertainty_20261203/README.md)

| Radius convention | SPARC contrast | Iorio corrected contrast | THINGS contrast | THINGS ringwise error box |
|---|---:|---:|---:|---:|
| Catalogue (1.97, 3.95, 5.92 kpc) | +0.1054 dex | +0.1039 dex | +0.0455 dex | −0.0438 to +0.1384 dex |
| Original angles (120″, 240″, 360″) | +0.1057 dex | +0.1143 dex | +0.0838 dex | −0.0089 to +0.1797 dex |

At catalogue radii the THINGS central contrast lies inside the photometry-calibrated spherical NFW reference range of +0.0363 to +0.0468 dex. Both THINGS error boxes include zero. The larger nominal contrast in the other reductions therefore depends on the rotation-curve input. The error boxes have no joint confidence level. The THINGS and Iorio reductions share VLA observations, so their contrasts do not form independent detections. [Photometric NFW reference](../ddo154_photometric_halo_20261203/README.md) · [Shared data provenance](../ddo154_littlethings_inputs_20261202/README.md)

Iorio's pressure correction changes the contrast by −0.0074 dex at catalogue radii and +0.0067 dex at the original angles. We rescaled the published pressure contribution $V_c^2-V_r^2$ by a common factor from zero to two, preserving its radial shape and the tabulated rounding at unit scale. The resulting contrasts span +0.0977 to +0.1113 dex at catalogue radii and +0.1076 to +0.1201 dex at the original angles. The difference from the nominal THINGS contrast persists throughout that sensitivity range. This isolates the amplitude of Iorio's pressure correction. A different radial pressure profile, tilted-ring geometry, gas thickness, or density source requires a separate test. [Iorio et al., section 4.3](https://arxiv.org/html/1611.03865) · [All ring values and sensitivity results](summary.json)

Reproduce this result with the original [de Blok et al. arXiv source archive](https://arxiv.org/src/0810.2100). The script reads the relevant vectors as text and verifies the two PostScript hashes. Run it from the lagRamses checkout.

The adopted inclination from the summary panel supports a separate projection sensitivity on both radius assignments. [Inclination results](../ddo154_things_inclination_20261203/README.md)

```sh
python provenance/tools/ddo154_things_feature.py \
  /path/to/deblok-src.tar \
  provenance/results/ddo154_feature_uncertainty_20261203/summary.json \
  ../../data/littlethings/iorio2017/ddo154_onlinetab.txt \
  ../../data/things_corpus_19563417/rotation_curve_corpus_v7.json \
  NEW_SUMMARY.json
```
