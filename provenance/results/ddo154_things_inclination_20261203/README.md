# DDO 154 inclination sensitivity on the matched feature radii

We recovered the adopted inclination line from the original grayscale image in de Blok et al. Figure 81. The angular axis uses the published 0″–400″ ticks, and the inclination axis uses the 40°, 60°, and 80° ticks. A guide marked on the thick adopted curve selects the dark pixels within 1.6 pixels vertically in each sampled column. All 157 selected columns contain ink near the guide. One vertical pixel spans approximately 0.93°. Around the catalogue feature, the adopted inclination rises from about 65° at the inner radius to 70° at the middle radius before returning to 65°. Iorio et al. adopt a constant inclination of 67.9°. [De Blok et al., Appendix and Figure 81](https://arxiv.org/html/0810.2100) · [Iorio et al., Table 2 and section 4.3](https://arxiv.org/html/1611.03865)

We retain the Figure 15 rotation speeds and use the Figure 81 inclination as a projection sensitivity. At each native ring, we keep $V_{\rm THINGS}\sin i_{\rm THINGS}$ fixed and divide by $\sin 67.9^\circ$. We then interpolate the velocities to the same physical radii and evaluate the three-point contrast in $\log_{10}(V^2/R)$. The Figure 81 vertical velocity bar at 383.5″ has a midpoint near 46.7 km/s. Figure 15 gives 51.7 km/s at the same angle. The published plots therefore provide different velocity values at the outer edge. The exercise combines the two published inputs conditionally and leaves the position angle, velocity-field sampling, pressure model, and mass profiles fixed. [Figure 15 velocities](../ddo154_things_feature_20261203/README.md)

| Radius convention | Published THINGS contrast | THINGS at 67.9° | THINGS one-pixel trace bounds | Iorio rotation before pressure correction | Iorio circular after pressure correction |
|---|---:|---:|---:|---:|---:|
| Catalogue | +0.0455 | +0.0759 | +0.0642 to +0.0876 | +0.1113 | +0.1039 |
| Original angles | +0.0838 | +0.1161 | +0.1036 to +0.1286 | +0.1076 | +0.1143 |

The contrasts are in dex. The inclination projection closes about 46% of the catalogue-radius difference between the published THINGS contrast and the uncorrected Iorio rotation contrast. At the original angles the projected THINGS contrast falls within 0.009 dex of the Iorio rotation contrast. The one-pixel bounds vary each native inclination in the selection independently by one vertical pixel. The bounds measure digitization sensitivity and leave the fitted inclinations, ring memberships and kinematic covariance unpropagated. These results quantify how the combination of radius and inclination choices can change the feature used in a gravity comparison. [Numerical results and source hashes](summary.json)

The [script](../../tools/ddo154_things_inclination.py) reads the embedded JPEG and vector velocities from the [original arXiv source](https://arxiv.org/src/0810.2100) as data. Reproduce the result from the lagRamses checkout.

```sh
python provenance/tools/ddo154_things_inclination.py \
  /path/to/deblok-src.tar \
  provenance/results/ddo154_things_feature_20261203/summary.json \
  ../../data/littlethings/iorio2017/ddo154_onlinetab.txt \
  NEW_SUMMARY.json
```
