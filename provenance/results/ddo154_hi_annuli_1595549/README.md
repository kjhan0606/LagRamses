# DDO 154 H I map flux and annular surface density

Grammar job 1595549 completed in two seconds with exit code 0 at source revision `a39108ef4b2283662d3c4a82d142ac5d903fc176`. It measured both LITTLE THINGS maps in 30 arcsec rings at the SPARC distance of 4.04 Mpc. The four cases use inclinations of 64.0° and 67.9° and PA 226.1°. [Input provenance](../ddo154_littlethings_inputs_20261202/README.md) · [Annular measurements](annuli.csv)

| Map | Whole-map flux (Jy km/s) | Whole-map H I mass (solar masses) | H I mass within 420 arcsec at 64.0° | H I mass within 420 arcsec at 67.9° |
| --- | ---: | ---: | ---: | ---: |
| Natural | 79.22 | 3.046 × 10⁸ | 2.782 × 10⁸ | 2.699 × 10⁸ |
| Robust | 88.65 | 3.409 × 10⁸ | 3.040 × 10⁸ | 2.952 × 10⁸ |

The robust map is 1.0% below the Hunter et al. reference flux and 15.6% below the combined DRAO and VLA value. The natural map is 1.8% above the value inferred from Iorio et al. and 24.6% below the combined value. These are flux differences between data products, not statistical confidence intervals. With 67.9° and the robust map, the 300–330 arcsec ring contains about 0.70 solar masses of H I per square parsec. Its radial interval of 5.88–6.46 kpc brackets the last selected SPARC radius (5.92 kpc). [Flux comparisons](summary.json)

The map flux differs by weighting, masking and baseline coverage. The chosen ellipse includes about 87–91% of the flux summed over the whole images, depending on weighting and inclination. The remaining pixels contribute to the whole-map sum but were not classified as galaxy emission here. The maps use zero for blanked pixels and the annuli assume constant geometry. Hydrogen only is reported. The two maps provide sensitivity cases for the gas source. An adopted source still needs a justified radial continuation, warp and thickness treatment, and a check of the resulting Newtonian gas force. No DDO 154 force calculation was performed.

The [Newtonian gas-force check](../../tools/ddo154_hi_force.py) takes these annuli as mass inputs without adjusting their normalization to the rotation curve. It applies SPARC's factor of 1.33 to the H I surface densities once and compares signed squared gas speeds at ten radii spanning 1.48–5.92 kpc. Its scenarios vary the map, fixed inclination, treatment of negative intensities, sheet height (0.1 or 0.3 kpc), and radial continuation past 420 arcsec. The exponential continuation uses a 1.65 kpc scale as a sensitivity case based on the older 1.4 arcmin outer scale length. It does not infer missing outer gas from the observed velocities. [SPARC mass-model convention](https://arxiv.org/html/1606.09251) · [Outer H I profile](https://adsabs.harvard.edu/pdf/1989ApJ...347..760C)
