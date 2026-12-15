# NGC 1744 stellar reconstruction and placement at fixed mass

Astra recommended completing the crossed comparison before considering any change to the classifier. The [earlier centre experiment](../ngc1744_centres_1751479/README.md) varied both the local coordinates used to reconstruct masked light and the position assigned to the resulting stellar raster. The additional map E completes the design.

| Reconstruction | Raster origin at P3 | Raster origin at H I |
|---|---|---|
| P3 | A | B |
| H I | E | C |

A and C preserve the sky registration of the light. B and E physically translate the raster in opposite directions. Using the same raster origin for two reconstructions need not register the same sky pixels. These artificial translations test sensitivity. Photometry would have to establish which offsets are plausible.

Grammar 1759254 used revision 1c539416. The [script](../../tools/ngc1744_registration.py) computed E on the same 512³ periodic reference grid as the archived A, B and C fields. The gas map and tracer, stellar mass, spherical NFW mass and sampling positions remained fixed. The new source and planes remain on Grammar in the local input slot work/A for E. The annular calculation used a pattern speed of 10 km s⁻¹ kpc⁻¹, damping 0.5 and 96 nominal steps per 10 Myr. Only synthetic velocities entered the comparison.

The [effects](products/effects.csv) use the signed differences of projected coefficients at 60 Myr before taking the RMS over six radii. The third harmonic pools cosine and sine components. The interaction A−B−E+C measures how much the response to the same translation changes with reconstruction. The columns are in km s⁻¹. The h rows use the spherical NFW control. The [distance test](products/distances.csv) instead uses all 216 non-spherical halo templates and three QUMOND templates from A, C and D. Both B and E stay outside that library. The code checks the archived QUMOND features for A, B and C and all eight nearest distances for B.

## What changed

| Third harmonic RMS difference | QUMOND | Baryons plus spherical NFW |
|---|---:|---:|
| Native sky positions A−C | 0.066 | 0.021 |
| Translate P3 reconstruction A−B | 0.932 | 0.394 |
| Translate H I reconstruction E−C | 1.396 | 0.589 |
| Interaction A−B−E+C | 0.756 | 0.316 |

For these maps the third harmonic changes little across the two reconstructions at their native sky positions. Translating either raster gives a much larger change that depends on the reconstructed light distribution. This ordering is specific to the third harmonic. In QUMOND the first harmonic changes by 0.224 km s⁻¹ between A and C and by 0.220 between A and B.

For both translated QUMOND injections the nearest template comes from the halo family in all four combinations of features and ring covariance. With independent rings and bends included, the dimensionless distances for E are 0.06580 to QUMOND and 0.03817 to a halo. The same ordering holds for B as in the [original calculation](../ngc1744_limit_1759223/README.md). The two translations share the same parent data. The test demonstrates sensitivity to missing registration choices in this finite library. It gives no frequency of mistakes on observed galaxies.

Keep measured velocities sealed. End classifier tuning on this galaxy. Require independently constrained registration, matched baryonic accelerations, and held-out galaxies for a physical test. The reference solver and imposed gas history leave open the behaviour of self-consistent cosmological discs.

[Mass and position checks](products/maps.csv) · [Synthetic rings](products/rings.csv) · [Integration diagnostics](products/checks.csv)
