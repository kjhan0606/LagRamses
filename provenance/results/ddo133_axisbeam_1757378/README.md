# H I orientation at a common nominal beam

Grammar 1757378 at e826c023 convolved the signed robust zeroth moment to the natural restoring beam with the difference of the two Gaussian covariance matrices in pixel coordinates. The discrete kernel moments, total flux and all 36 original robust complex harmonics were checked against the input and [earlier measurement](../ddo133_discaxis_1757363/README.md). The natural map uses the same sky apertures. Beam matching preserves the original map masks and weighting differences in the sense that it cannot reconstruct missing emission. The maps share observations.

Signed angle of the smoothed robust harmonic axis minus the natural axis in degrees, modulo 180 degrees, at assumed PA 20 degrees.

| Centre | 110″ | 121″ | 132″ | 143″ | 154″ | 165″ |
|---|---:|---:|---:|---:|---:|---:|
| P3 | 1.86 | 2.70 | 3.01 | −2.19 | −5.14 | 39.53 |
| Iorio | 2.78 | 3.19 | 6.13 | 83.16 | −36.33 | −24.39 |

Under P3 the 165 arcsec separation remains 36.28 to 39.53 degrees across the three assumed PAs. At PA 20 degrees the smoothed robust and natural amplitudes are 0.109 and 0.119. Under Iorio at 143 arcsec the corresponding amplitudes are 0.014 and 0.078. Here the orientation is especially ill-conditioned. Preserve both quadrature components, including weak signals, and propagate geometry and map choices in any zoom comparison. A phase difference between reductions alone cannot identify a physical twist or determine the halo orientation. The measured line velocities remain withheld.

[Amplitudes and signed angular differences](products/matched.csv)
