# Reversal response depends on the ring centre

Grammar 1756002 at 1125bda uses the high external Newtonian field from the [direction sweep](../rar_angle_efe_1755896/README.md) and unmodified maps in a 32 kpc periodic cube with 125 pc cells. The 64-ray aperture moves in the midplane while the density and field remain fixed. Every original-centre ring reproduces the archived acceleration within relative tolerance 1e-10 and absolute tolerance 1e-24 m/s².

Peak absolute differences of circular-equivalent speeds between opposite directions, in km/s, span natural and robust H I weighting. The selected axes had the largest peaks at the original centre.

| Galaxy and axis | Original | Stellar centroid | Baryonic centroid | Gas centroid |
| --- | --- | --- | --- | --- |
| DDO 133 y | 0.399–0.405 | 0.320–0.328 | 0.171–0.200 | 0.117–0.149 |
| DDO 168 x | 0.093–0.094 | 0.111–0.113 | 0.027–0.028 | 0.015–0.020 |

For DDO 133 the gas centroid lies about 0.38 kpc from the original centre. Seven of ten rings reverse sign in both maps. A smaller ±125 pc displacement along y preserves all signs but changes the peak to 0.287–0.309 or 0.568–0.579 km/s. For DDO 168 moving 125 pc along +x changes one of three signs in both maps.

The aperture variants test sensitivity. They have no assigned likelihood and do not measure centre uncertainties. Fix or constrain the centre independently of the velocity residuals before using signs. These synthetic reversals cannot establish a detection. The DDO 133 field strength and all directions are hypothetical.

In the [summary](products/summary.csv), shift_kms is the largest absolute change in signed speed difference from the original centre. Projection is the dot product of the shifted and original odd profiles divided by the original squared norm. The odd profile is half the log10 ratio of the opposite inward accelerations. The three-ring bend uses twice its middle residual relative to linear endpoint interpolation. [Ring values](products/rings.csv)
