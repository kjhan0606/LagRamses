# Omitted stellar map B leads to a false halo decision at vanishing noise

Grammar 1759223 used 9d0602c2 and the same templates as the [rotation-rate mixture](../ngc1744_rates_1759212/README.md). For each QUMOND injection remove its stellar map from both libraries. The [test](../../tools/ngc1744_limit.py) uses the exact synthetic coefficients without injected noise. At each assumed error scale, it checks the log likelihood ratio both directly and by separating the nearest-distance term from the weights of neighbouring templates. In the limit of small errors the nearest distance determines the class for these unequal minima.

| Case B statistic | Adjacent correlation | Nearest QUMOND | Nearest halo |
|---|---:|---:|---:|
| Third alone | 0 | 0.04264 | 0.03836 |
| Third and bends | 0 | 0.04288 | 0.04071 |
| Third alone | 0.368 | 0.03324 | 0.02993 |
| Third and bends | 0.368 | 0.03357 | 0.03297 |

Distances use the ring correlation matrix before division by sigma. In all four B comparisons the nearest halo uses stellar reconstruction C, halo pattern speed 10 km s⁻¹ kpc⁻¹, contrast 0.30 and endpoint angle 22.5°. The nearest remaining QUMOND map is D. Adding bends reduces the distance disadvantage but does not reverse the result. The zero-noise class is QUMOND for A, C and D. C and D give nearly identical templates, so treating them as independent tests would overstate generalization.

[Map B](../../ngc1744_photometric_centres.md) translates the P3 stellar map to the gas centre while preserving its mass. C also reconstructs the light at that origin. [A, B and C](../ngc1744_centres_1751479/products/budgets.csv) share the same mass budget and nominal NFW monopole. The failure depends on which stellar reconstructions the classifier admits. It cannot identify the true centre, establish a preference for a halo, or isolate translation from every other modelling uncertainty. A realistic follow-up should constrain the centre and reconstruction using photometry independently of kinematics and test the result across distinct galaxies.

[Distances and log odds](products/limits.csv)
