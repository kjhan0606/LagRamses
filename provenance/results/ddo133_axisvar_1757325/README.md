# Orientation and radial twist in recovered DDO 133 velocities

The [twelve halo perturbations](../ddo133_axisgrid_1757302/README.md) share density contrast 0.15. At each radius, centre, beam, noise placement and age subtract the mean of the four by three grid. Average the centred coefficients over twist steps to get the axis term and over middle axes to get the step term. The interaction is the residual after removing both terms. Verify that the squared norms add to the total and recover pure axis, step and interaction inputs in three manufactured tests.

C1 is the first cosine coefficient in km/s. The third harmonic uses the vector norm of both components in km/s. Bend uses minus the second difference of log10 C1 across adjacent radii in dex. Each power is averaged over all placements and available radii. The denominator for the RMS ratio is the RMS paired difference between QUMOND and the spherical halo under identical noise. No template distances or acceptance thresholds enter this statistic.

A small mean step term can coexist with a substantial interaction if the sign of the twist response depends on orientation. These shares describe the selected grid with equal weights. They do not estimate population variance. Reused noise and common gas model assumptions preclude an independent detection claim.

Grammar 1757325 at d3a81b0d measured the following shares in percent and dimensionless RMS ratios.

| Myr | Metric | Axis | Step | Interaction | RMS ratio |
|---|---|---:|---:|---:|---:|
| 32.5 | C1 | 88.29 | <0.01 | 11.71 | 0.624 |
| 32.5 | Third | 84.01 | <0.01 | 15.98 | 0.383 |
| 32.5 | Bend | 69.67 | 0.02 | 30.32 | 0.430 |
| 87.5 | C1 | 91.16 | 0.02 | 8.82 | 0.607 |
| 87.5 | Third | 93.90 | <0.01 | 6.10 | 0.408 |
| 87.5 | Bend | 71.44 | 0.14 | 28.42 | 0.271 |

The axis accounts for the largest share at each epoch. The orientation-dependent twist response is relatively strongest for bends. Use these results alongside the [paired classifications](../ddo133_axisscore_1757313/README.md).

[Full precision](products/summary.csv) · [Individual views](products/views.csv)
