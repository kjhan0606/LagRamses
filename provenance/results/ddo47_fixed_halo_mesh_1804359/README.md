# Mesh sensitivity of the predicted DDO 47 rotation curve at fixed halo parameters

Grammar job 1804359 used the [two gravity meshes](../ddo47_outer_1756508/) and the [wide halo fits](../ddo47_wide_1756630/). For each inclination and halo family we froze the halo fitted to all seven radii and both gas maps on the fine mesh. The stellar mass-to-light ratio in the V band is one in solar units. Each fit uses one common spherical halo. We recovered the halo acceleration by subtracting the Newtonian baryonic acceleration from the total acceleration of the fine-grid halo model. We verified agreement between both gas maps at each radius, then added the same halo acceleration to the coarse baryonic field.

At inclination 37.4 degrees the table gives absolute maxima of the predicted line-of-sight speed differences in km/s. Each maximum runs over seven radii from 3.03 to 5.29 kpc and two correlated reductions of the same H I data. The third numerical column gives the maximum change in the signed speed difference at the same radius and map when the cell width decreases. The maxima in different columns can occur at different radii.

| Halo | Peak at 125 pc | Peak at 62.5 pc | Largest grid shift | Fine acceleration gap exceeds grid shifts |
| --- | ---: | ---: | ---: | ---: |
| NFW | 2.639 | 2.613 | 0.077 | 13/14 |
| Free core radius | 0.508 | 0.464 | 0.077 | 13/14 |
| Core tied to stellar size | 0.889 | 0.846 | 0.077 | 13/14 |

At each radius the signed acceleration gap is log10(g_Q/g_h), where g_h includes baryons and the halo. The last column counts cases where the absolute fine-grid gap exceeds the sum of the absolute coarse-to-fine changes in log10(g_Q) and log10(g_h). Two spacings measure empirical sensitivity and provide no upper bound on the continuum error. The comparison uses static force predictions, and no observed velocities enter. Recovering a halo fitted to the fine QUMOND curve is a degeneracy test. The samples do not give independent detections or a preference between cosmologies.

[All three inclinations](summary.csv) · [Per-radius comparisons](ring_mesh.csv)
