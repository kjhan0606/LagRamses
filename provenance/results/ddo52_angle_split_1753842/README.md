# Angular sampling of DDO 52 ring medians

Grammar 1753842 completed in 160 s. It repeated the [two uniform methods](../ddo52_spacing_1753853/README.md) with identical baryonic density, sampling three rings on a common 4096-angle grid. Subsets at the original starting angle recover the baryonic, QUMOND and empirical bends and QUMOND minus empirical residual to 1e-12 dex. Each coarser angular count uses all distinct offsets on the dense grid. These are numerical quadrature samples of the same interpolated field. They do not add independent H I data.

Let D be the QUMOND minus empirical bend. The table gives D from the cell-centred method minus D from the face-based method in thousandths of a dex. The original comparison used 64 and 128 angles respectively. The matched comparison uses 4096 in both. [Offset samples in dex](angles.csv) · [Summary in dex](analysis.log)

| H I map | kpc | Original | Matched | Original minus matched |
|---|---:|---:|---:|---:|
| Natural | 0.500 | +0.586 | +1.331 | −0.745 |
| Robust | 0.500 | −2.866 | −1.453 | −1.413 |
| Natural | 0.250 | −2.109 | +0.356 | −2.465 |
| Robust | 0.250 | −0.468 | −0.369 | −0.099 |
| Natural | 0.125 | −2.363 | +0.224 | −2.588 |
| Robust | 0.125 | −7.287 | −0.298 | −6.988 |

At 0.125 kpc the cell-centred 64-point robust result spans 18.62 mdex across starting angles. The zero-offset 2048-to-4096 change is at most 0.130 mdex across both methods and maps on this spatial grid. At 4096 angles D is −20.282 and −20.057 mdex for natural weighting and −19.034 and −19.332 mdex for robust weighting (face, cell). Both methods now give the same ordering of the two reductions. The original reversal in the [64-angle table](../ddo52_bend_controls_1753776/README.md) is sensitive to angular sampling.

These checks address uniform fields. The adaptive fields still use 128 samples. This comparison supplies neither an angular error bound for the adaptive results nor a correction to the frozen observational score. Recheck any interpretation of projected terms or gas filtering at sparse angles before attributing them to a physical mode.
