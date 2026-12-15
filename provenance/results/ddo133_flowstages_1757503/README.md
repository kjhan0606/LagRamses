# Which observation step moves the largest DDO 133 bend?

The [refined gas histories](../ddo133_beamflow_1757419/README.md) fix all gravity and fluid assumptions. The new reduction must reproduce the conservation ledger byte for byte and the 120 original arrays to absolute tolerance 1e-10. There are 48 vectors per centre, law and beam, from four gravity maps and twelve epochs. Each vector contains four overlapping bends in twice the log10 first cosine coefficient ratio. No observed rotation curve enters.

1. Intrinsic uses 128 azimuths about the assumed physical centre.
2. Sample interpolates the same flow at 256 azimuths, still about that centre.
3. Offset moves the aperture centre to P3. The P3 case checks the identity. The Iorio flow is sampled about a sky position 18.88 arcsec away.
4. Mean uses the beam-weighted line centroid in each sky aperture. Fit each ring with equal azimuthal weights and a constant plus the cosine and sine terms at orders 1, 3 and 5.
5. Weighted changes the least-squares weights to the square of the output integrated intensity. This is the local velocity sensitivity of an isolated fixed-width Gaussian with uniform spectral noise in the wide-band limit.
6. Final fits the actual noiseless mixture of Gaussian lines over the sampled channels. The last increment includes non-Gaussian line shapes and the nonlinear fit.

For each step after intrinsic, project the increment onto the final minus intrinsic vector pooled across all 48 cases, dividing by the squared norm of that vector. These signed shares sum to unity and can be negative when successive effects cancel. They depend on the order of the operators. They are not independent variance fractions. Peak agreement counts an exact match of the location of maximum absolute bend to the cold circular prediction. No amplitude cut or sign criterion enters that count.

Grammar 1757503 at c100f4ae completed in 56 seconds after correcting a ring and azimuth broadcasting error in 1757476. The coordinate check recovers all 256 azimuths and six input radii after reversing each offset. The 120 reference arrays and ledger passed the comparison.

| Centre | Halo | Beam | Intrinsic | Sample | Offset | Mean | Weighted | Final |
|---|---|---|---:|---:|---:|---:|---:|---:|
| P3 | NFW | Natural | 2 | 2 | 2 | 14 | 19 | 19 |
| P3 | NFW | Robust | 2 | 2 | 2 | 7 | 9 | 9 |
| P3 | DC14 | Natural | 24 | 24 | 24 | 24 | 20 | 20 |
| P3 | DC14 | Robust | 24 | 24 | 24 | 24 | 20 | 20 |
| Iorio | NFW | Natural | 45 | 45 | 46 | 39 | 1 | 1 |
| Iorio | NFW | Robust | 45 | 45 | 46 | 45 | 28 | 29 |
| Iorio | DC14 | Natural | 0 | 0 | 0 | 0 | 48 | 48 |
| Iorio | DC14 | Robust | 0 | 0 | 0 | 0 | 48 | 48 |

With Iorio and the natural beam, intensity weighting loses 38 NFW peak matches and gains none. For DC14 it gains 48, yet the final vectors all have negative dot product with the corresponding cold vector. Only 44 of 192 component signs agree. The natural-beam DC14 negative dot count moves from 6 to 47 at the aperture offset and reaches 48 after beam averaging. Location alone can therefore produce misleading agreement. The last nonlinear line-fit increment contributes less than one percent in signed projection in all eight blocks. This does not constrain noise sensitivity.

Carry the extraction method, sky centre and intensity weights through both model predictions. The four maps and twelve epochs are correlated settings of a single prescribed disc. None of these counts gives a detection rate for independent galaxies.

[Stage counts and changes](products/summary.csv) · [Bend vectors](products/bends.csv) · [Coefficients](products/tracks.npz) · [Ledger](products/audit.csv)
