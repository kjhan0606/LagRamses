# DDO 133 odd modes of gas density and gravity

Grammar 1754407 used 3b12356. The first attempt 1754389 stopped because the new extractor used the full mesh centre on a cropped force plane. The corrected extractor uses the stored dimensions, checks all coordinates and reproduces the original m = 2, 4 force coefficients. The even-only control reproduces the [previous third harmonics](../ddo133_timescan_1754315/) within 1e−10 km/s. Rotating all imposed perturbations by π reverses the odd modes. As expected the resulting complex third harmonics agree within 2.5e−15 km/s.

The [H I measurements](products/density.csv) use twice the signed flux-weighted mean of exp(−imφ) in each 11 arcsec annulus. The norm across six rings for m = 1 at PA 20° is 1.415 (robust) or 1.247 (natural) about P3. About the alternative centre it drops to 0.577 or 0.490. Both reductions use the same visibilities. The norms are dimensionless and do not measure the fractional mass of a single ring.

The gas experiments keep the robust P3 field at PA 20°, a fixed DC14 halo and closed edges. We assume a common pattern speed for all harmonics. The table gives the change in the six complex QUMOND minus DC14 third harmonics relative to forcing by modes 2 and 4. We take the norm after subtracting the two vectors. The ranges cover both pressure profiles.

| Myr | Add 1, 3, 5 (km/s) | Add 3, 5 (km/s) |
|---:|---:|---:|
| 30 | 0.102–0.103 | 0.0064 |
| 60 | 0.234–0.235 | 0.021 |
| 90 | 0.752–0.759 | 0.037–0.039 |
| 120 | 0.747–0.755 | 0.036–0.038 |

At 120 Myr the norm of the contrast itself changes little despite the change in the vector. Amplitude alone misses shifts of phase and radial structure. The response depends strongly on including m = 1. Centre choice, frame acceleration and the imposed shared pattern speed limit its physical interpretation. These tests use the stored raw force planes and no observed velocities.

[Vector changes](products/changes.csv) · [Harmonics](products/rings.csv) · [Integrator](products/audit.csv)
