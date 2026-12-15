# Joint recovery of C1 and the third harmonic

Grammar 1757210 at d7d04230 completed after correcting the script filename in failed launch 1757198. All 96 C1-only summary rows and 1,536 fold rows matched [1757191](../ddo133_c1lib_1757191/README.md) exactly.

At six radii take both fitted third-harmonic components in velocity units. Append these twelve coordinates to the four log-C1 bends or the six full log-C1 coordinates. Each candidate uses a single age, centre and force model for both harmonics. Fit the joint covariance, including cross terms, from the same training corners with 10 percent diagonal shrinkage. Recompute acceptance radii per score on the original three-family calibration and freeze them across libraries. The third harmonic alone uses the same covariance procedure, unlike the earlier Euclidean-distance test.

| Expanded library, 85 Myr | Correct only | Wrong only | Both | Neither |
|---|---:|---:|---:|---:|
| QUMOND, full C1 | 318 | 3 | 234 | 21 |
| QUMOND, third | 466 | 1 | 54 | 55 |
| QUMOND, full C1 and third | 456 | 1 | 1 | 118 |
| Four zones, full C1 | 26 | 9 | 524 | 17 |
| Four zones, third | 439 | 1 | 108 | 28 |
| Four zones, full C1 and third | 487 | 1 | 5 | 83 |

The joint result depends on template coverage. Removing the four-zone candidate leaves only 98 unique correct four-zone decisions at 85 Myr and 472 rejections of both models. At 35 Myr even with all candidates, 375 of 576 QUMOND cases reject both. The trials at 35 and 85 Myr lie between candidate epochs, while the calibration at 60 Myr coincides with a candidate. Check interpolation before interpreting rejection as evidence against either physical model.

No score passes every input-age cell. All results reuse the same synthetic spectra. The third harmonic is an auxiliary diagnostic. Its benefit in these mocks depends on assumptions about the gas response and angular systematics. Observed velocity profiles remain withheld.

[Results](products/summary.csv) · [Folds](products/folds.csv)
