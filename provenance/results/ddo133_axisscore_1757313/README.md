# Can radial twist explain the failures?

Grammar 1757313 at 66363f3f reproduced the [original age test](../ddo133_c1mid_1757231/README.md) and every shared row of the [first off-grid test](../ddo133_heldscore_1757267/README.md). The [new inputs](../ddo133_axisgrid_1757302/README.md) use the same two ages throughout. The table gives unique correct counts out of 576 with full C1 and third harmonic, the expanded halo library and 5 Myr grid.

| Middle axis | 32.5 Myr, step −30 / 0 / +30 | 87.5 Myr, step −30 / 0 / +30 |
|---|---:|---:|
| −30 | 7 / 8 / 54 | 0 / 0 / 0 |
| 15 | 160 / 82 / 29 | 55 / 71 / 43 |
| 60 | 0 / 0 / 6 | 0 / 0 / 0 |
| 105 | 119 / 295 / 380 | 3 / 44 / 28 |

No orientation and step combination reaches 461 correct. At most 11 of 576 are assigned uniquely to QUMOND in any of these rows. At least 121 reject both. The earlier −30 degree case still fails without any twist. At 105 degrees and 32.5 Myr a positive step gains 158 and loses 73 correct decisions relative to the constant axis, while a negative step gains 25 and loses 201.

At the same epochs the fitted one-zone inputs give 504 and 501 correct, the fitted four-zone inputs 469 and 489, and QUMOND 469 and 494. All six meet the additional maximum of 28 wrong. The sphere passes only at 87.5 Myr and the two-zone halo only at 32.5 Myr. The resulting eight passes out of 34 are conditional tests. The grid does not sample the relative abundance of these shapes. The fitted controls also differ in contrast and radial profile. Broadening the orientation prior needs a separate test with withheld angles before using observed velocities.

[All scores](products/summary.csv) · [Fold counts](products/folds.csv) · [Paired transitions](products/paired.csv). Column nIJ counts a transition from state I without twist to J with twist. States 0, 1, 2 and 3 denote neither, QUMOND only, halo only and both.
