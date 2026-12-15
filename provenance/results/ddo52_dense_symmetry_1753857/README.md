# DDO 52 gas rotations with densely sampled ring medians

Grammar 1753857 repeated the [fixed-shell gas experiment](../ddo52_gas_symmetry_1753796/README.md) using 4096 equally spaced azimuths at each of twelve radii. Nested subsets of 64 and 2048 azimuths use the same starting direction. The 64-point subset reproduced the original twelve sets of bends, empirical differences, changes and nominal halo contrasts within 1e-12 dex. The angular samples interpolate a model field and yield no additional observations.

[Ring forces](rings.csv) · [Bends](symmetry.csv) · [Map checksums](maps.sha256) · [Uniform solver comparison](../ddo52_angle_split_1753842/README.md)

The table gives the QUMOND bend minus the empirical RAR bend in thousandths of a dex, using the median inward force at 36, 72 and 108 arcsec. Twofold averaging removes odd modes in the gas map. Fourfold averaging retains multiples of four. Both preserve the stellar map and the gas mass at each pixel radius.

| Weighting | Cell width (kpc) | Original | Twofold | Fourfold |
|---|---:|---:|---:|---:|
| Natural | 0.250 | −18.317 | −19.479 | −14.845 |
| Natural | 0.125 | −20.057 | −18.247 | −15.320 |
| Robust | 0.250 | −16.960 | −18.938 | −16.300 |
| Robust | 0.125 | −19.332 | −16.817 | −15.846 |

At 0.125 kpc the robust twofold change falls from +14.724 mdex at 64 angles to +2.515 mdex at 4096 angles. Both reductions now show a reversal of this change between 0.250 and 0.125 kpc. A general claim that removing odd modes weakens the dip is unsupported. Fourfold averaging does weaken the dip in all four cases, by 0.660 to 4.737 mdex. The earlier estimate of less than 0.25 mdex spatial drift in the fourfold residual increases to about 0.48 mdex for natural weighting and 0.45 mdex for robust weighting.

The median of a sum need not equal the sum of the medians. A change in this statistic at fixed radial mass cannot by itself identify nonlinear mode coupling. The mean radial force supplies a separate test because a linear rotationally equivariant solver preserves the azimuthal mean under these discrete rotations. The observed speeds remain outside this diagnostic.

[Updated figure](../plot_ddo52_dense_symmetry_1753879/symmetry.pdf). Grammar 1753879 reconstructed the bends from the radial profiles. The largest absolute residual change across the twelve settings was 7.378 mdex from 64 to 4096 angles, and 0.114 mdex from 2048 to 4096. These numbers measure sampling sensitivity at a fixed origin. The plotted upper profiles use 0.125 kpc spacing.
