# DDO 52 gas structure at fixed radial mass

**Sampling update.** See the [4096-angle repeat](../ddo52_dense_symmetry_1753857/README.md) for revised estimates. The table below preserves the 64-angle calculation. Its robust twofold shift and the spatial drift of the fourfold result are sensitive to angular sampling.

[Figure](../plot_ddo52_gas_symmetry_1753807/symmetry.pdf) · [Bends in dex](symmetry.csv) · [Accelerations in SI units](rings.csv) · [Field decomposition](../ddo52_bend_chain_1753797/README.md)

Grammar 1753796 ran twelve paired Newtonian and QUMOND calculations in a periodic 64 kpc cube. The original maps reproduced both [archived force profiles](../ddo52_force_grid_1630196/resolution_rings.csv) at all twelve radii and the [empirical residuals](../ddo52_bend_controls_1753776/reference.csv) on both grids. Peak RSS was 14,830,124 KiB over 177 seconds. No snapshots or observed velocities entered. Grammar 1753807 checked input and map hashes and reconstructed all twelve bend differences directly from the log force ratios to 1e-8 mdex before plotting.

Each twofold map averages the original gas pixels with their half-turn partners. Fourfold averaging uses all four quarter turns. This removes odd azimuthal modes first, then modes with order 2 modulo 4. The stellar pixels, thicknesses and gas mass in every equal-radius pixel group remain fixed. The sum of absolute shell mass discrepancies divided by the sum of absolute pixel masses was below 1.3e-16. The fourfold map retains multiples of four and the square grid symmetry. Filtering changes radial forces even when radial masses agree.

The upper panels show the 0.125 kpc ring medians relative to the empirical RAR. The lower panels show the residual at 72 arcsec minus log-radius interpolation between 36 and 108 arcsec. Values below are in thousandths of a dex.

| H I weighting | Cell width (kpc) | Original | Twofold | Fourfold |
|---|---:|---:|---:|---:|
| Natural | 0.250 | −21.010 | −19.978 | −14.398 |
| Natural | 0.125 | −22.966 | −17.790 | −14.580 |
| Robust | 0.250 | −17.294 | −18.721 | −16.049 |
| Robust | 0.125 | −26.710 | −11.986 | −15.804 |

Fourfold averaging weakens the residual in all four comparisons. The remaining fourfold residual changes by less than 0.25 mdex between grids for either map. The *effect of filtering* is less stable. For robust weighting the fourfold change rises from 1.24 to 10.91 mdex, and the twofold change reverses sign. This limits attribution to a particular gas mode. QUMOND predicts a deeper bend than both nominal halo controls in all twelve calculations. These are prescribed mass models of one galaxy. The [observational precision](../ddo52_score_1662465/README.md) is insufficient to establish model preference.
