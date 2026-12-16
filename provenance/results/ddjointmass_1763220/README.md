# DDO 154 core fits with consistent stellar normalizations

Grammar 1763220 at e836814d. The [fixed-endpoint sensitivity](../ddbudget_1763201/README.md) held halo profiles fixed while changing stellar mass. Here the [calculation](../../tools/ddjointmass.py) updates five quantities together. They are the Newtonian stellar field, the QUMOND field, the prior on halo mass, the stellar contribution to the change in dark halo energy, and the supernova budget.

Adopt the SPARC profile shape at 4.04 Mpc and gas heights 0.2 and 0.65 kpc. Compare the [SPARC and unrounded Zhang masses](../ddo154_photometric_halo_20261203/summary.json) with the [KINGFISH Table B.2](https://www.aanda.org/articles/aa/pdf/2019/01/aa34212-18.pdf#page=43) stellar mass scaled by squared distance. Apply each as a global normalization on the same mass scale without further IMF conversion. This sensitivity test cannot account for spatial changes in the stellar population. Hold gas mass and effective radius fixed. Use a 64 kpc periodic box and 1024 cells per side with reflection symmetry. Recompute the phantom source from each new Newtonian field.

For each source use the [original bounded optimization](../ddimit_1762729/README.md) on 120–300 arcsec. Minimize the RMS logarithmic squared-speed difference from the synthetic QUMOND target. The [fits](fits.csv) report speed RMS at seven fitted and five other radii. The [curves](curves.csv) include each signed speed difference. Limit 0 denotes NFW, 1 fixes the core scale at 1.1375 kpc and 4 permits up to 4.55 kpc. The energy column assumes 40 percent mass return and 10⁴⁹ erg per solar mass formed. The NFW entry has zero transformation energy by definition.

The SPARC control checks both fields and the earlier fitted radii and speed errors. Double the radial and vertical integration orders for the [work estimate](../ddwork_1762752/README.md) and require agreement to 0.1 percent per term. This check covers the energy quadrature only.

## Results for free core radius

| Gas height (kpc) | Mass scale | Core (kpc) | Fit RMS (km/s) | Other RMS (km/s) | Work / SN budget |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.20 | SPARC | 4.048 | 1.280 | 4.025 | 3.61% |
| 0.20 | KINGFISH | 3.528 | 2.544 | 5.886 | 4.60% |
| 0.20 | Zhang | 3.333 | 2.986 | 6.666 | 4.87% |
| 0.65 | SPARC | 4.085 | 0.794 | 3.525 | 3.64% |
| 0.65 | KINGFISH | 3.557 | 1.959 | 4.731 | 4.61% |
| 0.65 | Zhang | 3.357 | 2.397 | 5.426 | 4.87% |

All six fits reach the highest allowed mass, concentration offset and core exponent. With lower stellar mass the fitted core shrinks. This reduces the energy requirement relative to keeping the SPARC halo endpoints fixed. At both gas heights the speed mismatch rises as stellar mass falls. The finite parameter bounds may drive this trend. Test wider bounds and the fixed observational decision rule before inferring practical separation. No observed speeds enter the fit. The five other radii are drawn from the same synthetic galaxy.

Verify the outputs with `sha256sum -c artifacts.sha256`. The parent manifest refers to staged inputs in the Grammar run directory.
