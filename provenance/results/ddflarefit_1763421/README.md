# DDO 154 work bounds after changing the gas distribution

Grammar 1763421 at 87fc58bd. The [previous transfer study](../ddflarenoise_1763359/README.md) kept dark mass profiles fixed. Changing the vertical gas distribution changes the external work of moving that dark mass. Re-evaluate all [30 parent solutions](../ddcap_1763240/README.md) in each [new geometry](../ddflare_1763313/README.md) and compare each fraction to its original cap. The [transfer table](transfer.csv) retains the old fractions as controls.

The [fitter](../../tools/ddflarefit.py) evaluates the local height at each cylindrical quadrature node before constructing spherical shell radii. Hold the stellar height fixed. Refit the mass, concentration offset, core exponent and core scale independently in each geometry. Use the original optimizer, bounds, numerical margin and squared-speed log objective on seven rings. Both geometries use identical starts from the thin control and seeded random positions. Check the selected fraction by independent integration including the stellar normalization and the changed gas term, then double the integration orders. Require byte-for-byte replay of the two original fixed-thickness output tables before running the new fits.

Each of the [30 fitted halos](fits_new.csv) produces [twelve speeds](speeds.csv). These adversarial fits target synthetic QUMOND speeds without observational weighting. They estimate the ability of selected spherical halos to reproduce a specified curve and cannot establish their abundance.

The [report](report.csv) shows 12 of 30 transferred profiles exceed the original limit in each geometry. The maximum ratio to the cap is 1.01256 for the constant profile and 1.02087 for the flare. This small discrepancy matters when treating the cap as a strict bound. Each new fit satisfies the relevant bound. At 5 percent, the constant and flaring RMS speed differences are 0.637 and 0.552 km/s for SPARC, 1.753 and 1.528 for KINGFISH, and 2.193 and 1.969 for Zhang. The flaring RMS is smaller in all 15 paired comparisons. This alone does not determine projected slope discrimination.

Verify with `sha256sum -c artifacts.sha256`.
