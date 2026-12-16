# Can baryonic uncertainty mimic the QUMOND opposing bends?

Grammar 1762389 at d4ce8932 uses the [static QUMOND residuals](../hgq_1762368/README.md) and the [isolated Newtonian components](../hgz_1762299/README.md). This research made use of data from WSRT HALOGAS-DR1. No observed rotation velocities enter.

For each QUMOND height h and grid, hold the target at M/L 0.6. Begin with the difference between QUMOND and Newtonian baryons on the same periodic grid. Adjust the Newtonian prediction by the change of its isolated baryonic field when the comparator adopts height comp and another M/L. This approximation keeps common-grid cancellation for the baseline and uses the finer isolated fields only for increments. It is not a new periodic solution at every trial, and the two calculations need not have identical discretization or boundary errors. Gas heights are half the respective stellar heights.

The [fit](../../tools/hgqfit.py) projects the 33 signed bend differences on the comparator's stellar template and clips the resulting common stellar M/L to [0.5,0.7]. All directions and middle radii have equal weight. There is no measurement covariance, likelihood or significance estimate. Spherical centred halo forces cancel. A halo with azimuthal asymmetry can contribute. Each [case](cases.csv) fits one coefficient across all three bends. The [summary](summary.csv) reports fine-grid RMS before and after fitting and sensitivity to the box and spacing after refitting, in units of 10⁻¹⁰ m/s². Different heights are exploratory alternatives.

At equal heights the fine-grid comparators reach M/L 0.66953 (4 arcsec) and 0.66955 (8 arcsec). The RMS remaining is 35.28 and 29.94 percent of the corresponding fixed-normalization difference. The fine residuals of 0.00868 and 0.00563 exceed the resolution changes of 0.00238 and 0.00153, but the latter are still substantial. The near-equality of fitted M/L is descriptive. No uncertainty on it has been inferred. Verify the increment on each periodic grid before using it in a physical claim. No observational M/L or law of gravity has been measured.

Verify with `sha256sum -c artifacts.sha256`.
