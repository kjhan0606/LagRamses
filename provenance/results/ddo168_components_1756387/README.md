# Gaussian profile fits in the DDO 168 H I cubes

Grammar 1756387 at f1b69715 uses the [matched 13.5 arcsec spectra](../ddo168_cube_1756349/README.md) on four offset 9 arcsec grids (combined spacing 4.5 arcsec). The grids overlap within a beam. Both reductions use the intersection of published valid pixels. We fit 4305 positions in each over ±88 km/s about 192 km/s, with zero baseline and per-map noise scaling. The two Gaussian fit uses two starts, one seeded by the single-line residual and one by splitting the initial profile. Centres range from 105 to 279 km/s and dispersions from 2.6 to 28 km/s.

For the screening score we subtract three times the natural log of the channel count from the drop in noise-scaled sum of squares. The score is a heuristic under correlated channel noise. The single fit must converge with peak at least four noise units and width away from its bounds. Both components must meet these amplitude and width requirements and their centroids must differ by at least the mean of their dispersions. The two-component optimizer must succeed.

At score above 10, natural weighting passes 306 positions and robust weighting passes 154. Of the single-fit usable positions another 266 and 84 clear the score but fail a component cut. One natural two-component optimization failed. These counts depend on noise, angular sampling and masking. They do not count independent clouds.

[Summary](products/summary.csv) · [Fit archive](products/fits.npz). Params contains the single and two fitted amplitude, centre and dispersion triplets, penalized score, two convergence flags and two residual sums of squares. The common mask identifies attempted positions.
