# Component selection and pressure from the same tracer

Grammar 1756414 at ee0f9c8f reads the [Gaussian fits](../ddo168_components_1756387/README.md). Attempt 1756407 stopped on a poorly constrained angular fit. The retry retains the design matrix condition limit of 6 and logs all exclusions. Forty-eight combinations fail, all at 46.5 degrees, including the combined grid. Do not use the surviving single offset grid to infer the result at this inclination.

Among 2166 common positions with usable single fits, 302 natural and 154 robust positions pass the two-line screen at score above 10. Both pass at 140 locations. At score above 25 the overlap falls to 70. Counts are spatially correlated and do not require matching velocities.

For each accepted split the flux and peak variants choose the Gaussian with greater integrated area or peak amplitude respectively. Elsewhere they use the single fit. The single control uses one fit everywhere. The selected centroid enters the third-order harmonic fit in 0.24 kpc half-width annuli. Its own amplitude times dispersion and dispersion enter the [pressure calculation](../ddo168_moments_1756264/README.md) with 0.25 and 0.40 kpc kernels. Unavailable positions have zero flux. All apertures use the original centre. Phase −1 combines the four grids. Static predictions stay fixed. Selecting a component is a sensitivity test and does not establish that it follows circular orbits.

At 63 degrees the combined-grid corrected bends span 0.06993–0.08932 dex for the larger-area tracer. Channel noise, masking and beam broadening remain in the fitted widths.

Synthetic checks use 128 trials per separation and noise setting, peaks of 15 and 8 noise units, dispersions 8 and 6 km/s and unit Gaussian noise with adjacent correlation 0 or 0.5. For threshold 10 both velocities are recovered within 3 km/s in 0 or 3 trials at 8 km/s separation, 74 or 77 at 16 km/s, and 128 or 125 at 24 km/s. No single-line control passes the full split criteria. These tests cover specific inputs only.

[Recovery](products/injections.csv) · [Counts](products/counts.csv) · [Ranges](products/summary.csv) · [Excluded fits](products/rejected.csv)
