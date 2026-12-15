# How much of the DDO 47 floor comes from requiring a single halo?

Grammar 1756563 at a13be819 replays the [joint mass bounds](../ddo47_bounds_1756560/README.md) and repeats the feasibility and linear-program checks for each gas reduction separately. The predictions are computed from fixed maps. The seven radii span 3.03–5.29 kpc. Errors below refer to the largest absolute difference in projected speed at any sampled radius.

At 37.4 degrees, V-band M/L 1 and 512³ the lower bounds in km/s are

| Density condition throughout the interior | Natural | Robust | One common halo |
| --- | ---: | ---: | ---: |
| Nonincreasing r times density | 1.520 | 1.660 | 1.817 |
| Nonincreasing density | below 1e-8 | 0.039 | 0.350 |

To isolate disagreement between reductions, allow an independent nonnegative squared halo speed h at every radius with no mass constraints between radii. At a given radius let S be the sum of QUMOND speeds and b1 and b2 the squared baryonic speeds. Equal and opposite speed residuals require the first predicted speed to be (S + (b1 − b2)/S)/2. Squaring and subtracting b1 gives h. Both speeds increase with h, so this is the minimax choice when h is positive, as verified here. Its largest projected error equals the 0.350 km/s common monotone floor to numerical precision. The two reductions are correlated alternatives. Their disagreement cannot establish a physical failure of spherical haloes.

The Burkert search minimizes peak error over log mass at fixed core radius, scans 81 logarithmic radii and refines around the best sample. This constructs a feasible example. The nominal example has core radius 7.071 kpc and M200 of 1.308e11 solar masses, +0.494 dex from the stellar-mass assignment. It keeps both reductions within 0.467 km/s at all seven radii. The core radius exceeds the last measured radius. Its population plausibility and dynamical consistency are untested. The method supplies no evidence that a real galaxy has these parameters.

The steep-density discrepancy survives separate map fits. Its interpretation depends on fixed baryons and geometry. The more general result argues against a gravity-law claim from the seven radial means alone. No observed rotation speeds were fitted.

[Bounds and Burkert examples](products/summary.csv) · [Per-ring residuals and required dark mass](products/profiles.csv)
