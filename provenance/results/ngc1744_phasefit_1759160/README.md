# Orientation fit using only the gas density pattern

The [fit](../../tools/ngc1744_phasefit.py) at 1a8580dc treats each of the 192 nonspherical [NGC 1744 endpoints](../ngc1744_inertial_1759139/README.md) as a mock observation. It holds the stellar reconstruction, halo contrast and epoch fixed, switches to the other halo rotation rate and varies only the endpoint angle. No observed velocity enters.

At each radius interpolate the real and imaginary H I density coefficients and the cosine and sine velocity coefficients with a constant and the first two Fourier harmonics in twice the angle. The eight orientations sample a full 180° period. Refit after dropping each orientation to measure interpolation errors. Search a 0.25° grid and refine near the minimum of the six-ring density distance. Use that angle to predict the third velocity harmonic. A separate angle optimized against velocity is a diagnostic lower envelope only. The shifts are candidate minus target modulo 180°. Inputs at 96 nominal steps per 10 Myr share one galaxy.

[All fits](matches.csv) · [Grouped summaries](summary.csv)

Across the three contrasts, median shifts from a stationary target to a corotating candidate are about +22.1° from density and +16.1° from velocity. Reversing the test reverses the signs. Density matching leaves a median 49.3–49.5% of the third-harmonic RMS gap. The largest omitted-angle velocity interpolation RMS is below 0.0001 km/s. The difference of about 6° between the two preferred rotations depends on the tracer model and its 60 Myr age. It cannot be read as a phase lag measured in a galaxy.
