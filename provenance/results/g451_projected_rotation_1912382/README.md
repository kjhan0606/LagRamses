# Projected gas rotation at matched G451 radii

For each paired epoch with shared eligible stellar-frame rings, we
select gas within twice the outer sampled radius. We weight the AMR
leaves by their hydrogen mass where \(T/\mu\leq20{,}000\) K. The
projected annuli use the known stellar normal and a zero-width beam.
We fit the constant, cosine and sine terms of the line-of-sight
velocity. The cosine coefficients record the projection of azimuthal
motion, the full peculiar velocity field, and the change from adding
the local Hubble flow. These columns use the same cells and geometry.

The analysis uses inclinations of 45, 60 and 75 degrees and eight
azimuths in each stellar frame. Each fit carries its effective leaf
count and the fraction of gas in cells wider than the deprojected
radial bin. Accepted RAR residuals use the Newtonian gas-plus-stars
reference at the corresponding radius. Differences between the two
models span the eligible views independently at each inclination.

Grammar validation 1912382 passed 16 tests and read the archived
\(z=48.98211\) ΛCDM and QUMOND snapshots. The native test used the
known pre-stellar gas peaks and processed 24 views in each model in
41 seconds with a peak RSS of about 124 MiB. The QUMOND samples all
fell below the fit's cell-resolution or effective-sampling criterion.
This early snapshot provides a real-file and resource check. The
first attempt, 1912377, passed the unit tests and stopped while
reading the stellar count from the wrong report file. The corrected
test reads that count from the paired census.

Grammar controller 1912392 includes this analysis at subsequent
epochs and waits for the \(z=39\) mass and kinematics checks 1910331
and 1910332. It succeeds pending controller 1912306.
