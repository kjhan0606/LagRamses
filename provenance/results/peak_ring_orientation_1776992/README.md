# Numerical anisotropy of the synthetic gas ring

This test averages radial accelerations over opposite points, opposite
45-degree sectors, or an entire annulus before forming a contrast. The
sector integral uses trapezoidal weights. We sample 1024 orientations
over 180 degrees. The denominator is the absolute isolated reference
contrast of 0.000273958 dex from the radii 1.77, 2.18 and 2.57 kpc.
The numerator is the signed contrast on the restricted mesh minus
the value on the wide mesh. A positive value makes the original
negative contrast less negative.

At 71 pc the absolute shift reaches 63.43% of the reference for a
diameter and 40.36% for sectors. The full annulus gives 11.04%.
The source is axisymmetric. A quadrupole with amplitude 19.96% of
the reference occurs in the restricted diameter contrast while the
wide mesh has less than 1e-8 times the reference in that harmonic.
Both changing resolution outside the cut and crossing the AMR boundary
contribute. These fractions do not measure circular-speed errors.

The largest change between GMRES restarts of 40 and 160 is 7.23e-11
dex or less across all three coarser grids and angular windows.
Job 1776967 stopped on an older radial reader signature and 1776977
on missing levels.txt in the legacy archive. Job 1776992 checks that
the only reader change is an optional radius argument and verifies
the levels in each archived summary before comparing all annulus values.
