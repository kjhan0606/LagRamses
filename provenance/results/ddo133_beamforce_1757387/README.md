# Two additional DDO 133 gas maps per centre

Grammar 1757387 at 200849b9 used the same signed robust zeroth-moment map and [Gaussian matching kernel](../ddo133_axisbeam_1757378/README.md) as the angle check. Ignore FFT roundoff below 1e-13 of the absolute peak and verify signed flux conservation to 1e-10 relative. Redistribute remaining negative pixels in deprojected annuli with the same mass-conserving procedure as the original force maps. The smoothed map retains 139.860 million solar masses of gas, including the original helium correction. The normalized map multiplies this by 0.885694 to equal the natural map's 123.873 million solar masses. The extended stellar distribution has 36.606 million solar masses at M/L 0.3. Both centres use sky PA 20 degrees.

For each map construct the 3D volume with exponential scale heights 0.30 kpc for stars and 0.20 kpc for gas. Solve the Newtonian baryonic field and the discrete QUMOND equation on a uniform periodic 512³ mesh covering 32 kpc. Save the central force planes and angular means only. The angular checks compare 64 and 256 directions. They do not measure convergence with cell size or validate AMR boundaries. No observed circular speed is used.

[Mass and angular checks](products/checks.csv)
