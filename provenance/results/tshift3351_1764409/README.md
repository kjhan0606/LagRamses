# Translation test of the NGC 3351 shell estimator

Grammar 1764409 at ee84133c compares the exact radial force of a spherical photometric NFW halo displaced along the disc x axis with the continuous limit of the [three-shell particle estimator](../tshot3351_1764374/README.md). The field is evaluated at fixed baryonic radii. We apply the same two orthonormal radial contrasts to the odd field. Both remove constant accelerations. The angular expectation of (x−iy)^m for unit directions at fixed x is P_m(x). We integrate the translated density with Gauss–Legendre rules of orders 48 and 96 and normalize by the particle count in each shell, retaining the fiducial radial weights. The coefficient calculation agrees within 2e-10 absolute tolerance.

[Force RMS values](offsets.csv) use units of 1e-10 m/s². Bias is the RMS of the field difference. The estimator imposes three fixed radial functions and sectoral harmonics. A translation of a smooth halo has a different radial and angular structure. Even noiseless sampling therefore produces bias. [Crossings](crossings.csv) locate where it first equals the earlier conditional sampling error on a 10 pc search grid refined with a scalar root solve. Blank entries mean no crossing found through 500 pc. At level 12 the crossings span 342–348 pc, at level 13 about 105 pc and at level 14 about 37 pc.

These offsets diagnose an estimator applied outside its assumed family. They are neither measured displacements nor empirical centring limits. For real haloes use a direct particle-force check before interpreting a recovered asymmetric component. No velocities enter.

Verify with `sha256sum -c artifacts.sha256`.
