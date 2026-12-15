# A finite halo matching the DDO 133 in-plane quadrupole

Grammar 1754955, revision 4b0ab81. All nine geometries admit a positive
finite density with a relative m=2 residual of 0.0194–0.0226% at the
147 radii. The [free moments](../ddo133_zone_test_1754941/README.md)
can therefore be realized by mass for the unit-cap fit. The peak
annular contrast in these solutions ranges from 0.756 to 0.819.
The lowest density anywhere within the truncation is at least 18.1%
of the corresponding shell mean. The core needs 0.548–0.573 contrast
and the outer tail 0.187–0.237. These are constructed examples, not
estimates of typical halo shapes or minimum required contrasts.

## Reconstructing the density

[Shell table](products/density.csv) gives radii in kpc and D in
(km/s)²/kpc². Multiply 3D/(4πG) by 1 + sin²θ Re[(real + i imag) exp(2iφ)].
In the final shell only, also multiply by (lo/r)². Outside twice the last
measurement radius set the density to zero. The central shell has constant
angular mean and the same enclosed mass as the radial force match.
The tail adds 0.983–1.031 times the mass enclosed within 3.563 kpc.
Its monopole contributes zero acceleration inside that radius.
Numerical quadrature of both moments agrees with their analytic expressions.

[Residuals](products/finite.csv) use the norm of the QUMOND minus
Newtonian baryon m=2 force as denominator. For cap 0.30 the core exceeds
the allowed contrast before clipping. The clipped result is a feasible
upper bound only. Even with unrestricted exterior and interior moments
the 0.30 annular cap leaves at least 31.26% across the geometries.

The construction uses QUMOND itself to choose the halo and permits abrupt
radial changes. Neither equilibrium nor a positive phase-space distribution
has been demonstrated. Higher harmonics and vertical forces are untested.
The tiny mismatch describes interpolation of model fields on the fitted grid,
without a claim of solver accuracy at that precision. This is no measurement
of observed velocities or evidence of the prevalence of such haloes in ΛCDM.
