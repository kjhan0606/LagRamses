# Projected rotation test in FIRE-2, before reading the additional velocities

Use m11i and m11e for pipeline checks. Extend to m11h, m11d and m11b.
Their mass profiles have already been studied. Only the native gas velocity
test is prospective. No WALLABY velocity data enter the analysis.

Can the projected gas field flag unreliable circular speeds before we
compare gravity models? Expect a regular velocity field to give smaller
speed errors relative to the simulation's Newtonian circular curve and
fewer cases where QUMOND appears closer. Report all failures, including
any case with no usable views.

1. Reuse the 10 kpc gas axis, known centre and systemic velocity, 60 deg
   inclination and eight azimuths at 45 deg intervals. Primary Gaussian
   beam FWHM 1 kpc and pixel 50 pc. Repeat at 0 and 2 kpc beam width.
   Compare 100 pc pixels. Idealized geometry and noiseless maps limit
   the interpretation.
2. Using only projected neutral proxy brightness and velocity at fixed
   geometry, fit sin(i) cos(theta) in twenty 0.5 kpc annuli from 0.5 to
   10.5 kpc with brightness weights. Require at least 1% of annular
   aperture flux per ring and at least 20% of each ring's flux on each
   side of the minor axis. Orient the entire curve by the sign of the
   flux-weighted sum of supported ring coefficients. Never flip
   individual rings.
3. A regular view has at least ten supported rings. At least 90% of
   supported flux must have the same rotation sign. The flux-weighted
   RMS of pixel velocity residuals divided by the RMS of the fitted LOS
   map must be at most 0.20 across supported rings. Check 0.10 and 0.30.
   Save classifications before comparing either force.
4. For comparison use supported rings with effective neutral count at
   least 100, positive inward mean forces and less than 5% change for
   each force on both grid refinement and box expansion as in the pilots.
   Require five such rings. Compare unweighted RMS speed differences
   with the fine-grid circular speeds for total Newtonian gravity and
   baryonic QUMOND. Record both absolute discrepancies, their ordering
   and the contribution of nonazimuthal motions. Report per-host counts
   and medians. Neither adjacent rings nor viewing angles are independent
   galaxies. This is a check of kinematic bias in external simulations.
