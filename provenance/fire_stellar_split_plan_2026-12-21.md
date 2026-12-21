# Two stellar populations in the FIRE-2 comparison

Before extracting stellar labels, extend the [global stellar calculation](fire_losfields_2026-12-21.md)
to the same gas views, the same three field grids, the 20 kpc cutout,
and the same seven alternative halo shapes per host. Keep the shared
stellar position and velocity centroids. For each view use two populations
split at the mass median of the first Metallicity column, and separately
at the mass median of StellarFormationTime. Assign ties to the lower
group and require effective number (sum m)^2 / sum(m^2) >= 100 in both.
Check the position, mass and ordering of every star against the input
to the force calculation. Report both projected half-mass radii.
The ideal labels probe the value of measuring different populations.
A real observation would require light weighting and a population model.

Use an additional sky weight w = exp(-ln(2) R_sky^2 / R_half^2)
and its complement, where R_half is the projected half-mass radius
of all stars. For centred z along the sightline and u the sightline
velocity, the time derivative of w z u contains w u^2, w z a_z and
z u v_sky dot grad(w). With a stationary sample in a fixed inertial
frame, the last term adds to the kinetic term in the virial relation.
Measure it in the simulation, verify that the complementary terms
cancel and compare with the native force. A single line of sight
cannot supply the transverse velocities. The finite 3D cut, evolution,
acceleration of the reference frame and mass changes may also matter.

For each split, minimize the maximum discrepancy over both rms speeds
and six gas coefficients using one nonnegative halo mass amplitude.
Compare with the global fit. Check all mass-weighted sums against the
original tensors. Treat the spatial split of the force as a diagnostic
only. Report the discrepancy between native force and measured kinetic
moments before interpreting the separation. No observed data enter.
