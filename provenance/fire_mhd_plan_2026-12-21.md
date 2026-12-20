# Outer acceleration contrasts in the FIRE-2 MHD+ release

We commit the sample and statistics before reading the particle data.
Use all the additional m11 hosts in the [MHD+ release](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/mhd/)
outside the six Core hosts, namely m11a, m11c and m11v. Run m11b as a
sensitivity check on the same initial host as the original example.
Do not count that run as independent. The [release notes](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/mhd/README.txt)
report magnetic fields, anisotropic transport and an early heating
correction. Differences across releases cannot be attributed to
magnetism alone. These external calculations do not supply the planned
matched QUMOND hydrodynamics with AGN feedback.

Follow the [m11q protocol](fire_m11q_kinematics_plan_2026-12-21.md)
for snapshot 600, angular momentum axis, aperture, three force meshes,
eligibility, projections, direction cuts and sign tests. Require the
tracked primary centre and velocity, complete snapshot counts and zero
low resolution particles within 20 kpc. Report failed hosts, directions
and pairs. Use no real target velocities.

1. Primary reproduction test. Identify pairs separated by at least 2 kpc
   with both radii above 7 kpc and mean baryonic accelerations matched
   within 0.03 dex on every mesh. In a regular view test the earlier
   reversal, with D negative in the gas and total field, positive in
   QUMOND and the two predictions stable across grids. Report 1 kpc
   and 2 kpc beams separately. No candidate means no test.
2. Secondary comparison in the same four physical rings as the m11b
   [slope test](fire_outer_slope_2026-12-21.md), regardless of matching.
   Always distinguish these from the primary pairs. Require all four
   eligible and covered with positive fitted speeds. Use the three
   original ordered pairs, and separate the component of D parallel to
   log10(R_out/R_in) and the perpendicular residual. Report the slope
   coefficients, the RMS difference between model shapes before and
   after removing the slope, and the corresponding gas discrepancies.
   Report regular views separately. The slope is that of acceleration.
   Also record the fraction of squared model separation in the residual.
   Report inconclusive cases and check mesh sensitivity. Never treat
   directions as independent galaxies.
3. For the secondary comparison also give the intrinsic circular results
   without the emission requirements, labelled as a force diagnostic.
   Do not use the second test to promote an ineligible primary result.
   This is a noiseless comparison. A large force difference need not be
   measurable, and there is no significance claim from this small sample.
