# Can a stellar mass error explain the difference in rotation speed?

This follow-up uses the [three simulated galaxies](fire_mwtest_2026-12-21.md).
We have seen the original curves. The experiment is exploratory.
The observable question is how accurately we must know the stellar mass
scale to test the amplitude of the gravitational acceleration.
We multiply every stellar mass by the same factor within a galaxy.
This is equivalent to varying a constant stellar mass-to-light ratio
at fixed light. We do not assume a luminosity or an absolute ratio.
The gas, the dark halo, the plane and the particle positions are fixed.

1. Reconstruct the stellar and gas Newtonian potentials separately from
   the archived particle sources. Check their sum and solve QUMOND anew
   for each trial. Require agreement with the earlier baryonic and QUMOND
   accelerations at the original stellar mass. Use 512³ cells in 64 kpc
   with sources inside 20 kpc. Check against 256³ in the same volume
   and 384³ in 96 kpc with sources inside 30 kpc.
2. Match the mean logarithmic acceleration of the original simulated
   galaxy over the same six rings at 7.25–9.75 kpc. Repeat the calculation
   targeting the actual mean azimuthal motion of neutral gas in each
   ring. Scan factors from 0.8 to 1.5, including 1.4. Interpolate only
   within a monotone bracket and verify the match with a new field
   solve. Report any unmatched case and the remaining radial residuals.
3. Apply the same factor without further fitting at 3.25–6.75 and
   10.25–13.75 kpc. Compare rms logarithmic residuals before and after
   the change in each region. Report the gas departures from circular
   motion separately. These known radii are a spatial check, not a
   blind validation sample.
4. Distinguish fitting a fixed target from varying the same input in
   both theories. At each factor, the native Newtonian acceleration
   changes by the original stellar contribution times (factor − 1).
   Compute the difference between that prediction and the new QUMOND
   field. No halo refit, disc relaxation or change to the simulated
   dynamics is implied.
5. As a separate projection check, convert a mean acceleration ratio
   into the distance or inclination error that would reproduce it for
   fixed angular surface density and a fixed deprojected mass map.
   This is a velocity scaling estimate, not an image reconstruction.

These tests use static fields from ΛCDM galaxies. They give neither
a prior on stellar populations nor a likelihood for observed data.
