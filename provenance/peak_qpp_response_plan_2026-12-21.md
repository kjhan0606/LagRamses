# Independent location for the gravity control

Apply the [same decomposition](peak_r2_response_plan_2026-12-21.md)
to the compact q_PP pilot. Its initial conditions and early snapshots
are already available for QUMOND, the matched Newtonian control and
ΛCDM. Use the 33 parent voxels within two L8 grid intervals of the
registered centre. Require all 64³ L14 children in all three fields.
Report the statistics on L14 and repeat after averaging the fields
within aligned cubes of 8³ children. The resulting L11 sampling matches
the inner 16,896 positions in the wide experiment in scale and shape,
but the two apertures are at different sites in one realization.

Use volume weights for δb, peculiar velocities and accelerations
before and after averaging. Compare the averaged initial fields with
the actual L11 GRAFIC files as a registration check. Use the same
correction for the initial velocity contrast. Compare native and
averaged results to see what spatial smoothing changes. This operation
on stored fields cannot measure numerical convergence of the dynamics
or determine an independent galaxy population.
