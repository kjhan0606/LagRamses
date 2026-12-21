# Response to switching gravity in the wide region

The reference is Grammar 1799678 (QUMOND). Use the same executable,
initial baryons, expansion, steps and masks in the Newtonian control
1799762. Change use_mond and disable sequential seeding, which requires
MOND in this binary. Reject star or sink formation in either branch.
Compare the two histories at the same time through step eight. The
control excludes CDM. Job 1799679 remains the ΛCDM comparison.

For each field write the difference Q − L as (Q − N) + (N − L).
Also remove the previously measured initial reference from Q − L
and N − L. Use the initial density contrast as is and let the initial
peculiar velocity decay in inverse proportion to a. The initial Q
and N fields are identical. The difference Q − N therefore measures
the response to the force law, including the ensuing changes in gas
motion and density. The other term includes the change in background,
the CDM, the initial conditions and the numerical differences between
runs. Preserve the signed cross term and the projection onto the
measured change. Ratios of rms amplitudes do not add in quadrature
unless the cross term vanishes.

Repeat for the three original apertures with equal cell weights,
then remove the local mean within each L8 parent to test sensitivity
to small scales. Report the velocity response compared with the
difference in final accelerations times the elapsed proper time.
This is an endpoint approximation. Advection, pressure, expansion
and evolution of the gravitational field can produce departures.
Reproduce the earlier two-model results. Check the decomposition
on translated synthetic fields with a nonzero covariance of each
sign before reading the snapshots.
