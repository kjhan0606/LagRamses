# RAR measurements from tagged G451 stellar associations

Grammar job 1910142 ran the nine reader and force tests and read the verified pair at redshift 48.982113. The tests cover the inward sign and units of the Newtonian field, the signed streaming measurement, rejection of radial flow from the shared rings, tracer selection, and counting real particles across a periodic boundary. Analytic and synthetic examples check the measurement. The native snapshot pair provides the cosmological inventory. Its measured census is zero stars in each model and 51,043,042 CDM records throughout the ΛCDM volume. The result has zero stellar frames and zero common streaming rings.

## From a snapshot to a RAR measurement

We use the same physical radii in the two models, from 0.25 to 8 proper kpc. We select stellar associations independently in the two simulations. Eligible centres have a measured stellar angular momentum and lie in a gas cell whose G451 tracer fraction exceeds one half. The largest eligible stellar association by mass supplies the centroid, bulk velocity and stellar spin axis. The report gives the tracer fraction and AMR level for every association with a frame. The tracer is measured at its centroid. Matching the progenitors of any two associations requires separate particle or gas membership evidence.

For each ring we report the inward native acceleration, the density-weighted gas streaming speed, and the Newtonian field of gas and stars in that simulation. Three source grids test the sensitivity to cell width and cutout size. They use the same ring coordinates and stellar frame. The fine grid doubles the sampling at the original extent. The wide grid doubles the extent at the base spacing. The comparison reports the numerical range across these grids. It also gives the acceleration from physical sinks as a separate term. The source solve uses a periodic cutout with its mean subtracted. Its field is sensitive to the finite cutout, AMR spacing and particle assignment.

The common rings require streaming greater than the azimuthal dispersion and radial rms speed in each model, measurable inward fields and spatially separated samples from the centre cell. The synthesis reports both the residual based on the simulated gravity and the residual based on the gas streaming speed. The latter uses the intrinsic gas velocity. Observational comparison also calls for neutral-gas selection, projection and pressure support.

At each selected centre we count positive-mass stars and CDM particles in a sphere ending at the largest ring. The code counts the lightest CDM mass class separately and tests the one-million-particle reference using that class and the stars in the aperture. The count uses positive-mass stars and the lightest CDM mass class within the measured aperture. The ring diagnostics also report AMR spacing and radial support.

## Scheduled output

Job 1910145 reads the redshift 39 outputs after the paired check 1910075 and the successful control 1910142. The archived [numerical results](pair.json) and [test results](tests.txt) refer to redshift 48.982113. The production analysis writes compact JSON. The simulation's chosen snapshot schedule provides its inputs.
