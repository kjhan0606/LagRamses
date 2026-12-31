# Does the first G451 gas response depend on the direction of the applied field?

The [static calculation](results/g451_curvature_1908099/) fixes the experiment before gas evolution. Compare the same 2,015 base cells at their original comoving coordinates from redshift 99 to step 160 at redshift 84.471. The QUMOND initial gas, velocity, pressure, expansion and refinement rules remain fixed. The prescribed field is uniform in space and constant in physical units. Its magnitude equals the magnitude of the mass-weighted initial Newtonian field in this volume. It does not estimate a measured exterior source.

Project the initial stretching axis perpendicular to the mean Newtonian field. Call the projection after normalization e1. Form e2 by taking the cross product of the unit mean field with e1. Run both signs of both directions. All four mean total initial fields have the same magnitude. Only this initial equality is imposed. The gas and tidal field may evolve differently.

The code adds the vector to the Newtonian field at the faces in the QUMOND flux. In the freely falling frame a uniform external acceleration has no effect on the Newtonian internal force. The Newtonian branch returns before constructing the additional flux. We therefore use [one Newtonian gas control](results/g451_fixed_n_1891724/) in the same background for all four differences. Its cancellation in the directional difference follows from the implementation. This experiment cannot measure any directional error in that branch. The standard ΛCDM comparison with its own initial conditions and live dark matter continues separately.

## Measurement

For each run measure f = M(160)/M(0) − 1 in the fixed comoving volume. Let y be f for QUMOND minus f for the Newtonian gas. The primary quantity is the difference of the two sign averages,

    D_even = (y(+e1) + y(−e1) − y(+e2) − y(−e2)) / 2.

The initial curvature predicts +7.660 × 10⁻⁶. Report both signed differences and half their difference as secondary measurements. Do not change the directions or fit the amplitude after seeing the results. A discrepancy, including a reversal, is a valid outcome. Verify the 321 force epochs, saved field, mass, thermodynamic balance, absence of stars and sinks, and the common initial gas. Exclude the extra step after writing the output. Compare the sign and amplitude to the static prediction. A single calculation with each field cannot establish convergence or predictive power in an independent box.

## Execution

Use the same 16-rank QUMOND executable as 1801899 (binary SHA-256 beginning 4030fb87, source 057190887). The pilot runs one update with +e1, checks the input decks and rereads both zero-field controls. It has no dumps. Each subsequent job checks the previous results before starting. Keep only one direction running at a time. Use 20 GiB per rank on Grammar with shared placement. Reject unconverged gravity or any unexpected snapshot. Each run writes one HDF5 checkpoint at step 160, about 10.84 GB. The dummy scheduled time a = 1.1 is beyond the stop and the backup interval is one billion steps. Each job writes its effective namelist path and output budget to policy.json before launch. The last run records all measurements in contrast.json. The primary G451 redshift-39 jobs and their dependencies remain independent of these runs.
