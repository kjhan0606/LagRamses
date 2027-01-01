# G451 gas peaks in the original zooms

Grammar job 1918986 will measure whether gas near a three-dimensional
density peak has enough specific kinetic energy and enthalpy to leave
a local gravitational well. We fixed the [selection rules](../../g451_gas_wells.md)
and [input identities](../../tools/g451_well_history.inputs) before
launching this analysis. It reads both verified outputs at redshifts
58.83 and 48.98 and the QUMOND output at 39.

The [nine tests](tests.log) cover open and closed escape paths, pressure,
bulk motion, velocity dispersion, an off-centre minimum, incomplete
coverage and the HDF5 cell layout. They also check that homogeneous
deceleration cannot create a candidate and that a stale QUMOND field
stops the analysis. The [scheduler receipt](scheduler.txt) gives
the allocation request. The spooled script matched the
[committed batch script](../../tools/g451_well_history.sbatch) byte
for byte. No simulation output or backup is scheduled by this job.

The saved ΛCDM gravity can lag the hydro state. All candidate counts
from that branch are provisional until the force timing is checked.
The analysis was pending at registration. Its science output will be
a compact measurements.json file in the Grammar analysis directory.
