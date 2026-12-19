# Group 434 from the LCDM initial conditions to z = 65.5823

**Thermal check failed.** [Grammar 1791873](../g434_verified_epoch_1791873/)
found negative internal energy at L8 before cooling despite positive
values at the saved endpoint. The checks below cover the original
output, solver and particle tree only.

Grammar 1767882 ran the preflight 1767663 executable (14dd979a)
with runner 6fd84f73. This is a fresh start from z = 99. The HDF5
output at step 16 has a = 0.015019007540725313 and 24,817,378,472
bytes. There were no backups. The runner required the FFTW base solve,
a consistent baryon header and successful completion without a reported
convergence failure. The particle tree audit passed for 75,559,226 CDM
particles across the simulation. Its aggregate checks do not count
particles belonging to one galaxy or prove exact individual identities.

The deck enables cooling, stellar evolution and enrichment, sink and
AGN physics. Dust and radiative transfer are off. The tree audit and
early gas densities give no evidence for a stellar disc or active AGN
feedback by this epoch. The paired measurement is [here](../g434_fullphysics_pair_1767891/README.md).

The source manifests and the complete outputs were verified in
/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_fullphysics_fresh_1767882.
The compact archive excludes the HDF5 file and run.log. To verify the
remaining entries locally use
`grep -vE '  (run.log|output_00001/data_00001.h5)$' artifacts.sha256 | sha256sum -c -`.
