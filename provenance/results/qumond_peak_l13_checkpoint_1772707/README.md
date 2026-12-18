# First four QUMOND steps with the L13 peak mask

Grammar 1772707 ran for 3436 seconds of integration on 16 ranks from
a = 0.01 to 0.01000891333584. Both composite solves met the relative
residual tolerance of 1e-9. The normalized gas mass was 1.0000000242.
The mesh had 47,600,715 leaves and no regrid event. The exact L13
set comparison with the registered MUSIC mask found all 30,114,000
marked cells and no extras. No stars or sinks formed. The cell count
says nothing about the number of physical particles in a formed galaxy.

The sole HDF5 output (9.6 GiB) remains on Grammar. Its SHA-256 and
the input and artifact manifests passed there. The archived logs permit
a local check with sha256sum -c artifacts.sha256. No restart has yet
been demonstrated from this output. This is a short numerical control.
The LCDM environment at this position differs from the QUMOND seed
(see ../peak_l13_environment_1772693).
