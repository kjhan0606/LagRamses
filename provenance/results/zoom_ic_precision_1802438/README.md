# Single-precision lagMUSIC on a two-level zoom at redshift 99

The comparison uses the G451 ellipsoid in a 25 comoving Mpc/h box and shortens the original zoom to levels 8 and 9. Both precisions use the same lagMUSIC source, white-noise seeds, mesh configuration and transfer tables. Each baryon-only writer reads the corresponding LCDM white-noise files. We compare the actual binary GRAFIC fields, including both signs of the density contrast and each signed velocity component. All masks and headers agree exactly. All gas densities remain positive.

On marked level-9 cells, the relative L2 change in baryon density contrast is 6.29e-7 for LCDM and 2.03e-6 for baryon-only QUMOND initial conditions. The largest relative L2 change among the three baryon velocity components is 1.24e-4 for LCDM and 6.42e-5 for QUMOND. For each field the denominator is the norm of the double-precision calculation in the same cells. The recorded three-dimensional fields also permit comparison outside the refinement mask. The single-rank LCDM steps used about 1.68 GiB in double precision and 1.00 GiB in single precision. This small grid does not establish the memory requirement or error on a five-level zoom.

Grammar 1802438 completed all four writers. No RAMSES snapshots or backups were generated. The field manifest refers to the original job directory.
