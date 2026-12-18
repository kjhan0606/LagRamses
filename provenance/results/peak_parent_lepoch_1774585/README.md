# LCDM gas and CDM at the QUMOND parent epoch

Grammar 1774585 advanced the periodic 100 Mpc/h box from z = 99 to
a = 0.02000715729523556 in seven steps with minmod reconstruction.
The snapshot has 256³ gas cells and 256³ CDM particles. Gas and CDM
account for 0.15651333 and 0.84348667 of the mass. The RMS gas density
contrast grew from 0.04243 to 0.08259. QUMOND 1774530 started with
a different baryon transfer function and reached 0.00577 from 0.000804.
The step counts and backgrounds also differ. A fixed number of steps
would not select the same epoch.

The full manifests passed on Grammar. The rank logs and single 5.2 GiB
output remain at /gpfs/kjhan/RAR_QUMOND/runs/peak_parent_lepoch_1774585.
POISSON_PHI_VALID flags a warm start. The code writes the output before
the next density assignment and FFT solve. Recompute acceleration from
the saved matter when evaluating the field at the snapshot epoch.
