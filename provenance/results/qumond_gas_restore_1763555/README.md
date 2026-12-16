# Synchronized QUMOND gas restart

Grammar job 1763555 starts from a gas-only cosmological box with a refinement mask covering levels 3 through 5. Four ranks integrate to coarse step 5. The restarted arm reads the checkpoint at step 2 with the saved Hilbert ownership and compares the gas and gravity fields at step 4.

The restart recovers the proper time and reconstructs both Poisson fields from the restored gas. In each arm the true relative gravity residual remains below \(10^{-9}\). The maximum grid-by-grid relative difference among gas variables is \(1.99\times10^{-10}\), measured relative to the peak absolute value in each field and level. The gravity comparison uses the same norm. The restored run takes three coarse steps from the checkpoint.

No stars or black holes are present in the fixture. Active SSP, black hole and AGN state still require a synchronized split-run test. The executable, snapshots and logs are under /gpfs/kjhan/RAR_QUMOND/runs/rar_hilbert_restore_1763555.
