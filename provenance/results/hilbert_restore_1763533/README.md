# Distributed HDF5 restart with saved Hilbert ownership

Grammar job 1763533 compared continuous and restarted evolution of a Newtonian gas box on four CPU ranks. Both arms retained refinement through level 5. The uninterrupted arm wrote checkpoints at coarse steps 2 and 4. The second arm read the step 2 checkpoint through the preserved-ownership streaming path and wrote a second copy of the step 4 state.

The checkpoint and resumed files record the same Hilbert boundaries. The step 4 files agree on time, expansion factor, mesh coordinates, and the number of grids on each rank at every level. All saved hydrodynamic variables agree to the recorded precision. The executable and full checkpoint files remain under /gpfs/kjhan/RAR_QUMOND/runs/rar_hilbert_restore_1763533.

The comparison tests distributed HDF5 reconstruction with four ranks. The QUMOND-specific clocks and gravity, stellar, and sink state checks require a separate split-run test.
