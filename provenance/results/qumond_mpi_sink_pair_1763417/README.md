# Two-node replay of the adaptive QUMOND sink calculation

Grammar job 1763417 used the executable and inputs from job 1763394. The serial calculation ran on grammar003. Two ranks ran on grammar003 and two ran on grammar004 for the distributed calculation. Both integrations took eight synchronized steps and changed the mesh three times.

The black hole trajectories, mass gains, and total AGN heating agree with the serial integration. The largest true relative Poisson residual in the two-node run was \(9.55439\times10^{-10}\). The test used a periodic box with two preloaded black holes and produced no snapshots or backups. The source files and full results remain under /gpfs/kjhan/RAR_QUMOND/runs/qumond_mpi_stellar_1763417.
