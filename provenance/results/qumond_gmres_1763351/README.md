# Batched GMRES orthogonalization for composite Poisson solves

Grammar job 1763351 compared two solver revisions on the same 290,816-leaf mesh. The force operator was identical in the comparison. The revised solve uses two passes of classical Gram–Schmidt with one MPI reduction of the coefficients per pass. The earlier solve reduced the dot products individually. Both versions required 21 iterations per solve at four ranks and met a relative residual tolerance of \(10^{-10}\). The largest relative difference in the solved fields was \(7.89\times10^{-14}\) across four ranks.

The two solves took 0.862 s and 0.848 s on four ranks in the benchmark. The timing measures the frozen fixture. The full files are under /gpfs/kjhan/RAR_QUMOND/analysis/qumond_linear_speed_1763351.

Grammar job 1763352 also verified the fresh sink fixture with the batched solver. One and four ranks formed the first sink at the third synchronized endpoint, then reproduced the accreted mass and feedback energy. The solver receipts in fresh_sink_1763352.json refer to /gpfs/kjhan/RAR_QUMOND/runs/qumond_mpi_stellar_1763352.
