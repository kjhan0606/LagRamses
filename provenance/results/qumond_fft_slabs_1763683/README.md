# Distributed FFT on a frozen QUMOND mesh

Grammar Slurm job 1763683 compared the replicated FFT with the optional
distributed FFT using the same periodic gas state and two QUMOND Poisson
solves. The mesh has 290,816 leaves. The four-rank partition crosses
1,024 coarse to fine faces and 4,096 periodic faces.

At four ranks both builds took 21 iterations for each solve. The relative
true residuals were 6.95e-11 and 9.77e-11. The field comparison recorded
zero relative difference for the frozen operator and the two solved fields
at the precision of the fixture output. One rank provides a control with
the distributed path disabled.

The two-solve times on one node were 1.034 seconds for the reference and
1.003 seconds for the new build at four ranks. The benchmark contains one
timing per build and rank count. The measured difference does not establish
a speedup at the Group 434 zoom scale.

The full artifact manifest refers to files in
`/gpfs/kjhan/RAR_QUMOND/analysis/qumond_linear_speed_1763683`.
The job saved no simulation snapshots or backups.
