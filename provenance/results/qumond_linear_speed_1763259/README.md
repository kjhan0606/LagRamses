# Frozen QUMOND solver comparison

Grammar job 1763259 compared two source revisions on the same periodic composite mesh. The benchmark used 290,816 leaves and 874,752 faces. Four ranks shared 1,024 coarse–fine faces and 4,096 faces across the periodic boundary.

Both versions took 21 iterations for each solve with four ranks and met the relative residual tolerance of \(10^{-10}\). The maximum relative differences in the frozen and solved fields were zero at the recorded precision. The four-rank timings were 0.02080 s and 0.00387 s per linear operator application and 2.446 s and 0.865 s for the pair of solves. The timings apply to the frozen mesh and do not measure a zoom run.

The full Slurm artifacts are under /gpfs/kjhan/RAR_QUMOND/analysis/qumond_linear_speed_1763259. The recorded SHA-256 manifests refer to that directory and the parent inputs.
