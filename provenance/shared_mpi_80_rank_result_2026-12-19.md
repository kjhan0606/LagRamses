# Calibrated QUMOND first step on shared Grammar nodes

Grammar 1782719 completed in 19 minutes 5 seconds, with exit code zero.
It used 80 MPI ranks distributed across grammar036, grammar044, grammar049,
grammar084 and grammar091. The batch script did not request a node count or
exclusive allocation. It used the exact executable and calibrated inputs of
the 16-rank reference 1782177. The global grid capacity was increased from
40 million to 200 million slots to preserve the reference's nominal
per-rank capacity. No snapshot or backup was written.

Both calculations had 47,607,589 leaves. Across the three published
first-step RMS accelerations, the largest relative difference was
8.581e-15. The relative differences in the final recorded gas mass,
gas energy, level tracer mass and selection-mask mass were respectively
1.520e-12, 3.539e-14, 5.167e-13 and 3.708e-16. All passed the
predeclared 2e-5 relative threshold. The two solves required the same
reported iteration counts. The full input, rank-log and result manifests
remain in `/gpfs/kjhan/RAR_QUMOND/runs/peak_shared_mpi_step_1782719`.

This validates these global quantities for one early hydro step and this
particular allocation. It does not prove cellwise force accuracy, later
adaptive evolution or feedback and restart behavior across nodes. Following
this result and the separate successful restart check 1782448, calibrated
segment 1782728 started. The earlier 1782433 failure was caused by its
insufficient fixed per-rank grid capacity, as recorded in
`shared_mpi_reference_step_2026-12-19.md`.
