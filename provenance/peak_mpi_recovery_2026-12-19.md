# Grammar QUMOND MPI restart chain

**Recovery on December 19.** See the [updated job dependencies](peak_segment_recovery_2026-12-19.md). The original schedule below predates the node failure.

Run 1782433 exhausted the fixed mesh allocation on ranks 22, 44, 59 and 62.
The peak demand was 1,136,228 grids against 500,032 available per rank.
The logs remain under /gpfs/kjhan/RAR_QUMOND/runs/peak_shared_mpi_step_1782433.
Replacement 1782719 (97fce730) uses 200 million grids across 80 ranks,
matching the capacity per rank of the 16-rank reference 1782177.
It must pass the force, leaf count, gas inventory and residual checks.

The pending 160-step job 1782466 depended on the failed test and was
cancelled before execution. Job 1782728 (e895106c) requires successful
1782719 and restart test 1782448. The matched LCDM job 1782492 requires
1782728 and 1782345. QUMOND continuation 1782680 requires 1782728.
The replacement script publishes a non-overwriting symbolic link from
runs/peak_calibrated_segment_1782466 to runs/peak_calibrated_segment_1782728
only after verification, for consumers pinned to the original path.
Use origin.txt to identify the actual producer.
