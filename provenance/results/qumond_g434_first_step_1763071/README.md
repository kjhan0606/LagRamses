# First Group 434 QUMOND gas step

The lagRamses integration in Grammar job 1763071 exited successfully after one synchronized HLLC step at 72,006,460 active leaves. Both fields at the end of the step meet the \(10^{-9}\) true relative residual tolerance. The field receipt gives the two epochs and the gas mass. The mesh is fixed at levels 8 through 12. Heating and cooling operate during the step.

Slurm recorded a batch failure after the successful executable step because the snapshot check matched output_policy.txt. A directory-only check found no snapshots or backups. We verified the original input checksums and ran the original summary calculation against the completed run log. The run directory and the original Slurm records remain under /gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_first_step_1763071.
