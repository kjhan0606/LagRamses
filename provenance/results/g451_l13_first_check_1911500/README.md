# G451 level 13 first hydro step

Grammar job 1911500 completed four checks against revision ad5c4bcb01f5d791f8c7c09d8ab0cb986a55f6fe. It verified the recorded L12 ΛCDM and QUMOND force and mass results, validated the staged L13 namelists, and exercised the L13 mass and memory checks with the archived logs and test capacities. The audit is in /gpfs/kjhan/RAR_QUMOND/analysis/g451_l13_first_check_1911500.

The new entry point advances each model from z = 99 by one coarse step. It keeps the L12 models' physics and solver settings. The L13 namelists read levels 8 through 13. They use one unreachable output epoch at a = 1.1 and a time of 1e100, with the step output and backup intervals set to 1e9. The run checks that it wrote no snapshots or backups.

The planned requests are 32 MPI ranks with 256 GiB per node for ΛCDM and 64 ranks with 384 GiB per node for QUMOND. A node may host up to 16 ranks. This guarantees at least 16 and 24 GiB per rank, respectively, at the highest rank density. Slurm chooses the nodes. Each run has a two-hour limit. The launch uses the staged predicted mesh size to scale the recorded L12 peak RSS of jobs 1801736 and 1801737 and checks the request against that estimate plus 25 percent headroom. Actual L13 memory and first-step physics will be measured by the dependent runs.
