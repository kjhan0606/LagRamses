# G451 after redshift 29

The [updated memory allowance and queue record](../g451_z24_1898579/) supersede the original QUMOND allocation and pending job ID below.

The [native ΛCDM](../g451_l4_check_1897595/) and [native QUMOND](../g451_q4_check_1897349/) tests used the original HDF5 files. Over four updates the cost per update after startup fell by factors of 2.83 and 3.71. Those tests cover the early gas and dark matter distribution. The [existing jobs](slurm.psv) through redshift 29 still use eight and sixteen ranks. Their pinned executables and dependencies have not changed.

Grammar [1898474](../g451_rank_epoch_1898474/staging.json) tested the new readers and input rules with example headers. It exercised all three input paths and rejected eleven inconsistent records per path, including a past black hole, incorrect rank counts and altered feedback. Job 1898521 checked the [dependency graph and Slurm accounting](checks.json). The [example commands](tests.log) used simulated child IDs. The two example budgets use measured rates from earlier redshifts with the starting scale factor replaced by 1/30. They do not predict when the production jobs will finish.

## Conditional submission

Job 1898540 waits for 1893177. It identifies the unique owner of the redshift 29 submission and verifies its recorded commands. It can submit one planning job, which depends on the two integrations, the matched measurement and 1898540. The ΛCDM checkpoint is 00006. The QUMOND checkpoint is 00006 for the direct route and 00007 after a stop at redshift 34.

The [planner](../../tools/g451_z24.py) uses the measured parent states, Slurm peaks and the recent four and twelve updates, excluding any shortened final update. The time allowance assumes the earlier rank count and includes the largest measured forecast overrun. Each integration has a limit of 512 updates and 46 hours. Peak memory uses the largest relative increase in the measured writer peak, leaf count or file size, with a further 25 per cent margin on the measured high-rank peak. If the resources do not fit, the planner stops before submitting either run. The same applies to star formation or black hole history at the input.

The [launcher](../../tools/g451_resume.sbatch) now takes `REV g451 --from-z29 PARENT_ID MODEL PARTNER_ID EFFECTIVE_NML_SHA256`. It recomputes the deck from the real parent, checks the planned digest and prints the absolute path and schedule before MPI. Global capacities and hydro physics are unchanged. Each model schedules one output at a = 0.04 with no backup. The size estimate comes from the measured parent files. The two new integrations and their matched [stellar and gas measurement](../../tools/g451_pair_update.sbatch) all depend on successful completion of the planner. The measurement also depends on both new outputs.

At the recorded queue check, job 1898540 was pending. The two redshift 29 outputs did not yet exist. No redshift 24 integration had been submitted.
