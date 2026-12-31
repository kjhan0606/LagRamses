# G451 L13 continuation to the common redshift-49 epoch

At 04:21 KST on 2027-01-01, Grammar confirmed that registration job
1914548 was pending on afterok:1914271. It replaced pending job 1914273
with the same submission resources. Slurm accounting recorded 1914273
as cancelled. The initial L13 ΛCDM and QUMOND jobs are 1914117 and
1914118, respectively. The controller 1914271 depends on both jobs.

The registration uses LagRamses revision 4b0ac0ac777577f86d67c1ce48dff635498a24e0
and verified input stage 1914078. The Slurm spool copy matched the file
extracted from that revision. The Grammar receipt is at
/gpfs/kjhan/RAR_QUMOND/analysis/g451_l13_z49_rebind_4b0ac0ac7775.

The existing L13 sequence targets redshifts 84.47 and 71.08. After both
runs verify their redshift-71 checkpoints, the new planner estimates the
cost of reaching a = 0.020007157295233967 using each branch's measured
MPI run time and step count and its integration clock. This scale factor
matches the verified L12 QUMOND reference (1804835, step 621) and agrees
with the L12 ΛCDM reference (1804836, step 772) to roundoff. Both L12
reference inventories contain zero active stars and zero sinks.

The planner submits both branches only when the projected run fits within
46 hours and 1024 additional coarse steps per branch, the measured peak
rank memory has 25 percent headroom, and the filesystem has room under
the paired output budget. It keeps 32 ranks for ΛCDM and 64 for QUMOND and
schedules one HDF5 checkpoint per branch. It requests zero backups.
If a limit is exceeded, the planner saves its estimates for resource
review. The redshift-49 run restores the redshift-71 writer's checkpoint
and checks the restored field, layout, clocks and particle inventories.

Five Python regression cases passed using modules from the pinned commit.
A local scheduler fixture also passed registration, both redshift-71
restart paths, registration of the redshift-49 planner after both
redshift-71 jobs, and both redshift-49 restart paths. The fixture used
mock Slurm commands, mock rank logs and placeholder checkpoint files.
The live L13 runs were still waiting for allocation at the time of this
record. Grammar separately showed the L12 redshift-39 analysis controller
1914530 waiting on ΛCDM job 1913267.
