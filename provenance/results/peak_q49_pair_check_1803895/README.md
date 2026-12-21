# Matched redshift-49 outputs after the q_PP timeout recovery

The 100 Mpc/h parent-volume experiment follows the same selected q_PP site in the two models. It is separate from the six galaxy candidates in the 25 Mpc/h parent. At coarse step 316, job 1790730 reported 1,270 s for an update with less than 37 minutes until its time limit. Slurm denied extending the allocation from 30 to 32 hours. Step 316 is a live log entry. The latest verified restart read in this check is step 160 at a=0.01169987779057891 (redshift 84.47).

The existing conditional replay 1797577 must verify a timeout of 1790730 without a new snapshot before advancing from step 160 to 320. The original success branch and the conditional replay have separate consumers. No checkpoint request was sent to the live run: an unscheduled output would invalidate the assumptions of the replay. The new q_PP legs use the same validated runner and preflight 1797878 as the other site's segmented route.

| Step | QUMOND job | Required preceding job | Target expansion factor |
| ---: | ---: | ---: | ---: |
| 400 | 1803886 | 1797577 | 0.01519421272347606 |
| 480 | 1803887 | 1803886 | 0.01671340772891731 |
| 560 | 1803888 | 1803887 | 0.01847235636963006 |
| 621 | 1803889 | 1803888 | 0.02000715729523397 |

Each QUMOND leg uses a shared 16-rank allocation with 320 GiB and a 42-hour limit. The effective namelist in /gpfs/kjhan/RAR_QUMOND/runs/peak_z49_leg_JOBID/effective.nml requests one periodic checkpoint at the listed step. Each sets noutput=1, aout=1.1 (unreachable), tout=1e100 and fbackup=1e9. Four checkpoints at 12–16 GiB each give 48–64 GiB.

Grammar job 1803895 checked the actual step-160 QUMOND HDF5 header, source mode, epoch and digest against the matched LCDM epoch, all four staged routes and the candidate LCDM deck. Its preflight performs no evolution. LCDM job 1803898 requires success of that preflight, 1803889, and the step-320 matched LCDM job 1797593. At runtime it checks the actual four restart links, checkpoint headers, their measured expansion factors and the two independent source histories. Its effective namelist at /gpfs/kjhan/RAR_QUMOND/runs/peak_zoom_l49_1803898/effective.nml requests one output at a=0.02000715729523397 with noutput=1, tout=1e100, foutput=fbackup=1e9. It starts from the original LCDM ICs using eight MPI ranks, 256 GiB and up to 40 hours. That one checkpoint is estimated at 16–22 GiB. In total these five additional jobs plan for 64–86 GiB, with 58 TiB available at submission. Run outputs remain to be measured.
