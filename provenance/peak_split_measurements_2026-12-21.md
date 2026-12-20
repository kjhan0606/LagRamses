# Step 320 after the first QUMOND wall time limit

Slurm reported TIMEOUT after 22:00:29 for 1789313 on 21 December.
Its last logged coarse update was 241. Its only output directory was
the inherited 00002 from the verified step 160. No new snapshot or
backup was available. The [existing split recovery](peak_segment_recovery_2026-12-19.md)
became eligible. At 07:40 KST 1796620 was pending on priority.
Neither the step-240 checkpoint nor step 320 has been established.

We rechecked approved.sha256 for both effective inputs under
`/gpfs/kjhan/RAR_QUMOND/runs/` in peak_split_1796620/effective.nml and
peak_split_1796621/effective.nml. The two restarts use nrestart 2 and 3,
nstepmax 241 and 321 and foutput 240 and 320, respectively. Both use
noutput = 1, aout = 1.1, tout = 1e100 and fbackup = 10⁹. Each run
expects one periodic file of 10–16 GiB. No scheduled backup is due.
The two files together require about 20–32 GiB. Free space was 96.8 TB.
No new evolution was submitted for this repair.

## Downstream measurements

The earlier gas analysis 1792256 depends directly on 1789313. The
earlier contraction analysis 1792224 and offset comparison 1792235
depend on it through 1789434. The chain cannot succeed after the
timeout. We preserved those records and checked the active queue for
duplicate consumers before submitting the following small CPU analyses.

| Job | Prerequisite | Inputs checked on execution |
|---|---|---|
| 1798969 | 1796621 | Split 320, baryonic Newtonian control 1791919 and earlier mass analysis 1792247 |
| 1798970 | Matched ΛCDM 1798653 after 1796621 | The same QUMOND and Newtonian fields plus the matched ΛCDM result |
| 1798991 | 1798970 and 1792225 | Both sites and their earlier shell contractions |

The first two submissions use 22678c1a and the existing
[step-320 reader](tools/peak_q320_route.py). The
[offset analysis](tools/peak_shell_offset.sbatch) at 67a73fad
requires 00004 in the split branch and checks the three producer paths
and pinned source. It accepts the older estimator for the earlier
measurements only after verifying the two-line difference that selects
the checkpoint. The [replay at step 160](results/peak_shell_offset_1798990/)
reproduced the [previous result](results/peak_shell_offset_1792234/summary.json)
byte for byte. This verifies the existing measurements and historical
source checks. It does not validate the future 320 data.

At the queue check, q_PP job 1790730 was still running.
The paired offset job requires its original branch via 1790736 and
1792225. If the other site also times out, do not use those job IDs
for the recovery branch. Verify that site's actual checkpoint and
matched ΛCDM provenance first. The existing l_PP matched field and
trajectory jobs 1798655 and 1798656 were unchanged.
