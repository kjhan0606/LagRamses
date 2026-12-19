# Calibrated L14 zoom after the Grammar node failure

At step 159 the launcher for 1782728 reported the failure of grammar075.
Slurm restarted the job in the same directory. The second attempt refused
to overwrite the claimed directory. No verified step-160 dump was available.
The previous logs and the cancelled step-320 input directory are intact.

| Job | Prerequisite | Output |
|---|---|---|
| 1789254 | Verified step 8 of 1782177, restart 1782448 and MPI check 1782719 | QUMOND step 160 |
| 1782492 | 1789254 and verified early ΛCDM 1782345 | ΛCDM at the measured step-160 expansion factor |
| 1782551 | 1782492 and completed 1782544 | Common velocity and acceleration increments |
| 1782602 | 1782492 | Growth of block-averaged gas contrast |
| 1789261 | 1782492 | Velocity and gravity covariance with bulk and gradient terms |
| 1789313 | 1789254 | QUMOND step 320 and an overlapping restart interval |

The pinned ΛCDM runner and the three analyses read the verified QUMOND
output through the former 1782466 path. They must check the completion
marker and manifests. The producer records its actual ID in origin.txt.
The earlier pending analysis jobs 1782805 and 1782816 pointed directly at
the failed output. Job 1789261 combines the two measurements.

The two replacement QUMOND runs disable automatic requeue. Each has
16 ranks, 20 GiB per rank, shared placement and a 22-hour limit. The staged
decks match their original hash manifests. Both have noutput=1, aout=1.1,
tout=1e100 and fbackup=1e9. Each writes a single periodic HDF5 dump and
checks that no other snapshot or backup was created. Free space was
160 TiB at staging. Each runner checks for 32 GiB at launch.

| Effective namelist | Revision | Restart | foutput | nstepmax | Dump estimate |
|---|---|---:|---:|---:|---:|
| /gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_segment_1789254/effective.nml | e895106c | 1 | 160 | 161 | 12–16 GiB |
| /gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1789313/effective.nml | 91845fdc | 2 | 320 | 321 | 10–16 GiB |

Job 1789313 replaces cancelled job 1782680. The step-320 runner uses
the same mode-63 executable and two-cell source widths as the parent.
The restart changes only the three schedule entries above. Neither a
successful launch nor the absence of stars at the first checkpoint proves
that these runs will pass the no-birth and overlap tests.
