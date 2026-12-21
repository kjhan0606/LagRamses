# Second matched epoch for G1059, G487 and G503

Grammar accepted the following six jobs using runner revision d9a4c86a. All six were pending on their listed prerequisites when checked. These extend the [first matched epoch](../zoom_epochs_1803619_1803624/). The other three targets, G434, G451 and G470, already have corresponding continuations.

| Target | First QUMOND / ΛCDM checkpoint jobs | QUMOND continuation | ΛCDM continuation | Estimated new QUMOND / ΛCDM dump (GiB) |
| --- | --- | ---: | ---: | --- |
| G1059 | 1803619 / 1803620 | 1803807 | 1803808 | 20.0 / 30.0 |
| G487 | 1803621 / 1803622 | 1803809 | 1803810 | 8.4 / 12.7 |
| G503 | 1803623 / 1803624 | 1803811 | 1803812 | 15.7 / 23.6 |

At each site the QUMOND continuation waits for the first ΛCDM checkpoint, which in turn depends on the first QUMOND checkpoint. The QUMOND job restores its own step-160 state and requests one new dump at coarse step 320. It sets noutput=1, aout=1.1 (unreachable), tout=1e100, foutput=320 and fbackup=1e9. The ΛCDM continuation restores its own first checkpoint and saves one output at the expansion factor actually measured in the QUMOND continuation. It uses noutput=1, tout=1e100 and foutput=fbackup=1e9. Neither job schedules a backup. A failed prerequisite cancels the dependent run. Each run has a 46-hour limit, with 16 ranks and 320 GiB for QUMOND or eight ranks and 256 GiB for ΛCDM.

Planning used the first-epoch size estimates above, about 110 GiB altogether, with 58 TiB free at submission. The runner checks the measured parent file size and available space before launch. Each effective namelist is at /gpfs/kjhan/RAR_QUMOND/runs/GROUP_resume_MODEL_JOB/effective.nml, with the group in lowercase and model q or l. The runner also checks the parent checksums, matched starting times for the ΛCDM continuation, restored inventories, saved QUMOND clock, solver logs and actual new output. The six jobs address early gas evolution. Matched galaxies and their rotation curves require later snapshots and identification.
