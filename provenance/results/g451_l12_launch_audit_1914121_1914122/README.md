# G451 common-input L12 launch audit

The [verified L12 first steps](../g451_l12_first_1914115_1914116/)
supply the measured times and per-rank memory for the two evolutions.
Both namelists schedule one checkpoint at redshift 84.470978
and zero backups. The projected checkpoint sizes are 17.09 GB
for ΛCDM and 10.87 GB for QUMOND. The audit found 27.15 TB free
on GPFS. The runtime will write the exact decks into
the two job directories under
/gpfs/kjhan/RAR_QUMOND/runs/g451_l12_epoch_l_1914121 and
/gpfs/kjhan/RAR_QUMOND/runs/g451_l12_epoch_q_1914122.

| Model | Audit forecast | Accounted minimum wall time | Requested wall time |
| --- | ---: | ---: | ---: |
| ΛCDM | 10.60 h | 17 h | 20 h |
| QUMOND | 7.60 h | 12 h | 16 h |

The forecast scales the earlier full L12 intervals with the measured
first steps. The analysis does not measure the durations of the two
new evolutions.

The [placement trials](placement.txt) used the existing resource
requests. The ΛCDM job gained access to normal1 and the QUMOND job
to normal2. The new partitions offered trial placements on nodes
outside the scheduled L13 allocation. The [live queue record](slurm.txt)
preserves the estimates for the actual pending jobs separately.

The updated resolution registrar 1914290 waits for the L13 controller
1914271. It uses revision aa18f9393f3cde50bb8178c02e3e87b0480c5b26.
The corrected checksum receipt lets the comparison job become
eligible when the L12 and L13 checkpoints pass validation.
