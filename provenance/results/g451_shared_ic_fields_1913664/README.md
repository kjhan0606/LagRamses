# G451's original and enlarged initial fields

Grammar job 1913664 compared the original L12 ΛCDM realization with
the level-12 fields stored in the new L13 hierarchy at redshift 99.
The two files have different grid origins and sizes. We matched cells
by their translated coordinates within the same 2,015 traced level-8
parent cells. All 8,253,440 selected level-12 cells were marked in
both realizations. The [result](comparison.json) gives equal weight
to each cell and uses the original field norm as the reference.

| Field | Relative L₂ difference | Smallest Pearson correlation |
|---|---:|---:|
| Gas density contrast | 11.09% | 0.993971 |
| Gas velocity components | 0.042–0.090% | 0.999998 |
| CDM displacement components | 0.071–0.151% | 0.999993 |
| CDM velocity components | 0.072–0.148% | 0.999994 |

The mean gas density contrasts are 0.01567393 and 0.01567352. The
rms contrasts about their respective means are 0.09299 and 0.09011.
The rms cell-by-cell change in density contrast is 0.01046. The two
realizations share the traced volume and the base modes. The [padded
grids](../g451_noise_prefix_1911390/) at levels 11 and 12 and the
transfer tables also differ between the original and enlarged
hierarchies. A resolution control uses the [L12 view of the same L13
initial conditions](../g451_grafic_cutoff_1911436/) to separate the
resolution choice from these changes to the initial fields.

The [accounting](slurm.psv) records a 20-second read-only analysis
with two CPU cores. The [QUMOND counterpart](submissions.psv), job
1913665, waits for the verified L13 initial-condition pair from
1912083 and will apply the same selection. The [reference digests](reference.sha256)
come from the verified seed archive. We checked the [realized field
digests](measured.sha256) before and after reading the completed ΛCDM
member. The job wrote compact measurements and checksums.

The [common-input L12 evolution jobs](../g451_l12_common_epoch_1913722_1913723/)
now wait for the two reader checks. Each model will provide a checkpoint
at the same first redshift planned for the L13 runs.
