# Removal of completed RAR validation snapshots

On 1 January 2027, nine HDF5 snapshots from four numerical validation
runs were removed from `/gpfs/kjhan/RAR_QUMOND`. They occupied
20,225,736,704 allocated bytes (18.84 GiB).

| Grammar job | Files | Archived evaluation |
| --- | ---: | --- |
| 1780046 | 1 | The earlier parent-grid run failed the pre-cooling internal-energy check. The [endpoint comparison](../peak_limit_thermal_1780404/) and [time-step analysis](../peak_limit_thermal_1780524/) are available. Both corrected comparison snapshots remain on GPFS. |
| 1775842 and 1775861 | 4 | The [uniform-grid controls](../g434_uniform_pair_1775968_1775969/) independently verified both epochs of the QUMOND and Newtonian-baryon runs. |
| 1767092 | 4 | The [one-rank stellar restart comparison](../g434_popiii_restart_experiment_1767092/) was completed using the original outputs. The [later energy-history experiment](../g434_popiii_restart_energy_1767126/) tested the correction. Its outputs remain on GPFS. |

The [deletion ledger](removed.tsv) records the exact paths, sizes and
SHA-256 digests. The digests for the five large snapshots come from
the archived evaluations. The four small one-rank fixture files
were hashed before removal. The [plan](plan.json) records the
checked file identities and archived evaluation digests.

The [queue check](queue_check.json) found no references to the selected
files in active Grammar or Syntax jobs. The [post-removal check](verified.json)
confirmed all nine paths were absent and checked 37 protected files,
including G451 checkpoints and the first L13 run namelists. Effective
inputs, logs and compact results remain available. Analyses that need
the retired three-dimensional fields would require regenerating them.
