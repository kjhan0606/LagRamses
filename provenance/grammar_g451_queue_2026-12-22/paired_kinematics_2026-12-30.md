# Paired G451 gas measurements at outputs 00004 and 00005

Grammar accepted two analysis jobs on 2026-12-30 KST. Both were pending
at submission. Each requests one CPU, 5 GiB and 15 minutes. Neither
writes snapshots or changes the hydrodynamic integrations.

| Analysis | Required successful jobs | Source revision | Stage and arguments |
| --- | --- | --- | --- |
| 1890162 | 1804836 | fde0fee293469be4982a24d99b1214a50b88779d | `step621` |
| 1890199 | 1804893, 1804895, 1890162 | e28956da4f30630836f4ca9cbc3857fec9f096e6 | `z39 1890162 fde0fee293469be4982a24d99b1214a50b88779d` |

The [first script](https://github.com/kjhan0606/LagRamses/blob/fde0fee293469be4982a24d99b1214a50b88779d/provenance/tools/g451_pair_update.sbatch)
uses the revision tested on [output 00003](../results/g451_combined_check_1885390/README.md).
QUMOND 1804835 had already finished. The [single-model measurements](../results/g451_pair_update_1880119/README.md)
cannot supply the paired mass table. The [second script](https://github.com/kjhan0606/LagRamses/blob/e28956da4f30630836f4ca9cbc3857fec9f096e6/provenance/tools/g451_pair_update.sbatch)
reads the verified table from 1890162 and checks both restart manifests
against the inputs to 1804893 and 1804895. Synthetic tests accepted a
consistent pair and rejected a different revision, QUMOND alone, a
damaged table, a changed ΛCDM checkpoint manifest and a missing
QUMOND checkpoint entry. The live handoff awaits the fourth pair.

The SHA-256 digests of the batch scripts returned by Slurm matched Git.

    01bec93b655ed6e0511f5d0947f88382a1523b38459d1dd6731371af8e04fc66  1890162
    29b03848a5d281dd9e227983d25d4d1cbc666b61ebfd5e4f1b8bd3059b5fb4b7  1890199

For each job, check `G451_PAIR_VERIFIED` with the expected stage in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_pair_update_JOBID/COMPLETE` and
verify `artifacts.sha256` before reading `report.json` and
`measurements.json`. Check star counts, resolved cells, azimuthal
dispersion and radial motion before interpreting any ring speed as
rotation. The clock estimates exclude queue delays.
