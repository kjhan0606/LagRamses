# Cleanup of the G451 32-rank restart copies

We removed two temporary ΛCDM HDF5 copies from the G451 zoom at
redshift 58.832. Grammar jobs 1895712 and 1896246 generated the copies
by repartitioning the same eight-rank checkpoint. Job
[1899194](../g451_writer_1899194/comparison.json) verified both files
and compared all 359 datasets and 73 attributes. It found a single
difference in the stored rank count in the stellar source record.

The [removal ledger](removed.tsv) records 34,033,074,176 allocated
bytes (31.70 GiB). We checked the active Grammar queue and submitted
scripts before removal. The queued forward analysis uses the archived
writer comparison. The [verification](verified.json) records the
original ΛCDM checkpoint, the matched checkpoints and the previously
accepted QUMOND checkpoint at redshift 39. All remained available
with the same filesystem identities after removal.

The run manifests and [recorded comparison hashes](../g451_writer_1899194/checkpoints.sha256)
remain available. Repeating the historical comparison from the raw
arrays requires regenerating the two copies from the original checkpoint
with their archived [first](../g451_repack_1895712/job.sbatch) and
[second](../g451_repack_1896246/job.sbatch) conversion recipes.
