# Repeating the G451 ring comparison

Job [1923916](../g451_plane_scan_1923916/) stopped while converting
the first pair of snapshot units. The [exception](original.err)
occurred because splitting the input list supplied a string to a
function expecting a path. No joint measurement was published.

[Revision fb49e640b](revision.txt) converts the input to a path before
opening the snapshot. The [additional test](../../tools/test_g451_plane_scan.py)
passes a string through the actual HDF5 reader with one synthetic
oct, a constant field and unresolved rings. All [five tests](tests.txt)
passed. The [batch script](job.sbatch) remained unchanged. We verified
the submitted copy after the [preflight](preflight.json). Job 1923976
was [pending](queue.json) at 08:29 KST on 2 January 2027. Its output
directory is `/gpfs/kjhan/RAR_QUMOND/analysis/g451_plane_scan_1923976`.
