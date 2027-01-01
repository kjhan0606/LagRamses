# Ring orientations at the two G451 peaks

[Job 1923976](../g451_plane_scan_1923976/) passed five tests and
verified the inputs before reaching the time limit. The
[accounting record](previous.psv) and [validation log](previous-tests.txt)
refer to the original submission. No complete set of measurements
was available. The timing does not isolate a single cause.

Grammar job 1924027 uses the same four snapshots, two processors,
10 GiB of memory and a 20 minute allocation. The [new reader](../../tools/rar_zoom_ring_forces.py)
groups long lists of HDF5 selections by storage range and restores
the order of sampled rays. Only the reader and its test changed
among the files staged by the [script](job.sbatch). All 17 small
[regression tests](tests.txt) passed. The original
[angular sampling and sign conventions](../g451_plane_scan_1923916/)
apply. The batch job checks the original 64 azimuths against the
earlier native acceleration measurements at each model's own peak.

Output belongs in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_plane_scan_1924027`.
With the two sample arrays and planes.json beside [verify.py](verify.py),
run python3 -IsB verify.py to check the weights, the two spin directions
against the archived medians, and all sign fractions. The table uses
the full solid angle for each denominator. A change of sign here
refers to peculiar acceleration relative to the centre. The background
term and the velocity field do not enter the statistic.
