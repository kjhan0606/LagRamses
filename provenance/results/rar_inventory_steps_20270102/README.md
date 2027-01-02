# Two completed particle inventory tests on Grammar

On 2 January 2027 we removed [two HDF5 files](removed.tsv) that occupied
4,898,455,552 allocated bytes (4.562 GiB). Each dark matter test stopped
after one coarse step. Job 1269469 counted 17,032,121 particles in two
mass classes. Job 1273720 checked 23,509,074 unique particle IDs across
levels 8 to 11 for Group 205. We kept the inputs, executables, logs,
headers and particle inventories. New particle measurements or a full
replay of the original file checks require rerunning the tests.

Both [jobs](accounting.psv) had completed. We checked [both queues](queues.json)
and 56 submitted RAR scripts. The original run manifests supplied the HDF5
digests. We matched the files to the GPFS index by inode, size, allocation
and modification time and verified the [compact records](plan.json) by
digest. We kept the separate mass tests 1272135 and 1272867 because the
Group 205 and 218 zoom launchers check their output digests.

The checks [before](before.json) and [after](after.json) removal covered
832 protected G451 paths and included size checks of the redshift 39 pair
and the QUMOND checkpoint at redshift 29. The [43 records](verification.json)
account for 662.021 GiB including the [earlier removals](../g451_capture_retired_1921491/).
Other jobs can change available space independently. On Grammar run
`sha256sum --strict -c bundle.sha256` here and then
`/home/kjhan/miniconda3/bin/python -IsB verify.py`. The working record is
`/gpfs/kjhan/RAR_QUMOND/audits/rar_inventory_steps_Iq9Ug23c`.
