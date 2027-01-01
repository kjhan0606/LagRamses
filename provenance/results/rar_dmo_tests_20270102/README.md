# Early dark matter tests at redshifts 4 and 1

On 2 January 2027 we removed [two HDF5 files](removed.tsv) on Grammar.
They occupied 6,469,992,448 bytes (6.03 GiB). Job 1269360 tested
refinement at redshift 4. Job 1269548 explored a restart to redshift 1
after the maximum velocity difference failed the restart test. Its input
checkpoint remains in place. The direct integration in job 1271100
provides separate snapshots at redshifts 4, 1 and 0. Their fields differ
from the trial outputs. Repeating the original particle measurements
from raw data would require rerunning those trials.

We matched both SHA-256 digests to the run manifests and checked the
[derived products](plan.json) from the [completed jobs](accounting.psv).
The HOP catalogues, group assignments, particle maps, member traces,
headers, logs and settings remain available. We checked [both queues](queues.json)
and 88 RAR scripts for references to the trials. The [checks after removal](verified.json)
confirmed the same 832 protected G451 paths and the presence of five
checkpoints and 209 initial condition files. The scripts and ledger are
on Grammar in `/gpfs/kjhan/RAR_QUMOND/audits/rar_dmo_tests_MK6i2rGr`.
