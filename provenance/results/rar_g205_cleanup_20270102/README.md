# Group 205 single-epoch feasibility tests

On 2 January 2027 we removed two HDF5 snapshots from Grammar. The
[ledger](removed.tsv) records 13,559,463,936 allocated bytes (12.63 GiB).
Job 1290834 tested particle coverage at a = 0.0101. Job 1290886
tested adaptive refinement up to a = 0.02. Separate integrations
provided these two outputs. Later tests sampled both epochs within
each integration, so we kept all four snapshots from the adaptive
run (1290972) and the fixed-map control (1292078). Their fields differ
from the earlier outputs. New measurements of the discarded fields
would require rerunning the original tests.

We computed both full SHA-256 digests and matched them to the input
records of the tracer analyses (1290952 and 1290958) and the separate
proximity and gas checks (1290874 and 1290918). The [plan](plan.json)
identifies 27 small files checked by digest, including the particle
counts, gas inventories, tracer measurements and settings. It also
records the identities of the four later snapshots. The [job history](accounting.psv)
covers thirteen completed jobs. We checked the [Grammar and Syntax queues](queues.json)
and 87 RAR scripts before removing the files.

The [verification](verified.json) confirmed that both paths were absent
and that the four later snapshots and the archived measurements passed
the same checks as before. We also checked 832 protected G451 paths,
including the input manifest check, and verified the metadata of five
checkpoints and 209 initial condition files. The audit scripts are on
Grammar in `/gpfs/kjhan/RAR_QUMOND/audits/rar_g205_preflight_StNjT8Fx`.
