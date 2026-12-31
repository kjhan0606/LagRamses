# QUMOND cooling executable for the G451 restart

Grammar planner 1915949 waits for the first verified ΛCDM and
QUMOND snapshots from jobs 1915476 and 1915477. It supersedes
pending planner 1915871 and pins the revision in this record.
The first QUMOND continuation checks the release manifest and
the hash of the executable that wrote the input snapshot.
When both match, it uses the verified executable from
`/gpfs/kjhan/RAR_QUMOND/builds/g451_l13_q_cooling_1915893`.
Later restarts inherit the executable of their verified parent.

The release packages the executable from the
[paired cooling validation](../g451_cooling_reuse_1915893/README.md).
The validation matched all 128 cooling records and 250 HDF5
datasets, including the stellar and black-hole populations.
The verified executable reduces each high-resolution cooling
sweep from 26 to 14 whole-box scans. The integration forecasts
use the existing measurements until the continuation supplies
new timings.

Thirty-seven regression tests passed. A selection test used
the archived native executables to verify the first QUMOND
restart, subsequent inheritance, the ΛCDM branch, and use of
the parent's executable when the release is unavailable.
The [Slurm record](slurm.psv) gives the queue state on registration.
