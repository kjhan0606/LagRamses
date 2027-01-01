# G451 checkpoint recovery and first-report retry

Grammar watcher 1917914 waits for the terminal states of native
writers 1915476 and 1915477 and first report 1915482. It replaces
watcher 1917769. We verified the scheduler's copy of the new
watcher script before releasing it. The replacement preserves the
three dependencies and the existing GitHub status record.

If a report is missing, the status lists each writer separately.
For a completed branch the check verifies the sealed summary,
checkpoint manifest, native epoch and file size. The status reports
the writer's recorded HDF5 checksum, step and particle census.
The read-only report verifies the entire HDF5 file before analysis.

The watcher can retry the read-only report once after a node failure,
boot failure or preemption. A retry requires both sealed writer
outputs. The retry uses the original registered analysis and the
same checkpoints. It first tests the exact submission on Grammar.
The subsequent status job observes the replacement analysis.
An active-job query and a shared registration directory prevent
duplicate retries. A writer or physics failure remains visible
in the per-branch terminal record.

Sixteen regression tests passed. The scheduler fixture verified
the rejection of a failed preflight, followed by one registration
of the analysis and its status job. A second request reused the
existing registration. The fixture ran no integrations.

The active writers request 32 and 64 ranks with 400 and 384 GiB
per node, respectively, and have 28- and 36-hour limits. The
[placement checks](placement-test-only.txt) created no jobs. We
tested flexible placement with the same 25 and 24 GiB per rank.
Although the flexible QUMOND placement improved the forecast
relative to a new capped submission, both new submissions were
forecast to start later than the already queued pair.
