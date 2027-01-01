# G451 QUMOND restart tests on Grammar

The [scheduler record](scheduler.txt) identifies two small tests. The
production writers 1915476 and 1915477 keep their original inputs and
dependencies. The [capture experiment](../g451_q_sink_merge_probe_1920013/)
remains disabled in those writers.

## Restart with two black holes

The step-4 checkpoint from 1781748 contains 33 stars and two sinks.
It predates the cloud attributes. The native reader rejects a legacy
checkpoint that contains live particles. We therefore replaced pending
job 1921307 with 1921491. The old job had no dependents and used zero
seconds. The [new launcher](../../tools/g451_q_capture.sbatch) uses the
QUMOND restart build from 1916390, including the cooling and stellar
updates. The [compile check](capture/build-check.sha256) covers the five
modified objects and the linked executable. The native MPI calculation
was pending when the job was registered.

We compared the L13 cut and continuous step-4 files from
[1919507](../g451_q_transition_1919507/snapshots.sha256). All 250 HDF5
datasets agreed exactly. Only the output schedule attributes differed
(`noutput`, `aout`, `tout`). The snapshot at a = 0.02012 has 33 stars,
two black holes and 4,218 cloud particles. Both cloud widths are 0.03125
in box units. We checked that both inputs use the same gas fields and
stellar tables. The staged input has the original cut file digest
`409b149e7157bdf02777f480768947c809f2d67755d9a732df254b2a948632ce`.
The active copy remains under `seeded/input` in
`/gpfs/kjhan/RAR_QUMOND/runs/g451_q_capture_Uo6Z3rPA`.
We removed an [identical temporary copy](capture/duplicate-removed.sha256)
after checking every file. The [output policy](capture/output_policy.txt)
lists all five namelists. Four ranks share 16 GiB for up to 12 minutes.

The seeded control uses twice the nominal cell radius and a spatial
criterion to exercise the numerical capture. The preloaded controls
also apply the relative velocity test. Both restart decks explicitly
request HDF5 input. The [checker](../../tools/g451_q_capture_check.py)
reads the wrapped Intel records, checks feedback on the incoming
catalogue, and looks for the first subsequent mass deposition at the
same step and time. The two archived logs contained eight and four
complete feedback records and 20 and ten sink source records. Tests
with inserted capture records verified the ordering check. Seventeen
unit tests passed across the capture reader, ledger and sink capacity
suites. A native result still requires the event ledger and the
uninterrupted and restarted outputs.

## Comparison across three executable pairs

Job 1919627 stopped after one second during [module loading](comparison/failure.txt).
The [analysis](../../tools/g451_q_transition_check.sbatch) uses Python
and the nine previously saved HDF5 files. We removed the unused compiler
module, checked the isolated imports on Grammar, and verified the
[original input manifests](comparison/verified.sha256). Job 1921495
requests three CPUs and 6 GiB for up to five minutes. It compares the
L13, fallback and L12 restarts through step 8. It writes no snapshots
or backups. The step-4 comparison above does not establish agreement
at step 8.

The full submission records are in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q_capture_submission_W8913FjC`
and `/gpfs/kjhan/RAR_QUMOND/analysis/g451_q_transition_recovery_IFPraBQD`.
The stored batch scripts matched their submitted copies. The stellar
and sink counts above refer to a small test box. The high-resolution
G451 zoom has yet to reach the first common output.
