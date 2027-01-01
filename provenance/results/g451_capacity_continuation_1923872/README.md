# A second restart with the original G451 executables

In [test 1923418](../g451_original_capacity_1923418/), the two ΛCDM runs
reported slightly different accretion events after writing the last output.
[The step-by-step comparison](../g451_bh_clock_1923697/) places all 2,109
different entries after the dump. Agreement of the earlier entries alone
cannot establish whether the next saved state changes after a restart.

[Grammar job 1923872](launch.txt) reads each arm's own final state and
advances each through one more output. The [job script](job.sbatch) checks
the compiled executables and the source tables before and after the run.
The [four inputs](seeds.sha256) are isolated copies. Cleanup of the
previous test has no effect on the copies. The two controls within each
model use the same MPI ranks and domain boundaries. The [namelists](policy.txt)
request one output per arm and no backups. The four new dumps together
should occupy about 208 MiB. The small boxes deliberately include stars
and black holes and use enhanced star formation. The calculation cannot
predict when a galaxy will form in the cosmological G451 zooms.

| Model | Input a | Output a | Ranks | Black hole slots | Particle slots per rank |
|---|---:|---:|---:|---|---|
| ΛCDM | 0.027 | 0.028 | 16 | 8 to 2,000 | 4,096 in both arms |
| QUMOND | 0.02024 | 0.02036 | 4 | 8 to 2,000 | 65,536 to 1,048,576 |

The [analysis](../../tools/g451_capacity_continuation.py) checks the native
fields and attributes for exact numerical equality. It compares the order
and values of individual stellar and black hole records on each MPI rank.
For accretion it distinguishes events in the saved interval from events
after the final output. Any mismatch prevents a claim of full equality.
An EVALUATED marker records completion of the comparison. Check the
full_equality value for each model before interpreting the experiment.

## Memory in the production runs

The [launch settings](../g451_pair_update_1923299/forward/plan.json)
for redshift 29 still specify eight black hole slots. Both zooms have
automatic particle sizing disabled. The proposed change starts from a
verified checkpoint at redshift 29 or later. It leaves the existing
submissions and physical parameters unchanged.

The [preliminary estimate](headroom.json) uses the larger of the previous
per-rank RSS and any available [live sample](usage.psv). For ΛCDM we
have only the previous interval. We multiply the maximum by 1.25, then
allow 8,192 bytes per new sink slot and 256 bytes per extra particle slot.
The resulting estimates are 2.99 GiB per ΛCDM rank and 3.87 GiB per
QUMOND rank. The corresponding requests are 10 and 6 GiB. The estimate
must be updated with measured peaks at the restart. Mesh refinement and
particle growth can change the required memory.

The [production sample](live_q.json) shows no stars or sinks in QUMOND
at the most recent recorded mesh at 07:46 KST on 2 January 2027.
The [earlier allocation check](../g451_original_restart_checks_2666abff7/)
and the preceding strict comparison also apply to any deployment.

## Status at submission

At submission the [queue](queue.txt) showed job 1923872 waiting for
priority. No result from this second restart is available in this record.
The [ten software tests](unit.log) check the treatment of individual
events, including missing events and differences after an output.
The working directory on Grammar is
`/gpfs/kjhan/RAR_QUMOND/runs/g451_capacity_cont_cQUdewZB`.
The [input checksums](inputs.sha256) cover the staged files there.
The local `bundle.sha256` covers only the files in this archive.
