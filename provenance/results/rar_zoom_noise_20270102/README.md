# Shared white noise fields for G205 and four zoom tests

On 2 January 2027 at 01:45 KST, we released 28,747,298,816 bytes
(26.77 GiB) of allocated space on Grammar after accounting for the new
links. Together with the [earlier receipts](../rar_peak_fields_20270102/),
this brings the total to 639,380,687,872 bytes (595.47 GiB).

We computed [full SHA-256 digests](hashes.json) of all 60 files.
The [ledger](replaced.tsv) lists 34 copies that now point to
[26 read-only originals](protected.json). Preserve these originals.
Use a private copy in a separate directory for any future writes.

* G205 jobs 1286049, 1290084 and 1290431 shared the four noise fields
  of job 1273554. All 12 matched the recorded digests from 1273554.
  Job 1286049 failed. Its logs and physical fields remain available.
* Jobs 1799475, 1799725, 1800013 and 1800336 each stored two copies
  of every noise field. Within each job, 22 files in total now point
  from the QUMOND directory to the corresponding file in the LCDM
  directory. Both sets matched the archived product manifests.
  All model-specific density and velocity fields remain separate.

We checked the [job history](accounting.psv), [two queues and 86 RAR
scripts](queues.json). We verified every link and repeated the checks
on [G451 inputs and checkpoints](verified.json). The same 832 paths
were protected throughout. No snapshots or jobs were changed.
The scripts and original file identities are on Grammar in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_phase2_jSDho3Cd`.
