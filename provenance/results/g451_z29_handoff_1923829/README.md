# G451 restart after the matched output at redshift 29

The [controller](../g451_pair_update_1923299/forward/children.jsonl)
submitted the ΛCDM branch with the two redshift 39 parents. It reused the
earlier QUMOND submission. The [QUMOND input manifest](q_inputs.sha256)
records the same namelist digest as the paired plan. The two policies
differ in their account of the starting populations. The [single
branch](q_policy.json) records only the QUMOND population. The [pair
job](accounting.psv) requires both writers to finish successfully.

## What the restart programs accepted

The [test](replay.py) replays that combination with the queued code
and the candidate code. Both configurations read file 6 on the original
32 and 64 ranks. Both prepare one output at scale factor 0.04 in file 7
with no backup. Both reject an unrecorded change to the star formation
efficiency or the sink limit in the parent. The [complete list of
edits](dry.json) shows the clock and file changes. The candidate also
changes the two storage settings below.

| Storage setting | Queued code | Candidate |
| --- | ---: | ---: |
| Maximum live sinks in each run | 8 | 2,000 |
| Particle slots per QUMOND rank | 65,536 | 1,048,576 |
| Particle slots per ΛCDM rank | 8,000,000 | 8,000,000 |

Job 1923829 uses revision `e7331a832`. A later Git commit cannot
change that job's continuation. The [candidate tests](../g451_original_restart_checks_2666abff7/)
and [second restart](../g451_capacity_continuation_1923872/) still
require evaluation. The [earlier comparison](../g451_original_capacity_1923418/)
found differences in the black hole accretion log. We left the current
allocations, dependencies, restart settings and physics unchanged.

## Limits and reproduction

The [08:19 KST sample](progress.json) on 2 January 2027 shows the QUMOND
run at step 902 with zero stars and sinks. ΛCDM was pending. The test
used synthetic end steps 1220 and 960, synthetic header and overlap
records, and substitutes for the particle and stellar table readers.
The executable files and their digests are real. The test never invokes
either executable. Only the production comparison can verify the actual
saved fields, stellar tables, particle counts and restart memory.

On Grammar, run the commands below in this directory with the original
builds and controller records available. Temporary files are removed
after each case.

```sh
sha256sum --strict -c bundle.sha256
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -IsB replay.py | cmp - dry.json
```
