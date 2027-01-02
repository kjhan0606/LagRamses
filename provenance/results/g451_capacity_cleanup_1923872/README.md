# G451 restart tests on Grammar, 2 January 2027

The [previous audit](../g451_q_grid_restart_1920177/) covered 35 ledgers.
Two further ledgers bring the [total](verification.json) for 1–2 January to
701,476,448,256 allocated bytes (653.30 GiB). The sum counts each path once
and deducts the blocks used by replacement links. Concurrent writes on GPFS
also affect free space.

| Test | Files removed | Allocated bytes |
| --- | ---: | ---: |
| [Original restart](first/removed.tsv), job 1923456 after check 1923442 | 6 | 272,875,520 |
| [Second restart](removed.tsv), four isolated input copies and four outputs from job 1923872 | 8 | 361,906,176 |

The [first comparison](first/checked/report.json) records the differences
in the accretion log. Both models passed the [next comparison](../g451_capacity_result_1923872/report.json)
including the saved states and event records. The [four jobs](accounting.psv)
had finished before removal of the second set. We checked the [queues](queues.json)
for the second test directory and job ID and checked all eight SHA-256
digests against the archived manifests. The effective inputs, logs and
comparisons remain available. Measuring a field outside the archived
comparisons would require rerunning the small tests.

Run the following commands on Grammar to verify the archive and review
all 37 ledgers against the current files. The check also verifies the
sizes of both redshift 39 production checkpoints. The QUMOND file already
appears among the five checkpoints in the earlier audit.

```sh
sha256sum --strict -c bundle.sha256
/home/kjhan/miniconda3/bin/python -IsB verify.py
```
