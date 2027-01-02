# G451 restart input copies on Grammar, 2 January 2027

Two small tests used copies of the same [step 4 checkpoint](../g451_q_transition_1919507/snapshots.sha256).
The [two copies](replaced.tsv) matched the SHA-256 digest of the
protected input from job 1919507. After checking the [jobs](accounting.psv)
and [queues](queues.json), we replaced each copy with a relative link.
The net saving was 89,159,680 allocated bytes after accounting for both
links. Both tests passed their parent and staging checksum checks after
the change. Keep the shared file in place and copy it before making edits.

The original failure of job 1921491 remains reproducible from its
separate outputs. The [header comparison](../g451_capture_audit_1924416/)
and [particle comparison](../g451_capture_rows_1924429/) both use those
files. The [corrected test](../g451_capture_grid_1924450/measured/)
completed separately. Its four temporary outputs had already been removed.

The [cumulative check](verification.json) starts with the [37 earlier
ledgers](../g451_capacity_cleanup_1923872/) and adds those four outputs,
the [34 temporary files](../g451_well_clock_1919072/measured/removed.tsv)
removed by job 1919072 and the two input copies. The [stream paths](streams.tsv)
include the original run directory to allow a check for duplicate entries.
The net saving across these 40 records was 656.774 GiB. This measures
allocated blocks at removal. Concurrent jobs also affect free space.

On Grammar run `sha256sum --strict -c bundle.sha256` here and then
`/home/kjhan/miniconda3/bin/python -IsB verify.py` to check the links,
the ledgers and the protected files. The two production snapshots at
redshift 39 are checked by size.
