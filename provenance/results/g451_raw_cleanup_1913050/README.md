# Retired G451 restart test data

On 1 January 2027 we removed five temporary HDF5 files after
their checks had completed. Two contain the step 576 outputs
of the eight- and 128-rank repeatability comparison in Grammar
1898620. Three are earlier repartitioned copies of the step
480 or 572 input. Jobs 1898581, 1898609, 1898663, and 1898668
completed the corresponding input and restart checks.

The receipt records the original checksums, current file sizes,
and assessments that predate the last recorded file changes.
We checked the active queue, production snapshots, and the writer
fixtures used by the live restart tests. The compact [cell](cells.json)
and [particle](particles.json) results for the repeatability
comparison are archived here.

The [removal ledger](removed.tsv) lists 72,754,273,728 logical
bytes and 72,766,636,032 allocated bytes. We verified the absence
of every listed HDF5 file. The queued cleanup job 1913050 was
held and cancelled after direct removal of these exact paths.
