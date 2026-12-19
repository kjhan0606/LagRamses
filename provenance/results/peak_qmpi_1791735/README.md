# Four-rank restart during primordial mass return

Grammar 1791735 used the [opt-in build](../peak_qmpi_build_1791726/)
with the [serial source test](../peak_pop_fresh_1791712/) initial
fields and SSP inputs. The cloud widths were 1/32 in comoving box
units. The continuous run wrote step 192 when a first exceeded
0.020304, then step 200. The resumed run read the same step 192
file on four ranks and wrote step 200. It verified the source identity,
rank layout, synchronized clock and three checkpoint completion markers.
The step 192 file was unchanged after use.

The science checks are in [1791736](../peak_qmpi_check_1791736/).
The raw snapshots and per-rank logs remain at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_qmpi_1791735` for the comparison
with displaced initial fields and the negative reader test.
