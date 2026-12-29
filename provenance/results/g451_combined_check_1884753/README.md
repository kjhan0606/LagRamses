# Joint analysis of the G451 outputs

Grammar job 1884753 read the existing pair at redshift 58.832 in
122 seconds on one CPU. The [analysis](../../tools/g451_pair_update.py)
now measures the two fixed sites and checks the density threshold
over the whole box at the same time as it measures the gas in rings.
The centres remain (126, 126, 127) and (190, 234, 38) on the base grid.
The location of the actual density maximum can change in later outputs.

The [earlier gas measurements](../g451_pair_update_1872055/) and all
36 ring tests agree exactly. The report differs only by the addition
of the scope field `pair`. The uncompressed masses of all 2,015 cells
agree byte for byte. The new section of the measurement file reproduces
the [density counts](../g451_sf_coverage_1884299/coverage.json) and
[expansion rates](../g451_expansion_1884603/expansion.json) in both models
exactly. No simulation advanced during this check.

For the next common output the [batch file](job.sbatch) accepts a
revision and `step621`. The QUMOND data at that epoch have already
passed a separate check. For `z39` the third argument must name the
verified paired step-621 analysis whose mass table is in that revision.
At each site both models use spherical apertures of two, four and
eight parent spacings and the same coordinates at all epochs. The
gas inside those apertures may change with time.

The [archive manifest](archive.sha256) covers this receipt. The original
input and output manifests refer to the files in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_pair_update_1884753`.
