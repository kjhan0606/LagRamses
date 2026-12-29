# Expansion and gas motion in the same snapshot analysis

Grammar 1885390 replayed the two G451 outputs at redshift 58.832
in 167 seconds on one CPU, with peak memory of 2.54 GiB.
The [analysis](../../tools/g451_pair_update.py) projects gas mass
and momentum onto the base grid once per model for the fixed apertures
and for the full volume. The calculation writes no field maps,
snapshots or backups.

The [earlier paired analysis](../g451_combined_check_1884753/) and
the replay give identical reports, decompressed tables for 2,015 cells,
and all previous measurements, including 36 rings. The added
`fixed_sites.volume` entry in `measurements.json` agrees with the
[independent census](../g451_box_expansion_1885302/census.json)
for all six selections and across the box. The densest and slowest
initial QUMOND spheres share a centre. The replay omits
two correlations with the initial maps to avoid rereading the initial
conditions. No sphere contracted at the four-cell radius. The minimum
fractional expansion rates in units of the Hubble rate were 0.86513
in ΛCDM and 0.92839 in QUMOND. Exactly one model showed slower
expansion than the background at 7,010,447 of 16,777,216 centres.

For the fourth pair use the [batch script](job.sbatch) at the
[recorded revision](revision.txt) with stage `step621`. For redshift
39 use `z39` and the identifier of the verified fourth-pair analysis
from a revision containing the cell table. The volume comparison
applies only before stars or sinks appear in either model. Analysis
of gas at fixed coordinates cannot follow the same material from
one output to the next.

The [archive manifest](archive.sha256) covers the compact record.
The input and output manifests refer to the original job directory
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_pair_update_1885390`.
