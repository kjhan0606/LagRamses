# Retired RAR hydro validation snapshots

On 1 January 2027, three HDF5 snapshots were removed from the RAR
calculation directory on GPFS. They occupied 46,128,496,640 allocated
bytes (42.96 GiB). The [deletion ledger](removed.tsv) records the exact
paths and the original snapshot checksums.

Grammar jobs 1782431 and 1782432 wrote their diagnostic snapshots at
coarse step eight after exchanging the initial gas velocity fields at
fixed density. The [velocity comparison](../peak_velocity_interaction_1782436/)
and the [angular momentum analysis](../peak_seed_spin_1794080/) remain
available. The density exchange, flux exchange, and four-way velocity
measurements also remain available. The original, unexchanged model
runs were kept.

Grammar job 1766148 saved a Group 434 ΛCDM snapshot after four coarse
steps at redshift 65.58 and used a Courant factor of 0.8. Job 1766149
completed the matched-redshift comparison. Its
[density](evidence/g434_matched_late_pair_1766149/density.json),
[thermal](evidence/g434_matched_late_pair_1766149/thermal.json), and
[Jeans](evidence/g434_matched_late_pair_1766149/jeans.json) measurements
are archived here. The [later ΛCDM integration](../g434_work_match_1793781/)
with a Courant factor of 0.1 and the QUMOND comparison snapshot remain
on GPFS.

The [queue check](queue_check.json) found no references to these files
in active jobs on Grammar or Syntax. The [post-removal check](verified.json)
confirmed the absence of all three files and checked 19 reference
files and 18 small diagnostic files. The run directories still
contain their inputs, logs, and headers. Repeating an analysis that
requires the deleted three-dimensional fields would require those
snapshots to be regenerated.
