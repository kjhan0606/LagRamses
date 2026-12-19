# ΛCDM zoom at the same endpoint with and without an additional restart

Grammar 1791636 used eight ranks and the 18-field build from
[1791622](../peak_qpp_pop_1791622/). Unlike the rejected attempt
1791611, this binary includes the Population III extension of the
stellar source record. The native restore passed the identity check.
The initial mesh reached L14 with a cap of L15.

Both calculations descend from step 9 of [1790530](../peak_qpp_early_l_1790530/).
The first advanced through a = 0.010080 to a = 0.010084. The second
read the a = 0.010080 snapshot and advanced to the same endpoint.
Both had 52,235,093 leaves and 49,970,817 CDM particles at step 11.
The maximum reported gas mass drift was below 4.5e-11 on both paths.
The three new snapshots occupy about 50.4 GB in total. Their checksums
are listed in full.sha256. The files remain in
`/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_restart_1791636`.

The [energy history](../peak_source_history_1791653/) missed an update
after reading step 10. The [dynamical comparison](../peak_l_restart_compare_1791639/)
uses matched coordinates and particle IDs. Neither test covers the
first restart from step 9 or a later star-forming galaxy.
