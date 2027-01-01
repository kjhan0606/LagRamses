# Field strength across the G451 QUMOND restart at redshift 39

Grammar job 1923515 reads the rank-zero logs from 1910324 and 1913546.
It covers 158 updates from step 621 to 779 and the next 47 through step
826. The last endpoint at redshift 36.244 is the [logged state](../g451_pair_progress_1913267_1913546/live.json)
of a running calculation. The two logs refer to the same HDF5 restart.

The [analysis](../../tools/g451_field_remesh.py) compares the volume
weighted norm of the potential gradient at the start and end of each
time step. It then holds time fixed and compares the norm before and
after the mesh changes. A third comparison uses the refreshed field on
the new mesh. The two log segments also provide independent evaluations
at the restart. This extends the [single-step check](../g451_qumond_energy_1913546/)
to the two successive integrations. The gas audit tests mass, cooling
and heating, and reconstructs the printed energy diagnostic.

A small change in this global norm can mask compensating changes at
different locations. A local force test is still required before
interpreting a rotation curve. The printed energy residual cannot
establish conservation of the gravitational energy.

## Status

At 05:46 KST on 2 January 2027 the job was pending with reason Priority.
The [two synthetic tests](tests.txt) cover separation of the three
changes and rejection of missing, mistimed or mismatched records.
Check `/gpfs/kjhan/RAR_QUMOND/analysis/g451_field_remesh_1923515`
for the completion marker, checksums and measured report.
