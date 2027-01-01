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

## Results

Grammar completed job 1923515 with exit code 0. The number of leaf
cells changed on all 205 updates. The [measurements](report.json) give
the largest absolute fractional changes in the rms acceleration.

| Operation | Before restart, 158 updates | After restart, 47 updates |
| --- | ---: | ---: |
| Time evolution | 5.98e-3 | 6.09e-3 |
| Remeshing at fixed time | 3.53e-10 | 1.85e-10 |
| Field refresh | 5.55e-16 | 3.33e-16 |

Across the restart itself the fractional change was −2.22e-16.
Neither the restart nor remeshing produced an appreciable jump in
the global rms acceleration. The maximum fractional gas mass drift
within either segment was 2.16e-14 or less. The largest reported
solver residual was below 9.75e-10.

The [two synthetic tests](tests.txt) cover separation of the three
changes and rejection of missing, mistimed or mismatched records.
Run `sha256sum -c bundle.sha256` here to check the archived files.
The input and parent manifests refer to the original job directory
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_field_remesh_1923515` on Grammar.
The report records the length and hash of each analysed log prefix.
