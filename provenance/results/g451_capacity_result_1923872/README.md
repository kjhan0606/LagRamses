# Second restart of the G451 capacity tests

Grammar job 1923872 completed in 56 seconds on 2 January 2027.
The [experiment](../g451_capacity_continuation_1923872/) continued
the control and expanded branches independently from their own saved
states. All four input files and all four outputs passed their
respective digest checks on Grammar. The [comparison](report.json)
found exact equality of the numerical arrays, attributes and particle
identities between capacities at both steps of each model.

| Model | Steps | Datasets per snapshot | Stars before and after | Sinks | Accretion rows in saved interval | Rows after output |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| ΛCDM | 5 to 6 | 217 | 111 to 121 | 1 | 2,109 | 2,109 |
| QUMOND | 8 to 12 | 250 | 65 to 98 | 2 | 16,872 | 0 |

Every compared event matched on its MPI rank, including the ΛCDM
accretion events after output. The [earlier differences](../g451_bh_clock_1923697/)
in the last update did not change the next saved state in this test.
The two runs shared each model's rank layout. Black hole counts stayed
below the original eight slots. The test does not establish accuracy
after exhausting the smaller allocation, explain the earlier roundoff,
or date the first stars in G451.

The [queued restart](../g451_z29_handoff_1923829/) still uses the
original allocation. Jobs 1923442 and 1923478 were [pending](../g451_plane_scan_1923976/queue.json)
at 08:29 KST. Keep the independent test files available until the
combined evaluation ends. The original manifests refer to
`/gpfs/kjhan/RAR_QUMOND/runs/g451_capacity_cont_cQUdewZB`. Run
`sha256sum --strict -c artifacts.sha256` here to check the archived
comparison and manifests.
