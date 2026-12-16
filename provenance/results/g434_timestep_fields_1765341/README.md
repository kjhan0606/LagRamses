# Group 434 QUMOND timestep difference at z = 94.521516

Grammar job 1765335 completed after 2 h 49 s. It restarted from
the same step-eight checkpoint as the fine reference, used eight
steps of 0.170 rather than sixteen of 0.085, and wrote one
15,432,645,264-byte HDF5 endpoint and zero backups. Both runs reach
scale factor 0.01046884562391525. Job 1765341 verified both snapshot
manifests, identical native oct positions and child flags, and equal
leaf volumes for each region.

The volume-weighted RMS of the cellwise difference divided by the
RMS of the same fine-run variable is:

| Native field | Original zoom mask | Outside original zoom mask |
| --- | ---: | ---: |
| Baryonic density contrast | 1.706e-5 | 8.572e-6 |
| Gas velocity vector | 2.494e-5 | 1.422e-5 |
| Specific internal energy | 1.277e-4 | 1.276e-4 |
| Gravity acceleration vector | 8.350e-6 | 4.280e-6 |

The original mask contains 54,902,550 leaves. These numbers measure
time-step sensitivity relative to the total field on the fixed
pre-collapse mesh. The dedicated Newtonian-baryon snapshot and
dependent local comparison are still required to normalize each
difference by the corresponding change under the gravity switch.
The result supplies no time-step guarantee after refinement or
the onset of cooling collapse.

[Native field comparison](fields.json) · [Evolution check](evolution/comparison.json)
