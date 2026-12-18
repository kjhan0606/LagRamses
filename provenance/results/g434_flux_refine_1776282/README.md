# Cooling and transport at fixed expansion

Grammar job 1776282 reused the 2 and 4 step fields of [1776262](../g434_flux_cooling_1776262/) with net flux enabled. Six new runs used 8, 16 and 32 steps for Newtonian baryons and QUMOND. Each run covered 0.04 in supercomoving time from z=49. The script verified the common endpoint, initial gas density, cooling receipts, mass, proper time and gravity impulses. No snapshots or backups were written.

Let D be the QUMOND internal energy density minus the Newtonian value. Each row gives volume-weighted L2 norms in code units. The last column divides the norm of the change in D by the norm of D at the finer step.

| Steps | Newtonian change | QUMOND change | Finer D | Change in D | Relative change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 to 4 | 5.262e-12 | 5.262e-12 | 5.215e-15 | 5.462e-16 | 10.47% |
| 4 to 8 | 3.670e-12 | 3.670e-12 | 5.516e-15 | 3.077e-16 | 5.58% |
| 8 to 16 | 1.349e-12 | 1.349e-12 | 5.672e-15 | 1.597e-16 | 2.82% |
| 16 to 32 | 7.919e-13 | 7.918e-13 | 5.750e-15 | 8.103e-17 | 1.41% |

For 8, 16 and 32 steps, D has apparent order 0.979 and successive changes have cosine 0.996. Each individual energy field has cosine about −0.833. The last shift in each field is about 138 times the final separation. The paired series therefore gives much stronger evidence for convergence of the difference than for the absolute thermal history.

For 16 to 32 steps the signed projection of the cooling term on the change in D is +3.288 times the net change. Transport contributes −2.288. The transport sum includes the first pre-kick state so the common initial energy cancels on subtraction. The relative closure residual is 6.6e-7. Each individual field gets about 101.5% of its projected change from cooling. These are bookkeeping projections of coupled terms. They do not isolate the underlying cause of the reversal. A direct test of the cooling time conversion and source integration is warranted before interpreting the absolute energy.

This is a fixed gas mesh with an imposed external field in QUMOND. No dark matter, star formation, feedback or enrichment enters the test. It gives no galaxy-scale LCDM comparison.
