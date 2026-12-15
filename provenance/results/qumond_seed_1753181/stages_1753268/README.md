# Same-time gravity changes across the three remaps

Grammar 1753268 replayed the source and energy audit of 1753181. Face connectivity was rebuilt from the physical leaves. The two stored potentials reproduced the Poisson equations, phantom source and published acceleration at the tolerances in paired_composite.py. The total change also reproduced the previous independent common-volume RMS. See summary.json under remap and stages for each run.

Let N and Q denote the Newtonian baryon and total QUMOND acceleration vectors. E = Q − N. We averaged each field on the common coarsening of the two partitions at fixed time. Each percentage below divides the volume-weighted RMS change by the pre-remap RMS of that same field. Results agree to the displayed precision with AGN enabled and disabled.

| Step | N | E | Q | Cosine between changes in N and E |
| --- | --- | --- | --- | --- |
| 0 | 33.00% | 8.26% | 10.12% | 0.732 |
| 1 | 20.33% | 5.78% | 7.09% | 0.801 |
| 2 | 16.27% | 5.41% | 6.39% | 0.792 |

The common-volume L1 difference of integrated baryonic mass stays below 2e-18 in code units. This does not preserve the subcell distribution. For the total squared change, the N term contributes 6.0–8.4%, E contributes 58.7–63.1%, and twice the inner product contributes 30.9–33.8%. These are a vector identity. E depends on the Newtonian solution, so the partition cannot assign independent solver errors. This synthetic mass concentration has no measured rotation curve. The chronological sequence is not a resolution ladder.
