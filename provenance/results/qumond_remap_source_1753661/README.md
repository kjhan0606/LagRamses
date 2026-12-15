# Frozen density on the finer partition

Grammar 1753661 repeated the three [limited remaps](../qumond_limited_1753639/README.md) in both AGN settings. Sparse LU solutions with one grounded potential reproduced the recorded Newtonian and QUMOND fields to a relative RMS difference below 5.1e−8. Both Poisson equations were checked on all leaves including the grounded row. The field comparison uses volume weights and the same physical epoch within each pair.

Let C and F be the coarser and finer partitions, independent of time order. Project the finer solution to C by volume averaging. An intermediate solution on F copies the total baryonic density from C to every child. The change from C to the projected intermediate solution measures mesh response at fixed piecewise constant density. The subsequent change to the projected F solution measures the effect of the original subcell density on F. This path includes nonlinear response. The vectors add, with the sign reversed during coarsening. Their RMS amplitudes need the cross term in split.json to recover the total squared amplitude.

| Step | Newtonian mesh | Extra field mesh | QUMOND mesh | QUMOND subcell density |
| --- | ---: | ---: | ---: | ---: |
| 0 | 33.00% | 8.26% | 10.12% | 0.000041% |
| 1 | 2.98% | 3.64% | 3.63% | 0.000011% |
| 2 | 29.09% | 8.24% | 9.99% | 0.000568% |

Each denominator is the pre-change RMS of its own field on C. The two AGN cases agree at displayed precision. The smallest subcell effects approach the archived solver replay discrepancy. The large jumps persist with the full density field held fixed as a piecewise constant function. This identifies sensitivity to the mesh, including force extraction and averaging, in a dense synthetic test. It does not identify which partition is closer to the continuum or give an observed galaxy error.
