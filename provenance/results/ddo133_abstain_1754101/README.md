# When should the DDO 133 comparison withhold a gravity label?

Grammar 1754101 used 767544f. The [simple spectra](../ddo133_beamline_1754065/README.md) supply 12 templates and the [expanded spectra](../ddo133_pressline_1754091/README.md) supply 15. We compare QUMOND to the union of the halo assignments in each library. The earlier [transfer experiment](../ddo133_flow_transfer_1754095/README.md) compared fixed pairs. Here each hypothesis may fit with any of its available templates.

Each of four cube corners serves once as the test block of 36 noise placements. For each template the radius is the 104th smallest Euclidean residual among its other 108 placements, close to a 95th percentile. We accept a family when at least one template lies within its own radius. Exactly one passing family gives a label. We keep both-pass and neither-pass trials separate. The classifier with a forced decision just uses the nearest template. The two reductions share visibilities and placements within each corner overlap. This empirical calibration offers no formal coverage guarantee.

Fractions below use all test placements, including withheld decisions, and give equal weight to each input template and reduction within the indicated family. They use only third harmonics.

| Input | Candidate library | Forced error | Wrong unique label | Correct unique label | Neither | Both |
|---|---|---:|---:|---:|---:|---:|
| Simple QUMOND | Expanded | 100% | 42.3% | 0% | 57.7% | 0% |
| Expanded halo | Simple | 69.9% | 21.6% | 6.5% | 62.9% | 9.0% |
| Simple QUMOND | Union | 5.7% | 0.09% | 55.3% | 2.4% | 42.2% |
| Expanded halo | Union | 3.2% | 0.49% | 66.4% | 3.1% | 30.1% |

The union includes the generating response. Its low error comes with frequent ambiguity and gives no bound for a missing response. Adding fifth harmonics still leaves 34.7% wrong unique labels for simple QUMOND with only expanded candidates. These diagnostics cannot validate a physical response law. The nonlinear tracer calculation uses different masses and does not yet supply calibrated spectra for this library. No observed rotation measurements enter.

[All averages](summary.csv) · [Corner counts](scores.csv) · [Template radii](limits.csv) · [Analysis](run.py)
