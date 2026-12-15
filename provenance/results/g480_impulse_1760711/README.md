# Accumulation of the Group 480 force difference

Grammar 1760711 at 1324d96f uses the same interim four samples as the [direct comparison](../g480_drift_1760668/README.md). Both expansion clocks must agree within 32 machine epsilons in relative terms. Each pair must have identical printed code time at the fine step immediately following collection. The logged times are rounded. All initial mass labels are fixed.

The [collector](../../tools/g480_probe.inc) records velocity before the synchronization kick. The solver chooses the effective half step per particle from its previous level and time interval. The stored averages do not include those per-particle intervals. We therefore use only the force channels.

The [calculation](../../tools/g480_impulse.py) integrates the L12 minus L11 field with trapezoidal weights in code time. Use either mean-subtracted acceleration or the symmetric trace-free local gradient on the initial octets. Normalize the integrated norm by the corresponding L11 integral norm. Coherence divides the integrated difference norm by the time integral of the difference norm. Unity means coaligned contributions. The left and right rules use the same trapezoidal denominator. Their vector difference norm measures sensitivity to endpoint choice. These tests cannot reconstruct the fine kicks between samples or bound quadrature error. No velocity measurement or physical spin estimate follows.

[First three intervals](impulse.csv) ending at a = 0.02156793

| Selection | Field | Integrated difference | Coherence | Left | Right | Endpoint spread |
|---|---|---:|---:|---:|---:|---:|
| Virial intersection | Vector | 0.599% | 0.737 | 0.612% | 0.645% | 0.385% |
| Inner union | Vector | 1.117% | 0.725 | 1.152% | 1.205% | 0.755% |
| Virial intersection | Shear | 7.801% | 0.714 | 8.026% | 8.452% | 5.318% |
| Inner union | Shear | 9.147% | 0.691 | 9.560% | 9.904% | 6.654% |

The sampled differences partially cancel. Left and right integral norms are close, but the norm of their difference remains appreciable. A spatial interpretation needs finer time sampling or velocities recorded directly after synchronization. Grammar 1760759 requests all 13 epochs after the L12 verification.

Verify retained outputs with `sha256sum -c artifacts.sha256`. Parent hashes refer to the run files and staged labels.
