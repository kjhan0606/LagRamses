# Reference parent startup at z = 99

Grammar 1781075 and [1781076](../peak_reference_gate_1781076/) advanced
the [reference fields](../peak_reference_ic_1781020/) for two steps.
Both used a periodic 256³ gas mesh, the existing fixed-grid flux limiter
and a primordial composition. Stellar enrichment and cooling were on.
Neither run formed stars or sinks. The unresolved AGN channel was off.
Neither wrote snapshots or backups.

| Quantity | QUMOND | LCDM |
|---|---:|---:|
| MPI ranks | 16 | 8 |
| Occupied leaf cells | 16777216 | 16777216 |
| CDM particles | 0 | 16777216 |
| Gas mass in code units | 1.0000000243 | 0.1565133345 |
| Final scale factor | 0.01001894109 | 0.01012601733 |

The maximum QUMOND field residual was 6.18e−13. The initial native
rms acceleration was 6.2928133252e−7 in code units. Both runs had
positive internal energy in the checked complete states and balanced
face records. The seven Q stages and six LCDM stages differ in their
ordering. No limiters activated. The Q level-9 slot was empty.

These checks address initialization, particle roles, the uniform
transport kernel and early cooling. Endpoints differ in scale factor.
Compare only after synchronizing epochs and checking time refinement.
There is no evidence here for AMR accuracy or a resolved galaxy.
