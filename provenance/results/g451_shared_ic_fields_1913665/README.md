# G451 QUMOND initial fields on the shared L12 cells

Grammar job 1913665 compared the original QUMOND L12 initial conditions
with the L12 fields stored in the new L13 hierarchy at redshift 99. The
comparison uses the same 8,253,440 cells in 2,015 registered base cells.

| Baryon field | RMS difference | Relative L2 difference |
| --- | ---: | ---: |
| Density contrast | $2.6400\times10^{-9}$ | $1.3698\times10^{-5}$ |
| (x) velocity in code units | $3.4466\times10^{-6}$ | $3.7030\times10^{-5}$ |
| (y) velocity in code units | $1.8989\times10^{-6}$ | $3.7232\times10^{-5}$ |
| (z) velocity in code units | $4.5543\times10^{-6}$ | $4.0458\times10^{-5}$ |

The density contrast differs far less in QUMOND than in the
[corresponding ΛCDM comparison](../g451_shared_ic_fields_1913664/), where
its relative L2 difference was 0.11088. The common-input L12 experiments
use the level-12 fields of the new hierarchy in both models. This controls
for the differences in the original fields when we compare the evolved
[gas and forces](../g451_ic_resolution_1913906_1913926/) at the next
shared output.

[Measured fields](comparison.json)
