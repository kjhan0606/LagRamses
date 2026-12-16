# FDM force sensitivity to initial fine-cell phase interpolation

The fixed two-level composite run changes only the initial fine-cell wave
phase. The control samples the unwrapped periodic base-grid phase with
cell-centred trilinear interpolation. The baseline copies the phase from
the coarse parent. The runs use the same coarse wave field, gas state,
fixed refinement mask, pointwise wave density to 7.8e-16 in code units,
and 13 accepted time intervals from a approximately 0.01 to 0.0101.
The initial force reconstructed from the saved densities differs by
4.96e-15 in relative RMS between the two AMR runs.

| Quantity | Repeated phase | Interpolated phase |
| --- | ---: | ---: |
| Fine-cell phase error RMS (rad) | 0.04202 | 0.01028 |
| RMS current ratio to uniform within coarse parents | 2.84e-16 | 0.9665 |
| RMS current ratio to uniform between coarse parents | 1.9645 | 0.9825 |
| Final force discrepancy in fine interior | 4.724% | 4.713% |
| Final force discrepancy on fine side of refinement boundary | 5.120% | 5.092% |
| Force-change discrepancy in fine interior | 4.489% | 4.492% |
| Force-change discrepancy on fine side of refinement boundary | 5.028% | 5.010% |

The reference is the archived uniform 128 cubed solution from job
1766179. Force differences use the final uniform RMS force in each
region for normalization. Force change means final minus initial.
The maximum composite interface mass-balance error among the corrected
half drifts is 2.01e-16 in code mass units. The phase-only change restores
the fine-face current magnitudes to within 3.4 per cent in RMS and
leaves the evolved force discrepancy near five per cent. The result
makes the parent-wise initial phase discontinuity an unlikely dominant
source for the remaining force discrepancy in the base 64 cubed test.
The initialization of fine-cell density and the evolution operators
remain candidates. The test covers one fixed periodic patch and does
not establish accuracy for a galaxy model.

Grammar build 1766315 completed in 3 min 36 s. Simulation job 1766319
completed its evolution and wrote both scheduled snapshots. Its analysis
exited because the saved step-zero native acceleration is identically
zero in both runs and the original comparison divided by that zero norm.
Grammar read-only job 1766333 used the existing snapshots and replaced the
undefined relative comparison with a direct zero check and a reconstruction
from the mass fields. It completed in 28 s with exit 0 and passed the
input and output checksum checks. No simulation retry or extra snapshot
was needed.
