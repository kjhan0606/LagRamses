# Initial FDM phase and current on the fine patch

Grammar job 1766310 read the step-zero all-wave composite snapshot from
job 1766242 and the coincident uniform 128 cubed snapshot from job 1766179.
The input and result checksums passed. The analysis used existing snapshots only.

The 32,768 finest AMR leaves share cell centres with the uniform grid.
After removal of the circular mean phase offset of 0.000816 rad, the
phase error is 0.0420 rad RMS and reaches 0.121 rad. The RMS FDM
density difference is 0.000177 in code units. The uniform FDM density
contrast on the same cells has an RMS of 0.00103.

| Fine-cell face pairs | Count | AMR phase increment RMS (rad) | Uniform phase increment RMS (rad) | AMR to uniform RMS current ratio |
| --- | ---: | ---: | ---: | ---: |
| Within one coarse parent | 49,152 | 1.38e-17 | 0.04850 | 2.84e-16 |
| Across coarse parents | 46,080 | 0.09245 | 0.04689 | 1.9645 |

The current comparison uses Im(conjugate(psi_left) psi_right). The
common hbar and inverse fine cell spacing cancel in the ratio. Both
cells at each face lie on the fine grid. The RMS ratio measures local
currents independently of their cancellation in the signed patch flux.

The single-rank initializer copies one base-grid phase into all fine
cells within each base cell. The stored wave field shows suppressed
flow within each parent and enhanced flow across parents at step zero.
The contribution to the evolved force discrepancy remains unmeasured.

Astra reviewed a phase-only control with centre-aware periodic
trilinear interpolation of the original unwrapped phase. The comparison
should hold density, coarse phase, gas, and grid geometry fixed and verify
initial gravity, mass conservation, and exact time sampling. The signed
composite current across refinement boundaries should be checked separately.
A reduction in force discrepancy would quantify sensitivity to phase
initialization. Residuals may also reflect interpolation error or the
evolution operator.
