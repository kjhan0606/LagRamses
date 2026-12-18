# Sensitivity to CDM mass assignment at l_PP

Grammar 1776565 used the LCDM parent snapshot at a = 0.020007157295234255. We held the gas, particle positions, QUMOND solution, gradient operator and aperture fixed. We deposited dark matter with cloud-in-cell (CIC) or triangular-shaped cloud (TSC) weights. A third calculation applies the separable filter [1,22,1]/24 to the CIC density. It adds 1/12 cell squared per axis to the phase-averaged CIC variance and thus matches the TSC second moment. It does not match all higher moments or aliasing. The TSC check verifies partition of unity, first and second moments and total mass.

| Assignment | QUMOND / LCDM vector RMS | Vector residual | Inner fit | Outer radial residual |
|---|---:|---:|---:|---:|
| CIC | 0.7274 | 12.96% | 0.7108 | 7.84% |
| Filtered CIC | 0.7399 | 12.90% | 0.7353 | 6.48% |
| TSC | 0.7681 | 13.59% | 0.7998 | 1.99% |

The vector fit uses all 257 cells. The radial prediction uses the fitted inner 32 cells and evaluates the outer 224 as in [1776528](../peak_shell_force_1776528/). The CIC to TSC vector shift is 38.55% of the CIC model difference in norm. Its shell projection is 25.56% of the radial model difference. These fractions use unscaled fields. The change in the best inner multiplier also affects the outer prediction. All 14 shell means are inward for each assignment.

The 7.84% parent residual depends on mass assignment. This result does not identify which estimate is more accurate. The particle sampling, L8 grid, and high redshift limit the interpretation. A single parent aperture cannot establish the detectability of a galaxy rotation curve difference.
