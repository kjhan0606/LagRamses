# Parent reference for the registered L14 target

Grammar 1776515 reads the LCDM parent at a = 0.02000715729523397 and reconstructs both gravity fields at l_PP on the common L8 mesh. The QUMOND calculation uses the LCDM gas without particles. The LCDM calculation includes the same gas and the particle contribution. Use fixed.json for this comparison. The q_parent_over_lcdm entries in summary.json instead refer to the separately evolved QUMOND gas.

The direct least-squares fit to the local vector fields reproduces the residual inferred from their alignment in [1776494](../peak_source_scatter_1776494/). For radii two and four cells the RMS ratios are 0.70316 and 0.72737. The best nonnegative multipliers are 0.69636 and 0.72124. Relative residuals are 0.13874 and 0.12956. Both comparisons concern the parent snapshot. The restricted zoom requires its own snapshot and a shifted centre.
