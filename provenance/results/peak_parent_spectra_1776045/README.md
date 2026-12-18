# Prediction of gas density change from the initial field

Grammar 1776045 reproduced the spectra and shell statistics of 1776034.
The target is the Fourier coefficient of the change in gas density
contrast from z = 99 to z ≈ 49. Each column in projection.csv uses one
predictor at a time. For a target mode, a real scalar multiplies its
initial predictor. Least squares fixes that scalar on the other modes
with the same squared integer radius. The fit excludes both target
and conjugate. The score is one minus summed squared prediction error
divided by summed squared target amplitude. Zero corresponds to predicting
no change. Negative scores are possible. A synthetic signed radial
transfer recovered unit score to within 1e-12.

The first two predictors are gas density contrast and minus the Fourier
divergence of peculiar velocity. The last two use minus the centred
divergence of acceleration from the initial baryon-only density.
The Newtonian and QUMOND force checks used the native initial RMS.
The LCDM rows have no force entries. At mean k = 0.400 h/Mpc the
QUMOND force score is 0.9906 for QUMOND evolution. Its initial density
and compression scores are both -0.0254. For LCDM the initial gas density
score is 0.9959.

This is a diagnostic of how a field evolves within one simulation.
The QUMOND force mixes input modes and uses the same field equation as
the simulation. Exclusion applies to the regression targets, not to
the initial conditions. Correlated modes share one realization. Scores
cannot establish independent predictive accuracy or favor one theory
observationally. Use independent seeds and resolution tests before
generalizing. Near the grid limit, truncation and storage errors also
matter.
