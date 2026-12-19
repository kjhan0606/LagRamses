# Sensitivity of the initial gas comparison to spatial gradients

Grammar 1782509 used the same 20 input files as [1782500](../peak_ic_overlap_1782500/).
We projected the mean and three linear coordinate terms out of each
block field separately after seeing the raw correlations. This exploratory
check changes no simulation inputs.

At 24.41 comoving kpc/h and L14, the residual density variance was 0.0676%
of the original in the GR baryon-only seed used for QUMOND and 91.71% in
LCDM. The corresponding convergence fractions were 0.0697% and 91.39%.
The ratio of residual density standard deviations was 5.96e-6 (Q/L).
The small Q signal warrants a check against transfer support and numerical
precision before interpreting individual residual extrema.

| Block side in comoving kpc/h | Density r | Convergence r | Shared upper density ranks | Shared upper convergence ranks |
|---:|---:|---:|---:|---:|
|24.41|−0.00319|−0.00306|278/3277|277/3277|
|48.83|−0.00465|−0.00441|34/410|31/410|
|97.66|−0.01249|−0.01215|3/51|3/51|
|195.31|−0.01943|−0.01862|0/6|0/6|

The apparent anticorrelation depends strongly on the gradients of this
particular patch. Treat the pair as a comparison of matched volumes at
the same expansion factor. Before comparing objects track which initial
gas mass contributes to each descendant. Report absence of a counterpart
when appropriate. Gravity tests with identical baryon maps remain separate.
This calculation measures initial conditions only and cannot establish
a preference between gravity laws or the probability of galaxy formation.
