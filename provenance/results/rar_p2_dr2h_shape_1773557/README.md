# How much can local curvature tell us in J130235?

[Figure](../rar_p2_dr2h_structure_1773560/structure.pdf) from Grammar
1773560. The top panels show median QUMOND minus NFW speed with 16th
and 84th percentiles across 1024 paired draws. The two stellar priors
are separate. The lower panels show ideal forced-choice accuracy. The
FWHM of the synthesized beam along its major axis sets the radial unit.

Grammar 1773557 repeated the stress tests and used their nominal evaluation
block. We hold the mean of the two curves at every radius fixed. We then
remove from their difference either nothing (Full), a constant (Offset),
a least-squares straight line (Linear) or the line joining the end rings
(Ends). Each transformation preserves the second differences on the
included rings. In the five-ring experiment we set the central intrinsic
difference to zero before convolution and discard the central aperture.
We recompute gas streaming, spectral response and spatial convolution
for each synthetic pair. No emission weight required clipping a negative
squared streaming speed. The transformed curves are diagnostic constructs.

Given the exact pair, receding side and nuisance parameters, the two
Gaussian predictions share covariance C. Their separation is the norm
of their difference whitened by C. For equal prior probabilities and
no abstention, the optimal success probability is the normal CDF of
half this separation. We average that probability over pairs. The
same six odd spectral projections per ring and correlated noise as
1773413 apply. This measures information in these projections alone.

| Six rings | RMS speed difference, km/s | After linear removal | Ideal accuracy | After linear removal |
|---|---:|---:|---:|---:|
| Constant SFR prior | 10.59 | 1.68 | 87.29% | 56.94% |
| Formed mass prior | 12.99 | 2.53 | 91.23% | 58.44% |

RMS values are medians over draws. The radial trend dominates this
comparison. The residual carries little information even with the
simulated pair known. These ideal accuracies cannot be applied to the
actual galaxy. The separate [decision experiment](../rar_p2_dr2h_calibrate_1773549)
allows inconclusive outcomes and has unknown nuisance parameters.
Neither analysis used the resolved observed velocities. The statistical
NFW comparison does not include tidal stripping or hydrodynamic evolution.
