# IC 1954 angular predictions on the 768 grid

Grammar 1777113 completed 24 imaging cases in 30 min 7 s after 1776734
timed out. Both choices of centre and both disc orientations enter
the two boxes (64 and 96 kpc) at CO factors 0.5, 1 and 2. We verified
the case manifests and the assembled table checksums. The predictions
use only imaging data. The per-case tables duplicate slices of the
merged outputs for recovery. The angular comparison below combines
these 24 cases with 16 earlier models on the 256 and 512 grids.

## Opposing rays

[1777117](../ic1954_frame_1777117/summary.json) allows any single
translating frame per centre and orientation. Even after minimizing
the largest mismatch between the two Newtonian baryonic accelerations
over nine opposing pairs, none of the four geometries reaches 0.03 dex
on all pairs. The best maximum mismatch spans 0.03973 to 0.05249 dex
on three rings and 0.04609 to 0.06214 dex on five, using only the 768
grid across both boxes and all three CO factors. This diagnostic lets
the data choose a frame and supplies a lower bound on the mismatch.

## Angular separation

[1777119](../ic1954_angular_score_1777119/scores.tsv) and
[1777120](../ic1954_angular_score_1777120/scores.tsv) apply the original
weights. A centred spherical halo changes only the ring means. Removing
the linear response to radial and bisymmetric streaming gives gaps of
0.00803 and 0.10557 in units of 1e-12 m/s² for three and five rings.
The corresponding training values were 0.16921 and 0.32618.

The separate [512-only fit](../ic1954_even_force_1777118/margins.tsv)
tests another set of weights. When it projects out all products of the
velocity basis, the margin on the 768 cases is negative for three rings
and positive for five. Such a projection also removes all squared
speeds in that velocity family. A force contrast alone cannot establish
a gas velocity signal.

## Conditional precision at 120 km/s

The [noise calculation](../ic1954_angular_noise_1777125/summary.json)
assumes a circular disc, Gaussian errors and a gap equal to three
standard deviations. For the linear streaming projection the table
gives the largest common per-ray error in km/s over both geometries.
The [refit](../ic1954_precision_1777267/precision.json) uses all 40
cases, so its performance is in-sample. See the [bound derivation](../ic1954_precision_1777256/).

| Rings | Error model | Frozen weights | Refit | Upper bound |
|---|---|---:|---:|---:|
| 3 | Independent | 0.00156 | 0.03750 | 0.03751 |
| 3 | Beam overlap | 0.00310 | 0.05775 | 0.05780 |
| 5 | Independent | 0.01951 | 0.07208 | 0.07209 |
| 5 | Beam overlap | 0.03844 | 0.12749 | 0.12750 |

[1777124](../ic1954_angular_noise_1777124/) covers the ring-mean and
quadrupole projections. The beam model correlates errors but does not
blur the signal. No actual velocity uncertainties or rotation data
were opened. We cannot assign observational significance or select
between gravity models from this exercise.
