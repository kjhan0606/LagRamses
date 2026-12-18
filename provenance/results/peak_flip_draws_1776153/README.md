# How much does the short-wave acceleration depend on longer waves?

Grammar 1776153 generated 16 pairs of Gaussian fields at z = 99 with
the same signed baryon transfer and normalization as the 100 Mpc/h
baryon-only input. Draws 8 through 23 are separate from the first
eight boxes. Seed zero reproduced the archived reversal correlations
within 1e-5 and does not enter the statistics. Each pair shares all
input modes with wavelengths at or below 25 Mpc/h.

We measure the Fourier modes of minus the divergence of acceleration.
The table gives median within-pair correlations and the ratio of
summed squared differences to summed powers of both fields, with a
leave-one-box-out jackknife standard error. The box is the sampling
unit. The two tests share the original member of each pair.

| Integer radius | Operation on long modes | Median r | Power ratio |
|---|---|---:|---:|
| [4,8) | Reverse signs | -0.6910 | 1.690 ± 0.013 |
| [8,16) | Reverse signs | -0.9301 | 1.927 ± 0.004 |
| [4,8) | Independent redraw | 0.1477 | 0.867 ± 0.018 |
| [8,16) | Independent redraw | 0.0005 | 1.000 ± 0.003 |

All 16 reversals gave negative correlations in both bands. Independent
draws largely remove the correlation without forcing its sign. The
Newtonian fractional RMS change remained below 1.9e-11 in both bands.
For independent redraws the expected squared difference at fixed
short input equals twice the conditional variance. Sign reversal
breaks this independence and its ratio can exceed one. These results
apply to the initial field in a specified baryon-only background.
They do not measure a change in evolved density or observed RAR scatter.
