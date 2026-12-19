# Gas contrast at l_PP for a = 0.01007596192292711

Grammar 1790688 ran 2c093595. See [the definitions and run
conditions](../../paired_zoom_candidates_2026-12-20.md#separate-the-initial-gas-distribution-from-subsequent-evolution).
The calculation uses gas density contrasts on a common comoving grid.
The spatial columns use D = Q − L, G = Q − N and ΔQ = Q − Q₀.
The three signed coefficients project each term onto D. The final
coefficient projects G onto ΔQ. Both ratios use RMS amplitudes.

| Block (kpc/h) | Removal | rms(D) | Initial | Other evolution | Gravity | G/D | G/ΔQ | G along ΔQ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 97.66 | centered | 4.5508e-2 | 0.98930 | 0.01070 | 3.265e-8 | 8.206e-8 | 3.245e-2 | 2.984e-2 |
| 97.66 | detrended | 4.1060e-2 | 0.98921 | 0.01079 | 5.037e-12 | 2.463e-9 | 3.378e-2 | 3.152e-2 |
| 48.83 | centered | 5.7384e-2 | 0.98960 | 0.01040 | 2.089e-8 | 6.546e-8 | 3.245e-2 | 2.983e-2 |
| 48.83 | detrended | 5.3835e-2 | 0.98957 | 0.01043 | -4.228e-12 | 2.090e-9 | 3.684e-2 | 3.169e-2 |
| 24.41 | centered | 6.8952e-2 | 0.99044 | 0.00956 | 1.451e-8 | 5.457e-8 | 3.246e-2 | 2.983e-2 |
| 24.41 | detrended | 6.6022e-2 | 0.99051 | 0.00949 | 4.087e-12 | 2.083e-9 | 4.479e-2 | 3.187e-2 |

This calibrated step-8 calculation reproduced the [previous shell
measurements](../peak_paired_shells_1790573/). The initial contrast
dominates the difference with ΛCDM across all three block sizes.
After subtracting the mean, the matched gravity response has 3.25%
of the RMS amplitude of the change in the QUMOND field. At 24.41 kpc/h
the response falls from 3.76e−9 to 1.38e−10 after subtracting a linear
gradient. The QUMOND change itself falls even more. This explains why
the ratio rises when we remove a gradient.

Each row uses the same cells. The scale labels give comoving block
widths. Removing a gradient changes which modes contribute. Neither
choice corrects for a difference between model transfer functions.
The results are conditional on the adopted baryon-only background
and initial fields. These calculations precede any stellar disc.

The input manifest points to the original runs on Grammar. Run
`sha256sum -c artifacts.sha256` here to verify the compact archive.
