# Gas contrast at l_PP for a = 0.011699877790578905

Grammar 1790689 ran 2c093595. See [the definitions and run
conditions](../../paired_zoom_candidates_2026-12-20.md#separate-the-initial-gas-distribution-from-subsequent-evolution).
The calculation uses gas density contrasts on a common comoving grid.
The spatial columns use D = Q − L, G = Q − N and ΔQ = Q − Q₀.
The three signed coefficients project each term onto D. The final
coefficient projects G onto ΔQ. Both ratios use RMS amplitudes.

| Block (kpc/h) | Removal | rms(D) | Initial | Other evolution | Gravity | G/D | G/ΔQ | G along ΔQ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 97.66 | centered | 5.4880e-2 | 0.79977 | 0.20021 | 1.203e-5 | 3.116e-5 | 4.198e-1 | 4.064e-1 |
| 97.66 | detrended | 4.9605e-2 | 0.79727 | 0.20273 | 4.082e-9 | 9.181e-7 | 4.238e-1 | 4.141e-1 |
| 48.83 | centered | 6.8545e-2 | 0.79849 | 0.20150 | 7.834e-6 | 2.510e-5 | 4.198e-1 | 4.064e-1 |
| 48.83 | detrended | 6.4299e-2 | 0.79670 | 0.20330 | -1.462e-9 | 7.255e-7 | 4.248e-1 | 4.152e-1 |
| 24.41 | centered | 8.0971e-2 | 0.78827 | 0.21172 | 5.629e-6 | 2.128e-5 | 4.199e-1 | 4.064e-1 |
| 24.41 | detrended | 7.7402e-2 | 0.78608 | 0.21392 | -1.535e-9 | 6.064e-7 | 4.251e-1 | 4.154e-1 |

This step-160 replay used the earlier pilot normalization. The gas
measurements match the 16-sample integration in [the resolution test](../peak_shell_resolution_1790617/).
At the smallest block width, subtracting the mean gives a gravity
response with 42% of the RMS of the QUMOND change. This is only
2.13e−5 times the much larger QUMOND to ΛCDM difference.
The [calibrated step-8 calculation](../peak_contrast_terms_1790688/)
used different initial amplitudes. We cannot use the two results as
one time series. The spatial sensitivity of the pilot limits the
precision of the radial measurements.

Each row uses the same cells. The scale labels give comoving block
widths. Removing a gradient changes which modes contribute. Neither
choice corrects for a difference between model transfer functions.
The results are conditional on the adopted baryon-only background
and initial fields. These calculations precede any stellar disc.

The input manifest points to the original runs on Grammar. Run
`sha256sum -c artifacts.sha256` here to verify the compact archive.
