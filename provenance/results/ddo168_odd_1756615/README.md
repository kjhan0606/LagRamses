# DDO 168 odd harmonics in the observed velocity field

Grammar job 1756615 completed in 9 s. The script recovered the observed and
beam-mixed three-ring bends of all 384 rows of job 1756468 to absolute tolerance
1e-10. This development galaxy was already used to design the analysis.

For 2,166 common H I positions the two circular velocity templates share the
mask and conditional intensity weighting with a 13.5 arcsec Gaussian beam.
Each annulus uses a simultaneous constant and harmonics through order three.
The first cosine is oriented positive. The third harmonic residual is the
root mean square over the three rings of the length of the observed minus
predicted (C3,S3) vector, in line-of-sight km/s. The template separation uses
the same operation on the two predictions.

## Third harmonic at 512 cells

| Inclination | Observed amplitude | QUMOND residual | Baryons + NFW residual | Template separation |
|---|---:|---:|---:|---:|
| 57 deg | 4.179–4.411 | 3.937–4.163 | 3.949–4.176 | 0.038–0.041 |
| 63 deg | 4.722–4.864 | 4.590–4.706 | 4.557–4.677 | 0.056–0.058 |
| 69 deg | 4.720–4.816 | 4.619–4.763 | 4.590–4.728 | 0.057–0.067 |

Ranges cover 32 analysis variants per inclination. Both templates miss most
of the measured third harmonic. This comparison cannot identify the cause.
Test departures from circular motion and geometry before using these terms
to discriminate gravity models. The prescribed NFW halo represents one
comparison and does not span cosmological galaxy formation predictions.

## Score conventions

The rms3_q and rms3_halo columns are residuals. The scores repeat the
physical RMS columns for nested modes and trial covariance choices.
The joint mode adds both third harmonic terms to C1 and S1. Each score
projects out a constant and linear trend in C1 after whitening. The added
distance is the square root of the increment in squared distance.
The independent and beam overlap kernels assume unit per-position variance.
Correlations can increase the incremental distance even for a small direct
third harmonic difference. These distances have no calibrated significance.
The summary selects 512 cells and the beam kernel. The CSVs retain both
resolutions and both covariance assumptions.
