# Matched gas initial conditions for Group 451

At redshift 99, the two zooms cover the same 2,015 traced parent cells. Each parent contains 4,096 refined cells. The generator reused the same white noise on all five levels. At level 8 all 16,777,216 noise values also match the original periodic reference after translating coordinates. The matched region was selected from the LCDM parent by halo mass.

| Gas field at level 12 | LCDM | Baryon-only QUMOND initial conditions | QUMOND / LCDM | Cross-correlation |
| --- | ---: | ---: | ---: | ---: |
| Mean density contrast | 0.015674 | −0.000192 | | |
| RMS density contrast about the regional mean | 0.092990 | 0.000017692 | 0.00019026 | 0.00442 |
| RMS peculiar velocity about the regional mean (km/s) | 10.0791 | 0.011213 | 0.0011125 | −0.53961 |

We give each finest cell equal weight. The velocity statistic is the three-dimensional rms after subtraction of each model's bulk velocity. At fixed parent cell the rms density contrasts are 0.07555 and 0.0000012585. The RMS values describe the realized initial fields inside the trace. They do not estimate a power spectrum for the full periodic box.

The QUMOND calculation adopts a signed baryon transfer computed with general relativity for a baryon-only background. The two models therefore start with different perturbations in the same region. Subsequent differences in collapse or rotation speed probe the combined initial conditions, expansion history, matter content and force law. These measurements precede collapse and do not identify a galaxy in the QUMOND run.

Grammar job 1801685 generated and validated both initial conditions. Job 1802002 compared density and velocity in the trace. The original analysis and seed directories are named in the accompanying report and checksum manifests.
