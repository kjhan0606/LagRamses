# CDM monopole at the parent peak

Grammar job 1776592 used the LCDM parent snapshot from 1775998 at z ~ 49.
We sum the Gaussian mass inside each sphere directly from particle positions.
The code checks the enclosed fraction against the noncentral chi-square CDF.
The table gives the relative L2 error (%) in the peculiar radial acceleration
over 14 radii from one to four L8 cells, with equal weight per radius.

| Gaussian sigma (cells) | CIC | TSC | CIC matched | TSC matched |
|---|---:|---:|---:|---:|
| 1 | 3.079 | 7.179 | 3.929 | 0.907 |
| 1.5 | 4.115 | 6.327 | 2.055 | 0.870 |
| 2 | 5.630 | 5.565 | 2.599 | 0.817 |

The first two columns apply the same Gaussian after mass assignment.
For matched widths we subtract the phase-averaged assignment variance
(1/6 for CIC and 1/4 for TSC in squared cell units) from the Gaussian
variance along each axis. Aliasing and higher moments can still affect the result.
Matched TSC agrees within 1% for this peak. This test covers only the
smoothed CDM monopole. It cannot establish the physical origin of the
outer residual in the earlier unsmoothed gas plus CDM comparison with QUMOND.
