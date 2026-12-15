# Uniform reference for the frozen-density QUMOND comparison

Grammar 1753669 solved the periodic Newtonian and QUMOND equations with finite differences and FFT inversion at 32³, 64³ and 128³. An asymmetric 8³ test compared both acceleration fields against sparse LU on identical uniform cells. For each [remap](../qumond_remap_source_1753661/README.md), all solves used the same piecewise constant density on the coarser of its two partitions. Volume averages of every acceleration vector were taken on that partition before differencing. Each RMS difference below is normalized by the projected 128³ RMS of that field. The two AGN cases agree to the reported precision.

| Step | Actual mesh change | Newtonian coarse / fine vs 128³ | QUMOND coarse / fine vs 128³ | QUMOND 64³ to 128³ |
| --- | --- | --- | --- | --- |
| 0 | Removed 6 grids | 45.99% / 21.62% | 12.28% / 6.49% | 1.02% |
| 1 | Removed 28 grids | 46.09% / 46.03% | 12.66% / 12.20% | 1.02% |
| 2 | Added 23 grids | 46.08% / 25.65% | 12.66% / 7.69% | 1.02% |

The finer partition is closer to all three uniform QUMOND references. Steps 0 and 2 have much larger improvements than step 1 despite fewer changed grids than step 1. The gain of 0.46 percentage points at step 1 is smaller than the final reference shift. The 32³ to 64³ QUMOND shift is about 3.16%. The Newtonian reference still changes by about 5.98% from 64³ to 128³. The finite 128³ reference cannot establish a continuum error bound. The evidence motivates testing which cells around the dense peak must stay refined. It supplies no uncertainty estimate for a resolved galaxy disc.

In fft.json the field order is Newtonian then total QUMOND. Reference shifts are 32³ to 64³ and 64³ to 128³. Input digests identify the original Grammar archive.
