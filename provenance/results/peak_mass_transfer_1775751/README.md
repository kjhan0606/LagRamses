# Gas fluctuations at fixed initial baryon mass

Grammar 1775751 checked both z = 99 transfer tables against those
of the [paired L13 inputs](../peak_pilot_l13_1775518/). The normalization
follows peak_parent_music.py. For the density contrast we sum
A (2π/L)^3 k^ns T_b² per mode with A = 3.02318319258e−11 and ns = 0.965.
For peculiar velocity we sum over Cartesian components, using the
velocity transfer and the branch's velocity factor with k^(ns−2).
The cross term uses signed transfers for the same white noise.
These are ensemble moments. No selection on peaks enters.

At the common mean baryon density each mass M defines a comoving
radius R = [3 M h / (4π × 2.77536627e11 Ω_b)]^(1/3) in Mpc/h.
We apply a spherical top hat W(kR), then separately W(kR)−W(2kR).
The latter suppresses the common background. It compares two nested
means, so its variance includes their covariance. Mass denotes an
initial baryonic scale, not a final halo or stellar mass.

| M (solar masses) | R (Mpc/h) | Density rms ratio, sphere | Ratio, nested difference | Difference ratio, continuum |
|---:|---:|---:|---:|---:|
| 1e8 | 0.106 | 0.01623 | 2.598e−6 | 3.007e−6 |
| 1e9 | 0.227 | 0.02010 | 1.387e−5 | 1.606e−5 |
| 1e10 | 0.490 | 0.02573 | 7.601e−5 | 8.799e−5 |
| 1e11 | 1.055 | 0.03436 | 4.292e−4 | 4.971e−4 |
| 1e12 | 2.274 | 0.04830 | 2.490e−3 | 2.892e−3 |

Ratios divide the baryon-only GR seed by LCDM baryons. The 100 Mpc/h
box uses exact lattice multiplicities out to 192 fundamental wavenumbers
and a continuum tail to the L13 axial Nyquist frequency. We also integrate
from 1.1e−5 h/Mpc to this cutoff without a box. Across all entries halving
the matching wavenumber changes scaled moments by less than 9e−5.
Halving the log grid density changes them by less than 5e−9.
The cross-term change uses the geometric mean of the two variances
as denominator. These checks concern integration only. The model omits
zoom interpolation and the exact cubic cutoff. The continuum comparison
does not solve the missing long-mode problem for nonlinear QUMOND.

Small initial gas fluctuations in Q persist without the box cutoff.
Neither these GR seed predictions nor their ratios describe growth
after switching on QUMOND. Input hashes refer to the Grammar directory.
