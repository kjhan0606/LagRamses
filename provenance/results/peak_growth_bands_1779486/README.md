# Which wavelengths account for the long-wave prediction?

Grammar 1779486 and [1779487](../peak_growth_bands_1779487/) used
5b7be52d. We compare the change in gas density contrast from z = 99
to a = 0.020007157295234 in a periodic 100 Mpc/h box. The two pairs
use the same reversed long waves. Each pair includes a full run F
and a run L initialized with only wavelengths above 25 Mpc/h. Both
measurements subtract their own initial field. The control N contains
Newtonian baryons without CDM. Q uses QUMOND with the same initial gas.

The score in a Fourier band is 1 − Σ|F − L|² / Σ|F|². We count both
members of conjugate pairs and fit no coefficients. Power shares are
relative to all measured bands within each full run. The volume score
is their power-weighted mean. Mode intervals include their lower edge
and exclude the upper edge except for 112. Wavelengths are comoving.
The table uses the unsmoothed fields.

| Mode | Wavelength (Mpc/h) | Q score | N score | Q power (%) | N power (%) |
|---|---:|---:|---:|---:|---:|
| 4–8 | 12.5–25 | 0.911 | 0.00089 | 68.39 | 99.925 |
| 8–16 | 6.25–12.5 | 0.973 | 0.572 | 20.96 | 0.0135 |
| 16–32 | 3.125–6.25 | 0.926 | 0.591 | 7.38 | 0.0152 |
| 32–64 | 1.56–3.125 | 0.734 | −0.069 | 2.49 | 0.0252 |
| 64–96 | 1.04–1.56 | 0.239 | −0.732 | 0.612 | 0.0162 |
| 96–112 | 0.89–1.04 | −0.234 | −0.943 | 0.165 | 0.0053 |

The Q volume score is 0.91454 without smoothing and 0.92337 with
a one-cell Gaussian. The corresponding N scores are 0.00087 and
0.00103. The near-zero N aggregate conceals positive scores in two
bands of very low power. The lowest band accounts for almost all N
power. In Q the first two bands contribute about 89% of the raw power.
The last band has a Q RMS ratio of 1.016 but cosine 0.393. Its prediction
has a larger squared error than predicting zero change.

Parseval's identity checks the filtered volume norm. Inverse Fourier
samples reproduce the 8192 random-site values. The site score differs
slightly from the full-volume score because the sites sample the box.
The site tables reproduce [1778533](../peak_long_sites_1778533/) and
[1779460](../peak_long_sites_1779460/) byte for byte.

The shortest band spans only 2.29 to 2.67 cells per wavelength. Even
the [initial force comparison](../peak_flip_spectral_1776137/) shows
appreciable discretization errors above mode 32. This calculation
cannot establish convergence of the evolved density. The sign reversal
tests one realization and one gas prescription. These wavelengths
do not probe the RAR within a galaxy.
