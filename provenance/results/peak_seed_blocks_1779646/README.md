# Baryon density in the same zoom region at z = 99

Grammar 1779646 compared the input baryon density contrast in 30,114,000
cells marked in both L14 masks. The regional means are 0.00071645 for the
baryon-only seed and 0.032912 for the LCDM seed. After mean subtraction
the RMS values are 0.00003442 and 0.09022. The Pearson correlation is
−0.104. A common random seed does not produce identical gas structure.

Each row measures the change from child means to the parent mean. The
weights count marked fine cells. Blocks start at the patch origin, and
partial blocks include only marked cells. The squared RMS contributions
sum to the regional variance for each field to relative error below 1e−12.

| Parent side (proper pc) | RMS ratio Q/L | Cosine | Fraction of Q variance | Fraction of L variance |
|---:|---:|---:|---:|---:|
| 181 | 4.968e−6 | −0.00145 | 0.0000338 | 0.1996 |
| 362 | 9.996e−6 | −0.00338 | 0.000135 | 0.1961 |
| 725 | 2.147e−5 | −0.00658 | 0.000535 | 0.1689 |

At 725 pc this compares means of 362 pc children within each parent.
It is not a spherical acceleration measurement or a Fourier bin.
Job 1779645 labelled kpc as pc. The rerun converts the GRAFIC spacing
from comoving Mpc and checks it against the 100 Mpc/h box. Only the
length entries changed.

The disparity precedes the gravity solve. Use the exchanged gas inputs
to test the gravity response at fixed density and velocity. The original
pair combines the seed, matter content, expansion and force law. This
one selected region cannot establish the distribution across galaxies.
