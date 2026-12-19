# Matched gas fields in Group 434 at z = 65.5823

**Use only for numerical diagnostics.** [The later check](../g434_verified_epoch_1791873/)
found 78 reports of negative internal energy before cooling in LCDM
1767882. The log cannot establish how this affected the mask.

Grammar 1767891 compared LCDM 1767882 with QUMOND 1765639. Their
scale factors are 0.015019007540725313 and 0.015019007540725183.
The region comprises the same 15,116 initial parent cells in both runs.
The region was selected using LCDM. The QUMOND arm uses baryon-only
GR transfers with a phenomenological background. Matter content,
transfer functions, expansion and numerical sampling differ.

| Quantity | LCDM | QUMOND |
|---|---:|---:|
| Gas mass in mask (10¹¹ solar masses) | 2.86755 | 2.83263 |
| Mass-weighted RMS peculiar speed after bulk subtraction (km/s) | 12.2035 | 2.3544 |
| Gas mass with fewer than four cells per Newtonian gas Jeans length | 7.802% | 12.486% |
| Gas mass above or at one H atom per cubic cm (solar masses) | 0 | 0 |

The Jeans diagnostic cannot establish the instability threshold in
QUMOND. Across the full 25 Mpc/h volume, the gas density contrast power
ratio QUMOND/LCDM in the first shell (1 ≤ |j| < 2) increased from
0.00023768 at z = 99 to 0.00047367 at [z = 85.87](../g434_fullphysics_pair_1767729/README.md)
and 0.00530148 at z = 65.58. Only 26 signed Fourier modes enter the shell.
The initial spectra differ strongly. Growth factors alone are misleading
where the initial baryon-only amplitude is very small.

Grammar [1774318](../g434_path_compare_1774318/fields.json) verified the
mass, mean gas velocity and specific internal energy against the leaf sums.
Within the mask, the correlations between models after regional mean
subtraction are −0.2010 for gas density contrast, −0.5180 for peculiar
velocity and −0.2171 for specific thermal energy. These use equal-volume
cells. The first two correlations were [already negative](../g434_path_compare_1774308/README.md)
in the initial conditions. The RMS speeds above do not measure rotation.

Run sha256sum -c artifacts.sha256 in each analysis archive. Input
manifests refer to the corresponding Grammar analysis directories.
