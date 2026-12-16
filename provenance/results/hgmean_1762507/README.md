# Training on mean acceleration before measuring leakage

Grammar 1762507 at 40f38140 uses the [pixel fields and averaging operator](../hgleak_1762479/README.md) with the same QUMOND model. This research made use of data from WSRT HALOGAS-DR1. No observed velocity data enter.

The [fit](../../tools/hgmean.py) estimates M/L in [0.5,0.7] and a nonnegative halo amplitude at 88 arcsec by unweighted least squares on the mean of 22 sampled positions at each training radius (40, 72, 104 and 136 arcsec). This is a mean over selected directions near the major axis. For each family select the scale from 44, 88, 176 and 352 arcsec using only that training loss. In addition to NFW use a pseudo-isothermal sphere with radial force proportional to (x − arctan x)/x² for x=R/rs. The calculation checks the earlier NFW leakage vectors and requires the training mean error to improve or tie at fixed scale.

The [summary](summary.csv) retains one scale per family, height and mesh. [Cases](cases.csv) retains all scales. Held measures the RMS of mean errors at 56, 88 and 120 arcsec. Other columns refer to the 88 arcsec odd bend, with projected giving full RMS after removing first and third harmonics. Accelerations use units of 10⁻¹⁰ m/s². Comparing halo families at their best training scale is a sensitivity test, without an independent cosmological prior.

The initial submission 1762504 stopped at a missing table-reader import. The corrected job ran all 48 cases. Across all three meshes the selected NFW scale is 88 arcsec and the core scale is 44 arcsec. The latter lies on the lower boundary, so this sparse scale grid cannot establish the optimal profile.

On the fine grids the leakage ratio falls to 5.1–5.2 percent for NFW and 8.8–11.9 percent for the core. No direction changes sign. The earlier large leakage ratios were conditional on fitting the odd structure at the expense of mean acceleration. At equal target and comparator heights, NFW has smaller held mean errors while the core has smaller full odd-bend residuals. This motivates constraining both simultaneously across a continuous range of halo scales. The target is synthetic, so this comparison cannot establish which model describes the galaxy.

Verify with `sha256sum -c artifacts.sha256`.
