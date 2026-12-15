# High odd forcing in NGC 1744 tracer discs

Grammar 1760554 at 895824b9 used the [fine gravity solutions](../ngc1744_centre_grids_1751504/README.md) for A and C, the two sky-preserving maps at the same stellar mass. In each case the spherical halo gained the [fitted dipole and octupole](../g480_asym_1760528/README.md) at 0.25 kpc knot spacing with radial decline enforced. The [driver](../../tools/g480_gas.py) integrates both the radial and azimuthal force of that density. The identity P3(cos θ) = (3 cos θ + 5 cos 3θ)/8 fixes the two azimuthal contributions. Before gas evolution the added radial force must reproduce both fitted sector bends.

The external fields use the raw mid-plane acceleration and a fixed origin. Combine the resolved Newtonian baryonic field with the asymmetric halo and compare against the solved baryon-only QUMOND field. Both use their own rotational equilibrium with the same pressure prescription and initial radial H I profile. All nonspherical terms rotate together at 0, 10 or 20 km s⁻¹ kpc⁻¹. At each saved time the pattern is projected at the same orientation. Retain orders 1 through 11 in the full run. The low run removes 5, 7, 9 and 11 while retaining 1, 3 and all even orders through 10. The two laws, two source maps, two forcing choices, three pattern speeds and two gas grids give 48 histories. These share one galaxy.

The [isothermal solver](../../tools/rar_annulus.py) uses 8 km/s sound speed, closed radial boundaries at the edges of the 64–256 arcsec grid, a five Myr forcing ramp and zero explicit damping. Compare radial spacing 2 arcsec and 128 azimuths with 1 arcsec and 256 azimuths. The minimum step counts per 10 Myr also double. Tracer self-gravity does not update the imposed field. These are short response tests with no star formation or cosmological evolution.

## Velocity observable

Project radial and tangential velocities at inclination 62°. The raw map samples at the target coordinates. The smoothed map convolves density times projected velocity and density separately, using the elliptical r10_t00 beam and polar area, then divides. At each ring add opposing line-of-sight velocities, then subtract the log-radius interpolation of the two flanking rings at 152 and 168 arcsec. The sum retains even velocity orders since projection shifts the azimuthal order by one. The high component removes orders 0, 2 and 4. The increment is the full QUMOND minus halo contrast less the low QUMOND minus halo contrast, evaluated before taking any RMS. It includes nonlinear response and density weighting.

[Grammar 1760572](g480_transfer_1760572/summary.txt) at 2ba4ef67 checks the Fourier removal by least squares on the 32 unique directions and verifies both differencing identities. [Transfer results](g480_transfer_1760572/transfer.csv) use joint RMS over two bends and all unique directions. The grid shift is the norm of the difference between the two gridded responses divided by the finer norm. It measures the combined spatial and time-step sensitivity.

## Results

The [increment](g480_gas_1760554/summary.txt) in orders six and higher survives smoothing. Each column reports a separate median across the two reconstructions and three pattern speeds. The retention and grid shifts are medians of paired ratios. Raw and beam values use the finer gas mesh. Units are km/s for RMS of the opposing velocity sum contrasts.

| Myr | Raw | Beam | Retained | Grid shift | Cosine between grids |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.390 | 0.109 | 28.4% | 3.3% | 0.9998 |
| 20 | 0.862 | 0.224 | 26.5% | 7.6% | 0.9991 |
| 30 | 1.205 | 0.288 | 24.5% | 11.9% | 0.9969 |
| 40 | 1.376 | 0.311 | 23.1% | 15.6% | 0.9926 |
| 50 | 1.399 | 0.333 | 23.8% | 16.1% | 0.9892 |
| 60 | 1.339 | 0.374 | 28.0% | 16.9% | 0.9891 |

At 60 Myr the increment after beam convolution spans 0.272–0.566 km/s. The full high-order contrast has median RMS 0.610 km/s and the low run already gives 0.252 km/s. The latter shows that high velocity orders can arise without the four high odd force terms. Their RMS values do not add linearly. [The stored arrays](g480_gas_1760554/responses.csv) keep each signed response on the first 32 directions of the two bends.

The maximum [mass and torque-corrected angular momentum errors](g480_gas_1760554/checks.csv) were below 4 × 10⁻¹⁸ in the solver's normalization. The minimum local density fraction over saved states reached 0.000272. Positivity and conservation alone cannot establish a faithful gas map. Two grids show increasing amplitude sensitivity with elapsed time. The experiment uses one imposed frame, radial boundary treatment and forcing history. There is no observed velocity, emission significance selection or correlated noise test here. The six cases are related choices and their medians do not provide a detection probability. The original acceleration matching screen remains failed.

Check each archived directory with sha256sum -c artifacts.sha256. Parent manifest paths are relative to the original execution directories or the pinned data products.
