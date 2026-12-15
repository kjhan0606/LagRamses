# Conditional velocity precision on NGC 1744 H I pixels

[Grammar 1760582](g480_native_1760582/summary.txt) replays the [48 gas histories](../g480_gas_1760554/README.md) at cd2506b0. Both original CSV files must match byte for byte. The [additional observer](../../tools/g480_native.py) projects each individual model velocity centroid through the elliptical r10_t00 beam at the nearest detected H I pixel on the sky. Each of the 384 nominal samples has positive integrated intensity within half the diagonal of a 5 arcsec pixel. This geometric screen does not measure a velocity uncertainty. The [model array](g480_native_1760582/models.npz) contains synthetic velocities and intensity weights. Its axes are A/C, gas spacing 2/1 arcsec, pattern speed 0/10/20, QUMOND/halo, low/full forcing, time 10–60 Myr in steps of 10, projected velocity/intensity, six radii and 64 angles. The other arrays describe positions, selected pixel indices, signed H I mass, sky distances, validity and beam geometry. No spectra or observed velocities enter.

## Noise and score

Retain a direction only if both sides of all three rings pass. Contrast the two opposing velocity sums at each bend as in the original gas experiment. Treat repeat visits to the same pixel as one measurement. For the brightness stress test also require at least half the median of the positive samples at each ring. This is a sensitivity choice without a signal-to-noise calibration.

The [classification calculation](../../tools/g480_detect.py) uses a Gaussian velocity error of common marginal standard deviation σ per pixel. Set 90% of the variance to a Gaussian beam autocorrelation and 10% to independent noise, then repeat with fully independent errors. For beam covariance B and separation d in disc coordinates the first component has correlation exp(−dᵀ B⁻¹ d / 4). These fractions are assumptions. Propagate the full covariance through the two signed radial combinations and both sides.


Project out constant, second and fourth angular components separately at each bend. The leakage test also removes the effects of arbitrary first and third velocity harmonics on each of the six nominal rings evaluated at the true pixel angles. This tests angular misregistration. Gradients due to radial offsets and arbitrary noncircular flows remain possible. Whiten the remaining vectors at σ = 1 km/s.

Compute the nearest points between the convex hulls of the two collections of model templates. Mixture separation gives an upper bound on the optimal linear projection gap. The worst pair along the recovered direction gives a lower bound. Check the two bounds agree to 0.0002 km/s. For a common unit-norm score and a threshold halfway between the extreme projections, the one-sided error probability is at most 0.05 for each included template when σ is at most the lower gap divided by twice the 95th standard normal percentile. Zero lower gap provides no positive guarantee.

In [limits.csv](g480_detect_1760592/limits.csv), age 0 pools the six response times independently across laws. Each law also allows either light reconstruction and all three pattern speeds. The fine score uses only 1 arcsec grids. The frozen score uses its unchanged threshold on both resolutions. The combined score refits against both resolutions. These are deterministic model families without independent observational validation. The low and full families are analyzed separately.

## Results

Grammar 1760592 used revision 537f7396. All 32 antipodal directions survive at both 152 and 168 arcsec under both cuts. The second cut leaves the identical support, so it supplies no independent test. The replayed [checks and responses](../g480_gas_1760554/g480_gas_1760554/) have the original hashes and are stored only once.

Maximum marginal velocity error in km/s for the combined score, pooling all ages

| Noise assumption | Angular treatment | Full | Remove forcing m = 5, 7, 9, 11 from both laws |
|---|---|---:|---:|
| 90% beam variance | nominal | 0.2373 | 0.2293 |
| 90% beam variance | leakage projected out | 0.1425 | 0.1293 |
| independent | nominal | 0.1327 | 0.1243 |
| independent | leakage projected out | 0.0891 | 0.0793 |

With 90% beam variance and full forcing, the nominal limits at fixed ages of 10 through 60 Myr are 0.311, 0.440, 0.501, 0.570, 0.653 and 0.763 km/s. Removing leakage gives 0.322 and 0.518 at 30 and 60 Myr. Selecting an age from the target velocities would invalidate the fixed-age interpretation. The extra odd forcing relaxes the pooled precision requirement only slightly. The angular projection does not model uncertainty in the galaxy centre.

These limits describe synthetic classification under stipulated noise, gas dynamics, frame, density weights and an imposed asymmetric halo. The template set omits the empirical RAR alternative and the cosmological distribution of halo shapes. Neither triplet met the original 0.05 dex baryonic acceleration criterion. Keep NGC 1744 as a pilot and the observed kinematics sealed.

## Astra direction review, 2026-12-16

Astra reviewed the reported results. This was an advisory assessment, without an independent rerun. Stop gravity discrimination on the current trio. IC 5152 did not separate through 120 Myr. M83 and NGC 1744 failed the acceleration match. The [asymmetric halo experiment](../g480_asym_1760528/README.md) reproduced both static mean bends. The present contribution is a quantitative limit on this local RAR test.

Prioritize independent targets with matched baryonic acceleration, beam and astrometry. Estimate the measurement covariance independently. Before unblinding, test independent mock galaxies including nonspherical haloes, demonstrate predictive gain from the bends, and require at most 5% wrong decisions in each direction and at least 80% uniquely correct classifications. These proposed targets have not been validated by the template calculation above.

Investigate the 12–13% fine-scale force differences between Group 480 resolutions. Check late-time force and quadrupole convergence before using the halo to represent a disc environment. A discovery claim requires prospective, distinctive predictions that survive realistic halo and gas dynamics in independent galaxies.
