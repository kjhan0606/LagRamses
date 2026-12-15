# NGC 1744 gas morphology and harmonic sensitivity

Grammar 1757722 at f8665bb2 runs [18 tracer histories](../../tools/ngc1744_pattern.py) from the same harmonic_zero_A source. The [earlier gas test](../ngc1744_annulus_1757684/README.md) supplies a regression check for all six rings, both laws and ten epochs with measured H I weights. Agreement is required to 1e-10 km/s. The [gravity configurations](../ngc1744_centre_grids_1751504/README.md) are 256³ over 64 kpc (base), 512³ over 64 kpc (fine), and 512³ over 128 kpc (wide). The code checks common source hashes, vertical heights and halo parameters.

## Experiment

The gas mesh stays at 2 arcsec by 128 azimuths. Pattern speeds of 0, 10 and 20 km/s/kpc span three illustrative choices. They change the rotating-frame transport and wave-speed bound. View each history at a common pattern orientation. Each pair uses a prescribed monopole with m=2 and 4 forcing, 8 km/s dispersion, damping and the same density initialization as before. The potential stays fixed in the pattern frame. The new calculation changes the weighting in the observable without feeding density changes back to gravity.

* Fixed uses the fine measured H I map and differential smoothing to r10_t00. Live uses the tracer surface density times polar cell area and the full r10_t00 Gaussian. Divide the smoothed momentum by smoothed density. Fit C1, C3 and S3 at 64 angles on each of six rings. As before a smooth multiplicative trend fitted in C1 applies to all three control coefficients.
* To check the density, integrate the full-beam tracer image in six annuli of width 16 arcsec using four midpoint radii per bin and the polar area factor. Compare twice the mass-weighted mean of exp(2iθ) with that of the nonnegative r10_t00 H I pixels in the same annuli. Use the RMS complex difference over rings, retaining orientation. Relative error divides by the initial axisymmetric tracer's error after beam convolution. Values below one indicate improvement over this initial condition.
* The density comparison tests one angular harmonic only. The gas source already enters the force calculation. The synthetic image has no observational mask or noise realization. This check has no calibrated likelihood and cannot select a preferred gravity law. Galaxy velocities remain withheld.

## Results

The original fixed-weight coefficients reproduced within tolerance. Of 81 nonzero-age grid, pattern and age combinations, 69 improve the density quadrupole in both laws. These are correlated sensitivity tests on one source. At 60 Myr every combination improves both. At 90 Myr and zero pattern speed both models are worse than at initialization. At 90 Myr and speed 20 the QUMOND error exceeds its initial value for all three gravity grids.

| Pattern speed | Age (Myr) | Live third RMS across grids (km/s) | Fine QUMOND relative density error | Fine NFW relative density error |
|---:|---:|---:|---:|---:|
| 0 | 60 | 0.933–0.960 | 0.944 | 0.923 |
| 10 | 60 | 1.125–1.148 | 0.586 | 0.823 |
| 20 | 60 | 0.968–0.988 | 0.693 | 0.873 |
| 0 | 90 | 1.002–1.038 | 1.497 | 1.017 |
| 10 | 90 | 1.411–1.445 | 0.986 | 0.720 |
| 20 | 90 | 1.235–1.255 | 1.102 | 0.889 |

At speed 10 and 60 Myr the fine-grid third gap changes from 1.140 with measured weights to 1.148 km/s with synthetic weights. The ordering of density errors reverses between 60 and 90 Myr at that speed. Comparing only at a common elapsed time could therefore misrepresent the separation if each family is allowed a different history. A stronger test must condition on morphology while allowing the histories to differ. No detection significance follows from the RMS distances.

[Summary by history](products/summary.csv) · [Individual rings](products/rings.csv) · [Conservation checks](products/checks.csv)
