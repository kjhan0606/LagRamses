# Predicting DDO 154 spatial noise from the other spectral sideband

Grammar 1762603 at 80df4198. The [script](../../tools/ddside.py) verifies the [LITTLE THINGS AW605 files](../ddo154_aw605_cubes/README.md) and uses only the central 512 × 512 pixels in channels 90–115 km/s on either side of 375 km/s. Treat these wings as nominal noise samples. Residual emission, continuum subtraction and spatial nonstationarity could affect them. Natural and robust images come from the same observations.

After removing each channel mean, average the spatial autocovariance over channels and overlapping pixel pairs at each offset, without periodic wrap. Divide by the pooled zero-lag value. Use the local celestial matrix and restoring beam axes to express lag as a fraction of the directional full width at half maximum. Compare three predictions for each side separately.

* Use the opposite wing at the same offset.
* Smooth white noise with the Gaussian restoring beam, giving correlation 2^(−2u²) at scaled lag u.
* Assume independent pixels.

For the contrast between a central pixel and the average of two pixels at opposite offsets, normalized variance is 1.5 − 2ρ(u) + 0.5ρ(2u) under stationarity. This is the spatial filter used for a local bend, applied here to individual channel intensities. [Offsets](lags.csv) cover both pixel axes and both diagonals. The [summary](summary.csv) reports unweighted root mean square discrepancies over offsets from 0.5 to 2 beam widths. Offsets share pixels and are correlated. Neither wing is an independent survey.

The opposite-wing discrepancy in normalized contrast variance is 0.01070 for natural weighting (46 offsets) and 0.00643 for robust weighting (24 offsets). The Gaussian predictions miss by 0.275–0.279 and 0.321–0.324 respectively. Even the independent approximation performs better than the Gaussian on the robust images. Reversing the wings gives the same empirical discrepancy by construction.

Use in-field noise samples for spatial correlation calibration. These channel statistics alone do not establish the covariance of fitted velocities. That requires propagation through the spectral estimator and the actual sky mask, including correlations between channels. Do not transfer these values to WSRT HALOGAS or infer a gravity preference.

Verify with `sha256sum -c artifacts.sha256`.
