# Off-source H I noise and mock line centroids in DDO 47

Grammar job 1804570 used [this analysis](../../tools/ddo47_centroid_noise.py) at revision 131fde17. Both cubes come from [LITTLE THINGS](https://things.cv.nrao.edu/littlethings/ddo47/HI/). The input checksums identify the uncorrected natural- and robust-weighted cleaned cubes and the corresponding integrated-intensity maps. Only spectral pixels in four preselected boxes entered the calculation. All four boxes had zero pixels with finite nonzero integrated emission in both maps. We did not extract any observed velocity from the galaxy.

Each box spans 128 by 128 pixels. The lower pixel coordinates on both axes are 96 or 800 (zero-based). A Gaussian line of dispersion 8 km/s has the same centroid at every position. We set the peak to five or ten times the local channel noise and add the line to each off-source spectrum. We recover its centroid from the first moment in a fixed window of 19 channels. The four windows have centres at channels 17, 41, 65 and 89. Within each window the adopted velocity increment is the nominal FITS increment at the reference pixel. No fitted masks, brightness gradient, velocity gradient or uncertain disc geometry enter.

We sample seven centroids along translated line segments on the sky. Positions are rounded to the nearest pixel. A step corresponds to 15 arcsec on the major axis or 15 cos(37.4 deg) arcsec on the minor axis at PA 310 deg. In each box and spectral window we compute a seven-by-seven sample covariance across valid placements, then take the median of the six adjacent correlations and the median of the seven standard deviations. Every placement had positive integrated flux at all seven points. The table gives the medians over the 16 box/window combinations at peak S/N 5.

| Weighting | Axis | Adjacent correlation | Range across boxes and windows | Centroid SD (km/s) |
|---|---|---:|---:|---:|
| Robust | Major | -0.003 | -0.106 to 0.078 | 1.847 |
| Robust | Minor | 0.031 | -0.057 to 0.103 | 1.852 |
| Natural | Major | 0.187 | 0.061 to 0.341 | 1.797 |
| Natural | Minor | 0.322 | 0.226 to 0.419 | 1.799 |

Natural weighting produces stronger correlations in the mock centroid errors at these angular separations. At peak S/N 10 the median standard deviations are 0.888 to 0.910 km/s. Placements overlap, and the two imaging weights use the same observations. The ranges describe variation across boxes and spectral windows. They are not confidence intervals. The seven points are local samples along a straight segment. They are not velocities averaged or fitted over seven galaxy rings.

The [joint halo forecast](../ddo47_dist_power_1804548/) assumed a covariance for projected ring speeds. Replacing it directly with these local covariances would omit azimuthal averaging and beam mixing of the galaxy signal. A ring-level calibration requires an injected rotating disc, the intensity map, and the velocity estimator used for the forecast. The present run leaves the joint power bounds unchanged.

[Per-window statistics](summary.csv) and [covariances in squared km/s](cov_kms2.npz). Each array key gives the weighting, first y and x pixels, zero-based channel centre, peak S/N and projected axis.
