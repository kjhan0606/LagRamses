# Projected rotation estimator on DDO 168

Grammar 1756468 at 458b3e33 combines the [radial force templates](../ddo168_dense_1756447/README.md) and [component selection](../ddo168_jointlines_1756429/README.md). All 384 cases use 2166 shared positions, a fixed geometry per inclination and both pressure-support choices. We verify the 512³ intrinsic contrasts and measured bends against prior tables. A constant 40 km/s rotating disc with a 190 km/s systemic velocity recovers 40 km/s in every annulus.

We subtract the inferred radial pressure contribution from the model circular speed squared, interpolate the result at measured positions, and project the positive root with sin(i) cos(azimuth). The sampled estimate fits the projected field using the observed third-order harmonic estimator and restores pressure at the three nominal radii. Mixed also averages projected speeds with a circular 13.5 arcsec Gaussian truncated at four standard deviations, weighted by the selected line area. Sampling is sampled minus intrinsic and beam is mixed minus sampled. Residual is the observed pressure-corrected bend minus mixed, in dex.

Positions with nonpositive streaming speed squared or outside the template range never enter the measured annuli. They are dropped from the neighbouring beam sums. Missing records the largest omitted fraction of sampled beam flux on a ring. It stays below 0.00095 in every case. This does not bound unmeasured emission outside the observed mask.

At 63 degrees the absolute sampling change stays below 0.00329 dex and the additional beam effect below 0.00486 dex. The remaining excess is 0.07655–0.09157 dex for QUMOND and 0.07668–0.09414 dex for baryons with a prescribed NFW halo. These are correlated sensitivity ranges. Geometry changes the inferred excess substantially.

The observed intensities and dispersions already contain instrumental smoothing. This conditional projection tests centroid mixing and radial sampling using those inputs. It is not a full synthetic cube with line-profile refitting. No independent inclination, turbulence, warp, streaming field, evolving halo or feedback model has been inferred.

[Summary](products/summary.csv) · [Cases](products/cases.csv)
