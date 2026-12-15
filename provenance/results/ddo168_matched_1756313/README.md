# DDO 168 velocity moments on common pixels and beams

Grammar 1756313 at 95b8679 replays the 128 [native contrasts](../ddo168_moments_1756264/README.md) within 1e-12 dex. The intersection variant retains only pixels valid in both reductions. Matched maps convolve intensity, intensity times velocity and intensity times squared velocity plus variance with the Gaussian kernel needed for a common circular restoring beam. The velocity origin is 190 km/s. The calculation checks the beam covariance and conservation of all three sums. Only shared pixels enter the final fits. Pre_mask applies the common mask also before convolution. Within excludes the extra variance of the velocity centroids inside the smoothing kernel. It retains existing beam smearing.

At 63 degrees the natural minus robust corrected bend spans 0.02635–0.03114 dex at native resolution, 0.02299–0.02514 dex with common pixels alone, 0.02251–0.02395 dex at 13.5 arcsec and 0.02001–0.02095 dex at 18 arcsec. Even masking before convolution leaves 0.01751–0.01852 dex at 18 arcsec. The beam and support choices explain only part of the reduction dependence. Both matched estimates remain above both static model bends in every inclination tested. The models stay fixed at the original 512³ predictions for each weighting.

Convolving masked moments cannot recover emission excluded in the original spectral masking. Natural and robust products also differ in sensitivity to spatial scales. These are sensitivity ranges, with no statistical independence or significance assigned.

[Ranges](products/summary.csv) · [Matched cases](products/cases.csv) · [Ring profiles](products/profiles.csv)
