# Pressure support sensitivity before using the dwarf velocities

Grammar job 1764029 reads the validated natural- and robust-weighted
VLA-ANGST moment-zero maps for DDO 99 and DDO 190. It uses the same
centre and disc geometry as the nominal fine field calculation. The
calculation takes the logarithmic surface density slope between
8 arcsec annuli centred at either 8 or 16 arcsec on each side of the
three nominal radii. It separately averages valid pixels and treats
blank pixels as zero. The minimum valid fraction in the annuli used
is 0.95 across both galaxies. Natural and robust weighting differ in
beam and mask, and the comparison does not isolate beam convolution.

The thin-disc constant-dispersion estimate adds
`sigma^2 dln(Sigma_HI)/dln(R)` to the predicted gravitational
circular speed squared. We evaluate two illustrative dispersions of
8 and 12 km/s. The calculation does not measure gas dispersion.
Comparisons use the nominal halo at each of two stellar mass-to-light
ratios. The magnitude of the correction relative to the nominal
gravitational squared-speed difference ranges from 0.58 to 0.94
in DDO 99 at 104 arcsec with dispersion 8 km/s. In DDO 190 at
104 arcsec the range is 0.92 to 1.26. With dispersion 12 km/s the
corresponding ranges are 1.31 to 2.12 and 2.07 to 2.84.

Applying a common pressure correction to both predictions leaves
their squared-speed difference unchanged. The common correction
changes the speed contrast by at most 0.46 km/s in DDO 99 and 1.01 km/s
in DDO 190 across the sampled radii, map weightings, and dispersions.
The larger ratio of the correction to the squared-speed difference
shows the sensitivity of any observed-versus-predicted comparison to
the pressure model. The annular calculation does not constrain
azimuthally varying pressure, gas flows, the dispersion gradient, or
the beam convolution of a predicted velocity field.

The calculation read no observed velocities and wrote no snapshots.
Astropy ignored the FITS BLANK keyword on the floating-point images.
The recorded annular fractions use actual finite pixels.
