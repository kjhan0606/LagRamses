# Projected H I thickness as a tracer of vertical gravity

We selected all galaxies with projected H I axis ratio below 0.20, one S4G centre within 120 arcsec, and more than 120 arcsec separation from the other survey positions in our [previous map screen](results/halogas_1762090/screen.csv). Three of 24 HALOGAS targets satisfy these criteria. A position cross-match alone cannot establish independence. We measured the previously archived [HALOGAS DR1 v2](https://doi.org/10.5281/zenodo.3715549) high-resolution column-density images. We did not open spectral cubes, velocity maps, rotation curves or force estimates. This study uses projected morphology for development. The measured widths must be disclosed in any subsequent test. The published NGC 4244 and NGC 4565 warp interpretations were also known at the time of the forward comparison.

At projected offsets of ±0.35, ±0.55 and ±0.75 times the earlier elliptical 95% flux radius, we measured the flux-weighted minor-axis interquartile width in strips one projected major-axis beam wide. The strips use the S4G centre, a single global H I position angle, and the largest component of positive connected emission. For comparison with the restoring beam, the last column expresses each width as the FWHM of a Gaussian with the same interquartile width, divided by the measured directional beam FWHM. We assume no Gaussian shape for the gas.

| Galaxy | Minor-direction beam (arcsec) | Projected interquartile width (arcsec) | Equivalent width in beams |
|---|---:|---:|---:|
| NGC 4244 | 18.05 | 39.7–51.6 | 3.84–4.99 |
| NGC 4565 | 23.82 | 23.8–35.9 | 1.75–2.63 |
| UGC 2082 | 22.95 | 22.6–27.6 | 1.72–2.10 |

[All 18 strip measurements](results/hg_vertical_1801298/widths.csv). The offsets select projected lines of sight. Gas over a range of galactocentric radii contributes to each strip. The widths include the beam, in-plane projection, displacement of the midplane, and any intrinsic thickness. Thresholded emission can omit faint wings.

## Does the best-resolved image require a thick gas layer?

For NGC 4244 we compared coplanar rings and rings with an outer change in inclination. Both were tested with a razor-thin layer and with a constant Gaussian vertical dispersion in position (8, 16 or 24 arcsec). We fixed the line of nodes, integrated each annulus over radius and azimuth, and convolved its emission with the elliptical restoring beam. Each fit chose nonnegative ring fluxes and geometry using just one side of the galaxy. We then predicted the opposite side with exactly those parameters. The fractional error is the Euclidean norm of the opposite-side residual divided by the norm of that side's intensity. The fit targets the masked image, sets pixels outside the connected positive emission to zero, and assigns each sampled pixel equal weight. This score has no likelihood or significance interpretation.

| Training side | Flat thin | Warped thin | Flat thick | Warped thick |
|---|---:|---:|---:|---:|
| Negative major-axis offsets | 0.278 | **0.234** | 0.249 | 0.239 |
| Positive major-axis offsets | 0.274 | 0.265 | 0.250 | **0.238** |

The table uses 6 arcsec pixels and 24 rings. The same family wins in each direction with 8 arcsec pixels and 18 rings. Both warped fits choose inner inclination 86° and outer inclination 78° in this grid. The fitted thick models select 16 arcsec on both sides. The best thin and thick warped models reverse their ranking when the training side changes. This constrains what we can infer from these maps. It does not give an uncertainty on the intrinsic scale height. The models omit radial flaring, a changing line of nodes, azimuthal density structure and a diffuse second component. Independent published cube modelling also identifies a line-of-sight warp in this target. [Zschaechner et al.](https://doi.org/10.1088/0004-637X/740/1/35)

We keep NGC 4244 as a projection control for Paper III. A vertical force comparison still needs an independently constrained warp and tracer pressure. In an edge-on disc the vertical velocity variance enters the projected line-of-sight variance with coefficient cos²(i) for a velocity ellipsoid aligned with the disc. An isotropic dispersion assumption directly affects the inferred restoring force. The integrated image supplies no measurement of this variance. [Discussion of velocity dispersion in edge-on galaxies](https://academic.oup.com/mnras/article/494/3/4558/5822778)

Grammar 1801298 measured the widths. The original forward job 1801307 overflowed during float32 norm evaluation and its zero scores are invalid. The corrected run 1801314 used double precision, normalized the image before fitting, and checked the predicted intensities and residuals. [Corrected opposite-side scores](results/hg_warp_1801314/best.csv) · [Full model grid](results/hg_warp_1801314/fits.csv)
