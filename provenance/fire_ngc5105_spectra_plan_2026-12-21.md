# Can a spectrum distinguish the illustrative NGC 5105 rotation curves?

The [existing model comparison](fire_ngc5105_2026-12-21.md) found
7.84–20.46 km/s in the outer residual after matching the inner speed,
depending on the disc and halo. We selected this example after modelling
the images. It did not pass the equal-acceleration test and is listed
as prior_imaging_subset in the [independent sample](results/wallaby_dr2h_paper2_frame/README.md).
Do not use it as a new confirmation. Read no observed velocities, line
widths, channel maps, channel counts or target spectra. Keep both
earlier selection decisions unchanged.

1. Construct synthetic spectra using the measured integrated H I intensity
   as sky brightness and the catalogue rms per channel. Use the same
   elliptical beam, eleven ray pairs, H I orientation and eight apertures
   from 40 to 68 arcsec. Keep opposite sides separate, average rays on
   each side with weights proportional to the magnitude of the projected
   rotation factor. Reproduce the earlier first moments. Use a channel
   interval of 18.5185185 kHz and a three-point Hanning response, then
   sum consecutive groups of three channels. Use fixed systemic velocity
   and Gaussian intrinsic dispersion of 7, 10 or 13 km/s. Model noise as
   separable with Gaussian beam autocorrelation and Hanning channel
   correlations. This is a sensitivity study conditional on the brightness
   template and the catalogue noise. It omits selection and sky errors.
2. Compare QUMOND and each of two fixed FIRE-2 dark profiles separately
   on all 18 discs with the 512³ force grid and no velocity rescaling.
   Verify the NGC 5105 field reconstruction and reproduce both donors.
   A direct comparison with fixed nuisance parameters gives an optimistic
   limit on separation in these spectra. Also find alternatives at the
   same distance allowing M/L, gas conversion and dispersion to vary.
3. Examine three orientation assumptions. First use the published
   image fit in the analysis archive. Then allow one constant change
   in axis ratio of −0.05, 0, +0.05. Finally allow separate shifts at
   40 and 68 arcsec, linear between the rings and constant outside.
   Keep the measured sky brightness and the intrinsic force profiles
   fixed in this projection test. Do not infer a physical warp or
   change the underlying gravity maps. Use all combinations and report
   the extent to which a different orientation can absorb the signal.
4. Estimate power at a nominal one-sided false positive probability
   of 0.05 against each fixed donor and their equal mixture. Use
   equal weights on the discrete disc, geometry and line-width grid.
   Calibrate and evaluate the likelihood ratio on separate noise draws,
   at least 4096 for each model. Report the result for each assumed
   grid and evaluate the fixed-orientation classifier on varying
   orientations. These weights define synthetic experiments, not
   astrophysical priors. Withhold the observed kinematics regardless
   of the forecast.
