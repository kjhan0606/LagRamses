# Recovery of D from simulated line profiles

Test the analysis on the shared initial gas distribution before
examining projected velocities from the [three runs](iv_live_design.md).
Multiply azimuthal speed by 1.1 beyond the unused middle ring at
210 arcsec. The input shift in D is 2 log₁₀(1.1). Only the y component
of the in-plane velocity enters the line of sight. The injection
changes that component outside the threshold. No observed velocities
enter this test.

Use known inclinations of 40, 60 and 75 degrees and a fixed line
of nodes parallel to x. Project full columns of gas as optically
thin emitters with constant emissivity per unit mass. This is an
idealised proxy for H I. The adiabatic calculation does not follow
a neutral fraction. Use a Gaussian line profile with dispersion
8.12 km/s and 2 km/s channels. Verify mass and centroid conservation.
Apply circular Gaussian beams of 0.5 and 1 kpc FWHM along with a
control without additional blurring. Use the same 156.25 pc pixels.
Convolve summed flux and summed velocity times flux separately before
forming the mean velocity. This is equivalent to smoothing each
channel when no mask or noise is present.

At each radius fit the constant, projected cosine and projected sine
terms by flux weighted least squares in an annulus two pixels wide.
The fit receives the cube and inclination alone. Compare the recovered
rotation with the simulation after fitting. Compute D with the true
baryonic gravity for each branch to isolate velocity recovery. Report
the full grid of viewing choices. They are correlated views of one
galaxy. Neither the analytic trial nor the live calculation constitutes
a blind survey or a measurement of observational errors.
