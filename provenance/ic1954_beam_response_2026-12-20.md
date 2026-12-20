# IC 1954 angular response with H I intensity weighting

This imaging experiment asks how the restoring beam and the distribution
of H I change a model difference before comparison with any measured
velocity. The [earlier experiment](results/ic1954_blind_1777113/README.md)
applied a covariance model to a force contrast. Here the response
operator acts on the velocity field itself. The two results have
different units and different interpretations. The five radii and
angular response are exploratory. They do not change the original
three-ring test or its weights.

## Inputs and comparison

The inputs comprise S4G light, MHONGOOSE H I integrated intensity,
a source mask, primary beam and PHANGS CO integrated intensity.
The catalogue and infrared centres differ by 1.70 arcsec. The H I
and infrared geometries differ in position angle by 18.53 degrees.
We use all four combinations and the baseline CO conversion. The
mass calculation uses signed flux with the original redistribution
of negative annuli. Only positive H I intensities in the source mask
enter the weighting of the projected velocities.

We sample the Newtonian and QUMOND accelerations from the same
three-dimensional mass distribution. The box spans 64 kpc with
256 or 512 cells per side. We subtract the acceleration at the
origin for each model and remove the azimuthal mean of each polar
force component. This deliberately excludes the radial monopole.
Adding a centred spherical halo changes no angular force coefficient
in this calculation. We impose a common flat circular speed of
120 km/s so the two transfer operators also have the same angular
frequency and shear. This speed comes from the earlier sensitivity
experiment. We use both rotation senses. None of these steps fits
the circular speed or selects a physical halo from a cosmological
population.

The [response calculation](tools/disc_linear_response.py) integrates
the linear pressureless equations for 10 and 25 Myr, starting from
zero perturbations. The angular forcing is fixed in the inertial
coordinates of the disc and turned on at the start. We project
u sin(φ) + v cos(φ) with the factor sin(i) from the corresponding
photometric inclination. Reported velocities are on the sky.

## What the beam and fits measure

At 40, 56, 72, 88 and 104 arcsec we use nine angles from −22.5 to
+22.5 degrees relative to the major axis and their opposites.
At each of the 90 positions we evaluate both a point sample and

    V_b = Σ B_j I_j V_j / Σ B_j I_j .

B is an elliptical Gaussian in sky coordinates with FWHM
8.049 × 7.090 arcsec at position angle 84.13 degrees. We truncate
it at five standard deviations. The H I image already has finite
resolution. Using it as a weight approximates the unknown intrinsic
intensity and does not deconvolve the data. A normalized constant
map remains constant. We subtract the opposing measurements and
divide by two, leaving 45 equally weighted differences. This
operation removes a constant velocity.

We fit both first-harmonic coefficients at the five radial knots
with linear interpolation and constant extrapolation. A second fit
adds the third harmonic to allow a projected bisymmetric flow.
The fit functions pass through the same beam, weighting and
opposing-ray subtraction as the signal. We compare residuals from
the two designs separately. The rms over the 45 entries is a
model difference. Beam overlap and the shared mass map preclude
treating those entries as independent measurements.
