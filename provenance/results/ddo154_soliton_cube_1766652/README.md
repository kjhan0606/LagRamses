# DDO 154 soliton signal in forward-modelled H I spectra

Grammar jobs 1766651 and 1766652 finished in 37 and 63 seconds, with
exit 0 and matching checksums. They read the paired LITTLE THINGS AW605
cubes, projected the nominal DDO 154 force models into channel space
and saved only aperture summaries and normalized spectra. The shared
H I emissivity, dispersion and pressure term come from the Iorio et al.
radial table. The geometry uses their mean inclination and position
angle, adopted centre and systemic velocity. The velocity sense was
registered using the cube's 50–80 arcsec major-axis strips, outside
the six aperture centres. Inside 15 arcsec the adopted baryonic and
QUMOND speeds rise linearly from zero to the first force sample.
The analytic spherical dark components are evaluated separately.
The line of sight integrates an exponential emissivity at constant
rotation with height. The channel flux integrates a Gaussian over the
actual WCS boundaries, and each channel is convolved with the restoring
beam. The natural cube was smoothed to 15 arcsec with the matching
Gaussian and Jy/beam area conversion. The robust cube retains its
7.94 by 6.27 arcsec restoring beam. The 15 arcsec beam is the beam
used for DDO 154 by [Iorio et al., Table 1](https://arxiv.org/html/1611.03865#S2.T1).
Both weightings use AW605 and have shared observational errors.

The spectrum in each 3.75 arcsec radius aperture is normalized by its
integrated flux. Table entries are absolute soliton-minus-NFW
centroid shifts in km/s for the benchmark particle mass of 1e-22 eV/c².
Each range covers both nominal photometric haloes and both halves
of the galaxy. The tracer height is the emissivity scale height.
The 0.10 and 0.20 kpc tracer cases use the 0.20 kpc gravity solution.
The 0.65 kpc tracer uses the 0.65 kpc gravity solution.

| Major axis radius (arcsec) | Natural 15 arcsec, 0.10 kpc tracer | Natural 15 arcsec, all tracers | Native robust, 0.10 kpc tracer |
| ---: | ---: | ---: | ---: |
| 15 | 1.50–1.61 | 0.54–1.61 | 2.07–2.20 |
| 30 | 0.63–0.79 | 0.23–0.79 | 0.73–0.93 |
| 45 | 0.06–0.11 | 0.02–0.11 | 0.03–0.08 |

At 15 arcsec the unconvolved 0.10 kpc tracer has an aperture centroid
shift of 2.31–2.45 km/s after projection through the gas and before spatial
beam smoothing. The 15 arcsec beam leaves about 65–66 per cent of that
shift. Vertical projection and aperture averaging have already reduced
the intrinsic circular-speed shift of 3.99–4.19 km/s. Increasing the
number of quadrature nodes from 12 to 24 on each side of the midplane
changed the centroid difference by at most 0.00010, 0.00106 and 0.03092
km/s for the three tracer heights.

For the 0.10 kpc tracer and the 15 arcsec beam, the negative and positive
15 arcsec apertures give observed centroids of 364.42 and 381.56 km/s.
The soliton improves the normalized spectral residual relative to NFW
in the positive aperture for both haloes and worsens it in the negative
aperture. This follows from directly comparing the measured channel
profiles with the conditional templates. With the same geometry and
tracer, the Iorio rotation profile projected by this code gives 367.92
and 382.39 km/s. Its residual illustrates sensitivity to simplifications
in the forward model, including use of a constant PA. The profile RMS
uses no noise covariance, and the apertures and beam weightings should
not be counted as independent detections. Distinguishing the two haloes
would require constraining the inner geometry, gas structure and
spectral noise jointly. The experiment uses a prescribed soliton with a
matched outer halo.
