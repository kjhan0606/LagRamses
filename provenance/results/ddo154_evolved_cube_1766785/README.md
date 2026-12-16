# DDO 154 evolved wave through the measured H I beams

Grammar array 1766785 completed all six cases in 43–46 seconds per
case. Each case reads the checksum-verified AW605 data and reuses the
fixed tracer geometry, pressure term, dispersion, channels, and beams.
The tests vary the live-wave grid and the interpolation of the
native ring circular speeds. The interpolation uses a zero speed at
the centre and either piecewise linear or shape-preserving cubic
segments between rings. The calculation projects the midplane
rotation law through the vertical emissivity profile. It does not
use an independently evolved H I distribution. The NFW, prescribed
soliton, QUMOND and Iorio model centroids and measured centroids
reproduce the earlier AW605 archive to within 1e-11 km/s for the
same apertures and gas tracer heights.

In the 25 kpc box with a 320³ mesh, the absolute change in the
model aperture centroid between 0 and 80 Myr is:

| Beam | Tracer height (kpc) | At ±15 arcsec (km/s) | At ±30 arcsec (km/s) |
| --- | ---: | ---: | ---: |
| Natural smoothed to 15 arcsec | 0.10 | 0.114–0.122 | 0.136–0.142 |
| Natural smoothed to 15 arcsec | 0.20 | 0.088–0.094 | 0.103–0.107 |
| Native robust | 0.10 | 0.136–0.145 | 0.164–0.170 |
| Native robust | 0.20 | 0.103–0.109 | 0.121–0.125 |

The ranges cover approaching and receding apertures and the two
interpolants. At ±15 arcsec with the 0.10 kpc tracer, the same
model at 80 Myr differs from NFW by 1.35–1.53 km/s in the natural
beam. The residuals between the evolved wave and the measured
centroids have magnitudes of 0.70–3.58 km/s at those positions.
The normalized spectral residual still improves on NFW on the
positive side and worsens on the negative side, as in the
prescribed soliton comparison.

The step from 128³ to 256³ in the 20 kpc box can change the
temporal centroid response by 0.106 km/s in the innermost
apertures and by 0.158 km/s over all apertures. At the higher
common cell resolution, expanding the box at fixed spacing
changes those quantities by at most 0.012 and 0.019 km/s,
respectively. Switching the interpolant in the larger box
changes the temporal centroids by at most 0.0084 km/s. The
cadence and force resolution still require a refinement check
before drawing an inference from the small temporal signal.
The stated differences are conditional template shifts, not
statistical significance. The two beam weightings use the
same underlying observation.
