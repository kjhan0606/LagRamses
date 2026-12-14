# Circular velocities along the DDO 52 major axis

The [compiled forces](products/forces.npz) give the inward accelerations
at azimuths 0 and π on the 36, 72 and 108 arcsec rings. The 256³
periodic grid spans 64 kpc. We use the two actual axial samples per ring
rather than the sector medians. The [map geometry](../ddo52_disc_map_20261203/sources.json)
sets the distance to 10.3 Mpc and inclination to 55.1 degrees.
We assign positive projected velocity to the positive axis by convention.
Reversing the assignment reverses every offset and preserves the error.

Let b and q denote the baryon and QUMOND inward accelerations.
Write S = √q₊ + √q₋ and T = (b₊ − b₋)/S. The circular speeds divided
by √R for a halo matching the projected velocity separation are
(S ± T)/2. Squaring and subtracting b gives a common halo acceleration h.
The QUMOND velocity minus the halo prediction then has the same value
d on both sides. Raising h moves the two signed residuals in opposite
directions, as does lowering h. For any adopted systemic shift v, one
absolute residual must therefore reach at least |d − v|. Choosing the
midrange of d minimises the maximum over rings. The half range is a
lower bound. The matching halo attains the bound for both maps because
h is positive and R²h increases outwards.

| Map | d at 36″ | d at 72″ | d at 108″ | Best common shift | Minimum maximum error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Natural | 0.3544 | −2.6019 | 1.6908 | −0.4555 | 2.1463 |
| Robust | 0.1911 | −3.0592 | 1.5035 | −0.7779 | 2.2814 |

All velocities are in km/s. The matching halo accelerations in units
of 10⁻¹² m s⁻² are (13.0392, 13.5575, 15.6542) and
(13.0805, 13.9527, 16.4703) respectively. The velocity optimum
differs from the acceleration optimum for sector medians.

The [analysis](../../tools/ddo52_vector_grid.py) records axis_fit.csv
for the planned mesh comparison. The [tests](../../tools/test_ddo52_vector_grid.py)
reconstruct all six velocities from the matching profiles and check
the extrema against the archived forces. The two largest residuals
of opposite sign come from the middle and outer rings. The outer
line width remains poorly constrained. Neither the published errors
on ring speeds nor the two reductions provide independent uncertainties
for six axial velocities. Pressure, streaming, beam convolution and
halo asymmetry can change the result. No observational preference follows.

## Beam test for the six axial velocities

The [Grammar job](../../tools/ddo52_axis_beam.sbatch) uses three archived
inputs. The [analysis](../../tools/ddo52_axis_beam.py) reads the compiled
forces, disc geometry and the 11.76084 by 7.14528 arcsec restoring beam
at position angle 72.92 degrees. Both mass maps use the same beam.
The tracer brightness is proportional to (1 + A cos φ)/(1.2 + exp(R/77″))
for A = 0 and ±0.2. The polar quadrature includes the area factor R.
The trial dipoles change only the light weights. The trial tracer is
independent of the gas used for gravity. Masking, pressure, channel
sampling and streaming remain outside the cold centroid test.

We interpolate inward accelerations on the archived polar grid and
sample the disc at 1, 2, 4 and 8 times the original density per axis.
The sweep checks integration and sampling of the halo profile at fixed
force resolution. The code rejects circular motion at nonpositive QUMOND
acceleration within the beam. A Gaussian truncated at five standard
deviations mixes signed line-of-sight speeds with weights proportional
to tracer flux. At each distinct sampled radius the halo adds one mass
shared by every azimuth. A constant inward halo acceleration and a
17 km/s offset supply a control with a known exact fit.

Use the interval for the ordered halo fit. A positive lower endpoint
excludes exact matching for the sampled model within numerical accuracy.
An interval spanning zero remains inconclusive unless a feasible fit
reaches the desired precision. Compare both endpoints across samplings.
The interval for the extra cost of shell ordering answers a different
question. The [synthetic tests](../../tools/test_ddo52_axis_beam.py)
include asymmetric light, an unresolved kernel recovering the analytic
lower bound, and invalid support. Actual beam results require a job.
