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
