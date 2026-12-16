# Separate spatial and temporal convergence of projected DDO 154 spectra

Grammar array 1766795 completed all four dependent tasks in 39–42 s.
The wave inputs from array 1766793 passed checksum and revision
validation. The fixed-source predictions, AW605 data, tracer
geometry and pressure profile are identical to those used in
[the first evolved-wave H I analysis](../ddo154_evolved_cube_1766785).
Each new wave evolution is projected using both native ring
interpolants.

At fixed 20 kpc box width, the unweighted maximum change of the
absolute temporal centroid response between spatial grids falls
from 0.158 km/s (128³ to 256³) to 0.0274 km/s (256³ to 384³)
over the tested tracer heights, beams and apertures. In the
innermost apertures the latter change is at most 0.0182 km/s.
Halving the time interval at 256³ changes the response by at most
0.00085 km/s for all apertures and 0.00064 km/s in the innermost
apertures. These are measured discretization sensitivities over
the specified intervals.

The 384³ force calculation gives the following absolute centroid
changes from 0 to 80 Myr for the 0.10 kpc tracer. The range covers
both sides and both interpolants.

| Observational beam | At ±15 arcsec (km/s) | At ±30 arcsec (km/s) |
| --- | ---: | ---: |
| Natural, smoothed to 15 arcsec | 0.140–0.150 | 0.177–0.184 |
| Native robust | 0.165–0.176 | 0.209–0.216 |

The refined result supports a small transient contribution to the
conditional velocity prediction. Spatial resolution, periodic box
size and adopted H I thickness produce larger shifts than halving
the integration time. The analysis provides no likelihood or
detection significance and does not independently constrain the
actual gas motions or the FDM particle mass.
