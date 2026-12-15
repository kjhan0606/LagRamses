# Intermediate pattern speeds at matched final orientation

Grammar 1755288 ran 563aa13 in 70 seconds. The [endpoint test](../ddo133_static_1754744/README.md)
uses the same final four-zone quadrupole axes at each comparison time.
Here we evolved intermediate pattern speeds of 2.5, 5 and 7.5 km/s/kpc
and replayed 16 endpoint cases to absolute tolerance 1e−10. The five
speeds include 0 and 10 km/s/kpc. The intermediate trajectories test
the [linear interpolation assumption](../ddo133_chord_1755280/README.md).

Distances are complex coefficient norms divided by sqrt(6) over six
rings. The local metric removes a constant and a log-radius slope
from each first and third harmonic. The third metric uses the raw
third harmonic. The 108 comparisons per age and metric include three
beam treatments and 36 settings each. They are correlated.

At 60 Myr all 108 local minima on this grid occur at intermediate
speeds (90 at 5 and 18 at 7.5). All 108 third-harmonic minima occur
at 7.5. The largest local improvement relative to the better endpoint
is 7.55%. At 120 Myr the local minima split between 0 (77) and 10
(31), and all third-harmonic minima occur at 10. The grid has no
speeds above 10, so a boundary minimum cannot establish an optimum
in a continuous or wider domain.

For natural weighting the median minimum local distances at 60 and
120 Myr are 0.1133 and 0.1447 km/s. The median raw third-harmonic
discrepancy between the true midpoint and linear interpolation grows
from 0.0369 to 0.0883 km/s. These age-dependent differences use
prescribed forcing. No measured velocity, noise calibration or
cosmological pattern-speed distribution enters.

[Summary](products/summary.csv) · [Cases](products/cases.csv) · [Evolution checks](products/audit.csv)
