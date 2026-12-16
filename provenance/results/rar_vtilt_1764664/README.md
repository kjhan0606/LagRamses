# Tilted oblate haloes in the fixed NGC 2403 annuli

Grammar 1764664 uses the two 0.50 kpc windows centred at (3.79, 0.75)
and (1.36, 2.25) kpc from the isolated calculation. The volume
averages cover full azimuth and the outer and inner forces are
divided by their respective central heights.

The run evaluates the exact force of a uniform oblate spheroid at
each integration point. The spheroid is centred on the disc and
rotated about an axis in the disc plane. The analytic sphere and
the independently evaluated aligned confocal force agree with
the implementation. The calculation uses 97 equatorial radii
from 0.1 to 30 kpc and 13 axis ratios from 0.681632 to 1 at each of
0, 10, 20, 30, 45, 60, 75, and 90 degrees of tilt. Refinement
samples neighbour shapes around the largest coarse ratios and
evaluates the best candidates with up to 32 nodes in radius and
height and 128 azimuths.

None of the reported models exceeds a ratio of unity beyond
roundoff. The smallest QUMOND ratio in the uniform-volume disc
grid is 1.23564. The finite parameter and quadrature scan tests
only the specified oblate halo family with matched centres.
Triaxial or displaced haloes and nonuniform azimuthal sampling
fall outside the calculation. The analysis uses no observed
vertical forces.
