# Deprojection of the DDO 133 mass maps at three inclinations

Grammar array 1753736 used [revision ddc74ed](https://github.com/kjhan0606/LagRamses/tree/ddc74edefff223b8ec62fa02f2a1f1a004fb1506).
Tasks 0 and 1 use the photometric centre and tasks 2 and 3 use
the Iorio centre. Within each pair the disc position angle is
0 or 20 degrees, respectively.

We changed the inclination to 36.9, 38.9, and 40.9 degrees and
deprojected the sky pixels again at each angle. The stellar
luminosities and masking prescription remain fixed on the sky.
The two stellar extent choices, the three stellar mass to light
ratios, and the two H I maps match the [earlier comparison](../ddo133_mass_1753409/README.md).
We reassigned the gas to radial bins for the signed flux correction
and verified mass conservation. We sampled the H I coverage again
at the projected ring positions.

We performed both Poisson solves for all 144 combinations of
angle and source on the 125 pc grid in the 32 kpc periodic box.
The halo mass follows the stellar mass in each case. The curves
use the mean inward acceleration over 256 directions. At 38.9
degrees we required agreement with [the archived speeds](../ddo133_velocity_1753559/README.md)
to within 1e-10 km/s plus a relative tolerance of 1e-11.

The curves.npz keys concatenate inclination index (0, 1, 2 in
order of increasing angle), M/L index (0.5, 0.3, 0.7 in index
order), stellar extent, and gas map. Each array contains 19
intrinsic speed predictions in km/s at six radii from 110 to
165 arcsec. The first row contains QUMOND. The next nine rows
contain NFW and the final nine contain DC14, in the order of
[the profile grid](../ddo133_velocity_1753559/0/products/profiles.csv).
The checks.csv columns q_change and halo_change give maximum
absolute changes from the nominal predictions before velocity
projection. Each coverage.csv records the minimum number of
supported pairs among the 11 opposite directions checked on
each of the six rings. No measured rotation speed entered.
