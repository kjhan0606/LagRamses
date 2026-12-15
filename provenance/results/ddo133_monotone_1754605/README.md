# DDO 133 force floor for nonincreasing spherical halo density

Grammar job 1754605 used [revision 3ed2f93](https://github.com/kjhan0606/LagRamses/tree/3ed2f93a31d6145592180ce42571ba9e73065140).
The [unrestricted shell construction](../ddo133_shelltest_1754586/README.md)
matches the 15 QUMOND ring means exactly with positive mass. Its
shell densities rise in parts of the disc. This test imposes
nonnegative density that stays constant or decreases with radius.

## Bound

At ring i write Y_i = r_i² g_Q,i / G and B_i = r_i² g_bar,i / G.
For maximum absolute log10 force error e, allowed enclosed halo
masses range from Y_i 10^(−e) − B_i to Y_i 10^e − B_i. Include
the origin with both masses zero. A nonnegative, nonincreasing
density requires enclosed mass to be nondecreasing and concave as a
function of enclosed volume. These conditions also suffice at the
sampled radii, since joining consecutive masses with straight lines
in volume yields constant density within each shell.

Take the running maximum of the lower bounds. Every feasible curve
must lie above this sequence. Its least concave majorant is itself
nondecreasing. If this majorant crosses an upper bound, no curve is
feasible. Otherwise the majorant supplies a witness. Bisection finds
the minimum e. A separate linear program checks feasibility 1e-6 dex
above and infeasibility 1e-6 dex below each optimum using nonnegative
weights on uniform spheres ending at the sampled radii.

## Results and interpretation

The [minimum errors](products/summary.csv) span 0.00975–0.01301 dex
over nine deprojections. Fitting all 15 rings or only the ten beyond
1 kpc gives the same optimum at each orientation. For circular speed
the resulting fractional error is bounded by 10^(e/2) − 1, or
1.13–1.51%. At the reference geometry the bound is 1.27%.
The [witness](products/shells.csv) for the outer ten rings has a
constant density of 1.346e7 solar masses per cubic kpc from 66 to
132 arcsec. The force error alternates between the limiting negative,
positive and negative values at 66, 99 and 132 arcsec. The largest
broad bend discrepancy for that solution is 0.02187 dex. The force
optimization does not independently minimize the bend discrepancy.

This is a conditional bound for fixed baryon maps and sampled
azimuthal means. The halo is constructed from the QUMOND prediction.
It supplies no cosmological prior, stability guarantee or prediction
of the full velocity field. Changes in mass calibration, force
resolution or the choice of radii can change the bound. No measured
velocities enter the calculation.
