# DDO 133 pressure profiles and common halo fits at fixed support

Grammar job 1754035 used [revision 05801ae](https://github.com/kjhan0606/LagRamses/tree/05801ae74a621ceb082f3c4908c98d7a804c8ab3).
The [54 cases](../ddo133_support_1754018/products/selected.csv) remain
fixed. The [previous fit](../ddo133_commonoval_1754025/README.md)
required the same potential across three mutually exclusive pressure
levels. Here the halo coefficients may vary between pressure profiles.
At a given pressure prescription, one potential must still fit all
three meshes and both synthetic beams. No measured velocities enter.

For the P3 centre, position angle 20 degrees and inclination 38.9
degrees, sum the signed fluxes from each of the two integrated HI maps
in 11 arcsec annuli. Divide by the full disc-plane area. The
[annular masses per unit area](products/annuli.csv) include helium
at the same constant factor as the gravity maps. Missing emission
counts as zero. The beam and masking can bias radial gradients.
The two reductions share the same galaxy.

Fit log surface density against log radius using equal ring weights.
The [slopes](products/slopes.csv) give p = −d ln Σ / d ln R on the six
target rings for linear and quadratic fits. The two ranges span 110
through 165 and 88 through 187 arcsec in ring centres. Each source
uses the profile of the corresponding gas map. We subtract 64 p
in squared km/s from the gravitational circular speed squared,
assuming an isotropic constant dispersion of 8 km/s. Only the
density slope is inferred from the maps. The pressure profile is
axisymmetric and the perturbation equations omit pressure gradients
of the nonaxisymmetric gas.

The [common fits](products/fits.csv) use the same pressure profile
for both gravity laws. They retain the 10 per cent force and 20 per
cent velocity ceilings and project out the first, edge and fifth
harmonic nuisance terms. A case is valid only when both unadjusted
flows meet the weak-response cut on every mesh. The code checks
the spherical thresholds in all three constant-support controls.
For each valid case the optimized maximum threshold over six tests
lies between the lower and upper bounds. The fitted potential is
replayed directly against every test. The [summary](products/summary.csv)
uses a hypothetical independent error of 1 km/s per measured harmonic
coefficient and a recovery criterion of 90 per cent. The spherical
count requires success in every test. The above column requires at
least one successful test for every allowed common potential.
Neither count estimates the frequency of detectable galaxies.

## Results

Among the six DC14 cases previously flagged, zero, three and six
respectively retain a test above threshold at constant support of
0, 64 and 128 squared km/s. Both linear log-density fits retain all
six. On the target rings the slopes are 2.99 and 2.49 for robust and
natural maps. Both exceed the largest constant slope of 2 used at
the assumed dispersion. Across the wider range the slopes decrease
to 2.50 and 2.22. One NFW case just clears the threshold in the
six-ring linear fit but drops below in the wider fit.

Quadratic fits give smaller residuals on the fitted annuli and much
steeper outer gradients. Both quadratic prescriptions exclude all
six flagged DC14 cases from the weak-response subset. Only 12 of 21
DC14 and 24 of 33 NFW configurations remain valid. None requires
a successful test at 1 km/s. Failure of the weak-response cut leaves
the excluded configurations unresolved. It does not show that a
nonlinear calculation would erase the signal.
