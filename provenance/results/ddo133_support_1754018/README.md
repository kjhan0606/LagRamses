# Pressure support and a weak halo oval in the DDO 133 fourfold test

Grammar job 1754018 used [revision 7927792](https://github.com/kjhan0606/LagRamses/tree/7927792227d45c4932583e59259955a8efacd4f3).
The [selected cases](products/selected.csv) are the 33 NFW and 21 DC14
configurations passing the [previous test](../ddo133_fourcheck_1754012/README.md)
with free fifth harmonics. Each uses a pattern speed of 10 km/s/kpc,
drag 0.5, the P3 centre and position angle 20 degrees. No observed
velocity enters.

## Pressure prescription

We use an axisymmetric background with V² = Vcirc² − A for both
gravity laws. For constant gas dispersion s and surface density
proportional to R raised to power −p, radial equilibrium gives
A = p s². The three trials use A of 0, 64 and 128 in squared km/s.
The latter two illustrate p of 1 and 2 at 8 km/s. The same A applies
at every selected radius. The assigned fields and the actual H I
intensity weighting are unchanged. Both the angular speed and the
radial gradient of V enter the new response. Pressure perturbations,
radial changes of dispersion and a self-consistent gas flow are absent.
The calculation is conditional on the trial support levels.

## Halo fit and interpretation

We add the [rotating quadrupole potential](../ddo133_bounded_1753977/README.md)
to each halo. At each radius the added force amplitude cannot exceed
0.1 V²/R. The sum of the planar amplitudes for m = 2 and m = 4 cannot
exceed 0.2 V. The fixed m = 4 response consumes part of the velocity
budget before the fit. We minimize the projected difference after
removing the first harmonic, the first-harmonic edge terms and the
intrinsic fifth harmonic. The [fits](products/fits.csv) retain
dual and feasible thresholds in km/s, the maximum fractional velocity
and added force, and the real and imaginary parts of the constant
and quadratic potential amplitudes in squared km/s. We replay the
force and velocity from the fitted coefficients and reproduce the
parent spherical minima with no support.

The [summary](products/summary.csv) takes the minimum precision
threshold over three meshes and two beam choices per case. All
54 cases pass the weak-response and 1 km/s tests at all three
support levels with spherical haloes. With the oval, no case
retains 90 per cent recovery at 1 km/s across all six tests.
Even the largest minimum threshold among the tested cases and
pressure levels is below 0.839 km/s for NFW and 0.926 km/s for
DC14. Each mesh and beam has a separate fit. The result does not
establish a common distortion across the six tests or a preferred
gravity law.
