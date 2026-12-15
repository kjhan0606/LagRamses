# Superseded DDO 133 gas response during the first 30 Myr

> Superseded by [corrected run 1754110](../ddo133_tracer_1754110/README.md). This historical calculation omitted halo gravity on density perturbations. Use the corrected DC14 and contrast tables.

**Withdrawn for gravity inference.** The original radial momentum
source omitted the DC14 halo acceleration acting on density deviations.
This omission vanishes in the equilibrium control. Retain the tables
only for regression tests. Job 1754113 also used these obsolete inputs.
Use the [corrected solver](https://github.com/kjhan0606/LagRamses/commit/64145f786bccd0a8fb54b7c911d8529f6836be75)
and Grammar jobs 1754110 and 1754115. Replaying the forced disc with the
halo folded into the total monopole verifies source consistency.
The corrected finest-grid nonlinear shift at 30 Myr is 2.47%.

Grammar job 1754103 used [revision 1a989a1](https://github.com/kjhan0606/LagRamses/tree/1a989a1f2792c589334cfd6278bc5b6b4389e709).
The [stationary series](../ddo133_cubic_1754097/README.md) lacked a
consistent ordering. This experiment asks a different question.
How rapidly does the nonlinear response depart from the time-dependent
linear response after an initially circular disc experiences an
asymmetric gravitational field?

## Physical assumptions

The prescribed gravity comes from the same extended-light and robust
gas map for task 5 in both models. The Newtonian disc includes the
spherical DC14 assignment 45. The QUMOND disc has no dark halo.
Only the monopole and orders two and four enter. The asymmetric terms
grow linearly over 5 Myr and rotate at 10 km/s/kpc. Drag acts on both
velocity deviations at half the background angular frequency.

The initial surface density follows the quadratic log fit to the
88–187 arcsec HI annuli, normalized to unity at 132 arcsec. The
effective isothermal sound speed is 8 km/s. Circular speeds include
the corresponding background pressure gradient. The gas subsequently
redistributes and changes pressure in two dimensions. The gravitational
field stays fixed. The experiment omits gas self-gravity updates,
star formation, feedback and thermochemical evolution. It cannot
replace the full galaxy formation simulations.

## Numerical checks

The polar finite volume scheme advances surface density, radial
momentum and inertial angular momentum per unit area in rotating
coordinates. Azimuthal transport uses the relative velocity. Radial
fluxes and geometric sources subtract the circular equilibrium.
Local Lax–Friedrichs diffusion acts on deviations from that state.
The scheme uses piecewise constant spatial reconstruction, two-stage
Runge–Kutta stepping, periodic azimuth and impermeable radial walls.
The standard radial cell centres span 88–186 arcsec. The wider
boundary check extrapolates the same density fit to 76–198 arcsec.
The [audit](products/audit.csv) records mass drift, angular momentum
balance after integrating the applied torques, density ratios and
velocity extrema. The zero asymmetric forcing control checks equilibrium.

The [ring table](products/rings.csv) gives intrinsic complex third
harmonics for a fixed viewing orientation relative to the pattern at
each elapsed time. The six-ring observable is the QUMOND vector minus
the DC14 vector. The [summary](products/summary.csv) compares its
Euclidean norm in km/s at full forcing with a symmetric tangent
estimate from ±1% forcing. The shift measures the norm of the vector
difference. The observed velocities remain sealed. The model omits
beam convolution and intensity weighting.

## Results

On the fine gravity mesh with 0.5 arcsec radial spacing and 256
azimuths, the full six-ring difference norm reaches 0.493, 1.080 and
1.579 km/s at 10, 20 and 30 Myr. The relative vector shifts from the
time-dependent tangent are 0.24%, 1.15% and 2.48%, respectively.
At 30 Myr the shift ranges from 2.25% to 2.48% across the six
configurations. These early responses do not test stationarity.
The gas density changes during the transient, and the finite evolution
time limits the accumulation of advection. Neither effect is held
fixed in a direct comparison with the earlier stationary series.
