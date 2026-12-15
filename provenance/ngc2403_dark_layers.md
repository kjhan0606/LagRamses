# Dark matter near the disc of NGC 2403

The exploratory tolerances are 4, 8 and 12 times 10^-12 m/s² per
component. They are numerical budgets for copying the QUMOND field.
No measured uncertainty in K_z enters the budgets. All fits retain all
64 radii and both heights. We allow one Newtonian stellar M/L between
0.5 and 0.7. We vary the aperture of the mass measurement independently
of the force constraints.

At spherical radius s, write dV = 2π s ds dz. The bands |z| < 0.5 kpc
and 0.5 ≤ |z| < 1 kpc have equal volume within each shell spanning
2–8, 8–16 or 2–16 physical kpc. Any spherical density gives equal
masses. We separately minimize the inner band mass and the inner minus
outer band mass. The minima may occur for different profiles.
For a uniform spheroid with semiaxes a, a, qa the area outside radius s
at fixed height z is π times the positive part of
a² − s² − (q⁻² − 1)z² when |z| ≤ s. Subtracting areas at the shell
edges and integrating in height gives each linear mass coefficient.

The baseline uses the six axis ratios and equatorial axes of job 1751257.
The expanded library adds ratios 0.3, 0.15 and 0.05 and geometric
midpoints between neighbouring equatorial axes. The finite-library minima
bound only the selected density families. A larger family can reduce
either minimum. No fit constrains dynamical stability.

For a zoom snapshot, use lcdm_zoom_halo_particles.py with --dark-layers,
the registered disc normal, annulus edges, half height and IC reader.
The spherical bands use the same normal but independent radial and
vertical limits. Check coarse particle counts in both bands, force and
mass convergence, centring and disc orientation before a comparison.
The square root of the summed squared particle masses gives a Poisson
scale only. Correlated substructure requires a separate uncertainty model.
