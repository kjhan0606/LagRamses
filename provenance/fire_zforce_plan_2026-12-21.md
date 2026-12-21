# Vertical gravity at a fixed point on the radial acceleration relation

Use the original [eight FIRE-2 hosts](fire_halo_limits_2026-12-21.md)
at snapshot 600 before inspecting the vertical fields. Earlier tests
used midplane forces and gas velocities. No new observed velocities enter.
At spherical radius s sample the midplane at R = s and the two
off-plane circles R = √(s² − z²). Average each circle uniformly over
azimuth. Define K = [a_z(−z) − a_z(+z)]/2. Uniform acceleration cancels.
A spherical component contributes exactly (z/s) times its inward
radial acceleration at s. This gives a prediction for the vertical
force once the rotation curve and baryon distribution are specified.

Use s = 4.25, 4.75, …, 10.25 kpc. The primary height is 1 kpc.
Check 0.5 and 2 kpc separately. Use the archived neutral gas axis
inside 10 kpc and repeat for 5 kpc. Call the radial accelerations
from baryons, the QUMOND excess and dark particles b, p and d.
The four vertical predictions are

* QUMOND, K_b + K_p
* native Newtonian force, K_b + K_d
* spherical halo matched at s, K_b + (z/s) p
* actual halo shape matched at s, K_b + (p/d) K_d.

The last comparison removes the effect of radial normalization at
each s separately. A different scale factor at each ring does not
generally correspond to one physical halo. The primary statistic is
log10 of the first prediction divided by the fourth, in dex.
Report the third and second comparisons to distinguish halo geometry
from amplitude. Compare medians by host, without treating individual
rings as independent. Report both Core and MHD+.

Use the archived radial eligibility, positive excesses and positive
vertical totals on all three grids. Require each of the four vertical
predictions to change by less than 5% between 256³ and 512³ at 64 kpc
and between 256³ at 64 kpc and 384³ at 96 kpc. Record any sign changes.
Report axis sensitivity on common eligible rings. As a separate
tracer diagnostic, count the effective stellar sample at each side
in 0.5 kpc wide bins in R and height, requiring at least 100 per
side. This cannot certify dynamical equilibrium or a measurement.
Test the projection against spherical and flattened analytic fields
with a uniform acceleration. Check all 160 baseline radial forces.
Keep the 20 kpc aperture and 250 pc smoothing fixed.
