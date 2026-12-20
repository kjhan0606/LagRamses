# How much can the radial gas distribution change the m11b result?

The [spherical control](fire_equal_acceleration_2026-12-21.md) changes
the entire geometry. Instead keep stars and gas particle positions
fixed and vary the gas masses within the original disc. This tests
whether the rise in QUMOND can change at fixed mean Newtonian force.
Use no observed velocities. This is a sensitivity analysis of one
previously examined simulated galaxy.

Use the original 20 kpc particle aperture, 0.25 kpc Gaussian smoothing,
and both 64 kpc / 512³ and 96 kpc / 384³ periodic meshes. On each mesh
use the two published disc radii from the 2048-direction calculation
in [1797229](results/rar_fire_roots_1797229/roots.csv). Keep both fixed
as gas masses change. The fine-grid separation is slightly below 2 kpc.
Keep the original centre, gas plane and dark force fixed.

Change the gas mass by at most 20% per cylindrical annulus with edges
0, 4, 6, 7, 8, 9, 10, 11, 12, 14 and 20 kpc. Conserve total gas mass
and the azimuthal mean Newtonian baryonic acceleration at **each** of
the two radii. Compute the derivative of log10(g_outer/g_inner) for
QUMOND by transposing the discrete force and Poisson operations, including
the derivative of the vector source. Check all three linear constraints
by direct evaluation and verify the predicted derivative by centred
differences with the nonlinear solver. Also check an unconstrained
direction, so the direct Newtonian response enters the derivative test.

Maximize the linearized change subject to the three equalities and
the ten box constraints. Report both signs of this direction with full
nonlinear QUMOND solutions and compare them to the original contrast.
Optimize separately on each mesh. Include the mass moved, which radial
bands change, and how the pointwise vector approximation responds.
A linear optimum cannot bound every finite nonlinear change. These
static redistributions are neither equilibrium models nor a posterior
for gas masses. The independent sample size remains one.
