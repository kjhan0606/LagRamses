# Shared face flux experiment in cold expansion

Grammar 1780198 uses the [cold expansion](../peak_expansion_1780178/)
driver. At one interface it blends the linked HLLC flux with a local
Lax-Friedrichs flux, halving the high-order weight until both one-sided
states have positive density and internal energy. A factor of six
allows for a convex average of the six Cartesian face contributions.
The pair uses a single flux with opposite signs. The driver checks
the balance of these increments to 1e-13 and uses reflection symmetry
to reconstruct the central update.

All 60 trial central states were positive. For minmod at dx=1 and
dt=0.02 the weight was 1/32 and the limited internal energy density
was 1.2144e-4, above the continuum point value 9.6753e-5. The coarse
cell lacks the kinetic variance of a volume-averaged linear velocity
field. This example tests admissibility and algebraic balance, not
thermal accuracy or stability across a real mesh. The limiter is
confined to the standalone driver.
