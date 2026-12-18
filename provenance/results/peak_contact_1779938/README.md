# Uniform acceleration across a moving density contact

Grammar 1779938 called the same compiled unsplit routine as the LCDM
replay. The contact has constant pressure 1e-4, gamma 5/3, density 1 in
the test cell and 1/2 upstream. The velocity is ±1 and acceleration is
zero or twice the velocity. The unit cell contains the contact throughout
the step. Both slope choices, both directions, both force choices and
four timesteps passed (32 cases).

Write h = g dt / 2, w = v + h and d = −|w| dt / 2 for the density
change. The flux update adds d, wd and w²d/2 to density, momentum
and energy density. Applying those increments to the old state yields
an internal energy error h²d / [2(1+d)]. Subsequent kicks that preserve
internal energy cannot remove it. At dt = 0.25 the error is −0.005787
against an initial internal energy density of 0.00015. The error scales
as dt³ for a short single step at fixed cell width and nonzero velocity.

Adding the initial half impulse and its work to the old state before
combining it with these same fluxes recovers the exact thermal energy
and final velocity to within 1e-12. The test uses the actual face
solver but assembles both cell updates in the driver. It does not test
gravity gradients, AMR interfaces or cumulative energy conservation.
