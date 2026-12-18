# Directional trial fluxes for the failed uniform-grid cell

Grammar 1774756 read the full-step trials from 1774253 and independently
recomputed the internal energy with extended precision. The diagnostic
substitutes the net flux difference on selected axes for one cell. It
never writes to the solver.

At step 311 no single axis suffices. Of the three pairs only x and z
give positive internal energy, 6.007e−15 for zero-slope HLLC and
1.435e−14 for zero-slope LLF. Replacing all three axes gives 8.265e−15
and 1.727e−14. The line segment between the original and the zero-slope
conserved states crosses zero internal energy at a low-order fraction of
0.86358 for HLLC and 0.75185 for LLF. These are local thresholds for one
state. They are unsuitable as fixed limiter parameters.

A conservative correction must share each face flux between both adjacent
cells and check both resulting states. This diagnostic has only directional
differences. It cannot test that condition or identify an offending face.
