# Why does the outer acceleration contrast change with viewing direction?

The [previous projections](fire_mwtest_sky_2026-12-21.md) gave the two
circular injections the correct labels together in 9/24 main views.
We now use those same galaxies and all the previous views to identify
where the error arises. This is a diagnostic on known outcomes.

## Separate the terms

Use the original gas positions and weights. Keep the sky pixels, beam,
fitted ellipses, ring cuts and labels fixed for every comparison within
a view. For the native model insert the following intermediate fields
between the thin prediction and the gas motion.

1. Keep the pixel centres but use the true angles to predict the velocity.
2. Evaluate that thin model at the individual projected gas positions
   within each pixel. It still assumes zero height.
3. Use the actual cylindrical radius and azimuth of every emitter at
   its true height. Its speed is the original circular speed.
4. Add the difference of azimuthal and circular speed, radial motion
   and vertical motion. Define the three directions relative to the
   common neutral gas plane inside 10 kpc. Warps also enter these terms.

Each successive change in the outer minus middle mean logarithmic
acceleration is one contribution. This fixed order specifies how we
assign interactions. For step 4 the recovered ring velocity is linear
in the projected velocity moments. Allocate each ring's logarithmic
change by integrating its derivative as all three increments increase
together from zero to their measured values. This gives each component
its speed increment times log(1+t)/t divided by the original speed,
with t the total relative increment. Multiply by 2/ln(10) and apply
the same outer minus middle averages. Check exact additivity, velocity
reconstruction and agreement with every archived ring speed.

Keep all beams and angles. The main case is 60° and 1 kpc. Compare
the effects with the separation of the thin predictions in the same
view. Count which model is closer to the gas when using both actual
three-dimensional circular injections as predictions. This gives
the models privileged knowledge of emitter positions. It does not
estimate what an observer can recover. In a second calculation use
only the earlier archived rings to reproduce the combined geometric
and kinematic changes as a check. No velocity data from observed
galaxies enter this test.
