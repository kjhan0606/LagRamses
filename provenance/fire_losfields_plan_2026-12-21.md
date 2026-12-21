# Combine the outer H I rotation curve and the stellar line-of-sight second moment

Earlier [gas projections](results/rar_fire_donorgas_1797763/rates.csv)
left only m11b with regular and supported rotation at a 1 kpc beam.
At 2 kpc m11c and m11h each contributed one additional view.
Use all of those views at 60 degrees. We know the original gas results
and the [three-dimensional stellar diagnostics](fire_crossdark_plan_2026-12-21.md).
This test uses no measured velocities of external galaxies.

Use the global mass-weighted line-of-sight rms speed of stars after
subtracting one stellar systemic velocity. This includes ordered
rotation. In the stationary tensor virial approximation the squared
speed is the centred mass average of −x_los a_los. Directly compare
this expression to the measured second moment in the simulation.
Use the 20 kpc spherical cutout and repeat on the stars inside 15
and 10 kpc using the same sources. These cuts have surface terms.
Report the raw discrepancy rather than assuming equilibrium or
attempting to infer an unobserved stress correction. The masses,
spatial distributions, aperture membership and viewing geometry
are known. Only one velocity component enters either measurement.

1. Recompute Newtonian baryon and dark fields and the static QUMOND
   field on the three original grids. Rotate each donor about its
   neutral gas axis and reflect it in the plane when applying it to
   the three target stellar distributions. Preserve each donor's
   physical length scale. Compare with the unaveraged native dark
   field and the simulated stellar velocities. Use the same 250 pc
   smoothing, 20 kpc source aperture and original gas projection
   convention. Verify the archived radial accelerations. Compare
   64 versus 32 azimuths for the averaged force.
2. For each target, omit its own dark field. Give each of the seven
   remaining haloes one nonnegative mass multiplier for the entire
   curve. Use the six original H I rings from 7.25 to 9.75 kpc.
   Match their mean squared projected rotation coefficient using
   the same gas and beam with circular motion in each trial field.
   Repeat for three normalizations, the actual simulated gas,
   the circular projection of the native gravitational field and
   the circular projection of QUMOND. Report unattainable cases
   and the rms speed residual across all six rings. Do not adjust
   the halo in response to a stellar velocity.
3. At each normalization, predict the stellar rms speed of each view.
   Compare with the unscaled QUMOND prediction. Report the median
   over donors and their full range. Tabulate the native virial
   discrepancy and how often it exceeds half the difference between
   QUMOND and the donor median. Report the residual against the
   stellar data separately. Count galaxies separately from views.
   Compare 1 and 2 kpc gas beams and vary the stellar aperture.

This isolates radial normalization, projection and aperture effects.
The donors are transferred potentials. No donor has responded to the
target baryons. No equilibrium in either theory is imposed on the data.
