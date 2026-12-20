# Time-dependent test of radial gravity in FIRE-2 Core

We chose this design after seeing the [m11h result](fire_m11h_momentum_2026-12-21.md)
and the snapshot 600 rotation curves. We have checked archive metadata for
the earlier epochs. Their momenta have yet to enter this project for m11b,
m11d, m11e, m11i and m11q. These are all the other Core hosts in the
[eight-galaxy comparison](fire_donor_slopes_2026-12-21.md). We exclude
m11h from all replication counts. We keep the two MHD+ galaxies separate
because the gas momentum equation would also require magnetic stresses.

**Primary measurement.** Use all gas and the six fixed radii from 7.25 to
9.75 kpc. Fix the same compact spatial windows as in the m11h example
(b = 1.5 kpc, H = 6 kpc), the 512³ mesh in 64 kpc with 0.25 kpc smoothing,
and the same velocity frame. Use the last two outputs to difference the
integrated momentum. Report for each host the rms across radii of the
residual in the radial momentum equation before and after including T,
divided by the rms of the direct gravitational term ⟨−R g_R⟩. Evaluate
whether adding T reduces the unnormalised rms and how much. Count
galaxies once. Keep failures, including small or negative reconstructed
squared speeds. Report effective counts below 100 and any missing data.
Use all three epochs, both finite intervals, both tracers, the three grids
and all nine spatial windows as sensitivity tests. Do not select the
best derivative or window after inspecting the gas history.

**Recovery of the force law in a known simulation.** Compare four estimates
from the gas to two force fields. Use mean azimuthal speed squared alone,
then add the thermal pressure term alone, then pressure plus all kinetic
terms, then include the time derivative as well. The two fields are
total Newtonian gravity and a static QUMOND solution with the same
three-dimensional stars and gas. Use the same mass weights and gas
positions for both. At each stage compare rms errors in linear units
of speed squared against both fields. Never fit a relative normalization.
Report model separation alongside the errors and count reversals of
the closer field. Repeat using only the component of the error along
the difference between models to quantify its sign and magnitude.
Also report the corresponding RAR in linear acceleration units with
effective radius ⟨R⟩ for all terms, including the common Newtonian baryon
field. The primary force test remains in squared speed units.

A smaller error against total gravity would establish recovery in a
known ΛCDM simulation. The gas histories are unavailable from a single
observed map. The trial cannot exclude QUMOND in nature. A null result
or a bias toward the alternative also constrains the utility of this
diagnostic. A fully evolved QUMOND comparison requires independent
gas trajectories. The calculation reads public snapshots by byte range
and saves compact tables and internal energies. It writes no new full
snapshots or backups.
