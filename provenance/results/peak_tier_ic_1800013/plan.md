# Two scales in one initial hierarchy

Use the [wide parent](peak_r2_zoom_2026-12-21.md) at (15, 226, 88)
to test whether intermediate resolution can follow the selected gas
supply while much smaller cells cover a central region. The location
of a central L14 patch here tests the implementation. It does not
identify the final Lagrangian extent of a galaxy. Use the future
[particle and gas analysis](peak_idtrace_2026-12-21.md) to decide
which sources are missing before a science resimulation.

Test the modified lagMUSIC executable on L6 through L9 in a 100 Mpc/h
box. With no override, require all GRAFIC files to match the established
binary byte for byte. With a larger L8 padding compare the finest mask
in absolute coordinates. L7 must now ask for more L8 children, while L8
must request the same L9 sites. Test gas-only and two-component outputs
on the same white noise. Check masks and all header offsets and ensure
both cosmologies have positive gas density.

## Full scale pilot

Use the original 100 comoving Mpc/h periodic box at z = 99. Reuse
the shared L8 noise file, the L9 to L11 seeds from 1799475 and
the calibrated transfer tables and velocity factors for each model.
Add seeds 20261167 through 20261169 at L12 through L14. Require
identical white noise for QUMOND and ΛCDM on each new grid. The same
random seed does not by itself prove equality to an earlier zoom
with a different patch layout. Check registration explicitly.

Use an L14 spherical region of radius two L8 intervals. Add padding
of 92 cells on the receiving L11 level and keep the default 8 on
the other levels. With the finest extra cell and the two intervening
shells, the nominal radius at L11 is 2 + 1/64 + 8/32 + 8/16 + 92/8
= 14.265625 L8 intervals. Test whether the L10 flags cover all
7,153 original parents at L11. Test positions and interpolation
support on the seven central parents (centres within one interval)
at L14. Check for incoming coarse particles separately. The selected
central parents alone have 1,835,008 fine sites. This is an input
count. To satisfy the million-particle requirement we must count
the particles bound to a galaxy at the epoch of interest.

The two calculations use their respective GR transfer functions.
The QUMOND gas-only case assumes a Λ background. No stellar, AGN,
cooling, enrichment, dust or radiative evolution is run during IC
generation. Keep all existing hydro checkpoints unchanged.
