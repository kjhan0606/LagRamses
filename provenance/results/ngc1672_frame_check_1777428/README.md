# Translating frames in the NGC 1672 outer disc

We hold the spatial origin fixed at the S4G centre. The four calculations
subtract zero, the mean acceleration of the eight central cells, the
stellar mass weighted acceleration or the total baryonic mass weighted
acceleration. Each uses the same three-dimensional force array. The
stellar average uses the input stellar surface density and its integrated
vertical weights. The calculation uses the mapped CO only.

A uniform Cartesian acceleration projects onto the first azimuthal
harmonic of both radial and tangential acceleration. Its contribution
cancels between opposite rays. The solver checks cancellation for each
of the 32 opposing pairs and verifies invariance of all Fourier modes
from m = 2 to the Nyquist frequency. This full-circle test concerns the
model. The aperture means use only the eleven covered pairs at each
radius. The tabulated inward accelerations use m/s². The frame and
minimum accelerations in summary.json use 1e-12 m/s².

We use the Newtonian baryons and the QUMOND field for the directional
tests. The halo enters the separate mean contrast. A spherical halo
centred at the adopted spatial origin adds the same radial acceleration
at every azimuth on each ring. Translating a frame cannot correct an
incorrect spatial centre, a warped disc or gas streaming.

The [kinematic exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md)
applies. The analysis uses no measured line speeds. Treat NGC 1672 as
an exploratory target. A different sample is needed for independent
confirmation.

## Results

At 250 pc in the 192 kpc box, the central-cell convention produces
non-inward radial QUMOND accelerations in 29 of 66 directions for H I,
12 for PHANGS and 2 for the infrared orientation. All 66 directions
have inward acceleration in each of the other three frames for all
three orientations. The central-cell convention produces no non-inward
directions on the four coarser grids. The change at 250 pc concerns a
uniform frame subtraction. It cannot be interpreted as an observed
reversal of the gravitational field.

The average of opposing rays agrees with the stored radial force
within a relative tolerance of 10⁻¹⁰ in every test. At 250 pc, using the
stellar average, the largest ratio across three rings of RMS tangential
acceleration to mean radial acceleration is 0.143 (H I), 0.151 (PHANGS)
and 0.088 (infrared). Streaming velocities require a separate dynamical
model. Frame invariance of the paired mean does not guarantee that gas
orbits are circular.

See the [figure](../ngc1672_grid_plot_1777444/grid.pdf). A filled and
an open marker show two different frame conventions in the lower panel.
The upper panel uses the nominal halo and mapped CO. A unit of mdex
is 0.001 dex. C measures the log acceleration at 152 arcsec relative
to a straight line in log radius and log acceleration connecting 120
and 184 arcsec. Positive differences indicate a larger C in QUMOND.
