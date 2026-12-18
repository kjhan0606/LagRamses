# Fixed short waves with different large-scale environments

Grammar 1772825 held the baryon perturbation from IC 1768731 fixed at
z = 99. We moved its registered centre to the periodic origin, kept
short modes within 28 fundamental wavenumbers of the 25 Mpc/h box
and tiled that field four times in each direction. In the resulting
100 Mpc/h cube we filled only wavevectors with integer radii 0 < |n| < 4
using the same signed CAMB baryon transfer and MUSIC normalization.
Each of eight independent long-wave fields also entered with reversed
sign. This design tests sensitivity at one site. The repeating small
box and the missing modes between the copies' Fourier harmonics preclude
interpreting these fields as cosmological zoom ICs.

We solved the periodic QUMOND equation in Fourier space for the short
field, each long field and their sum. Reversing every Newtonian field
component reverses the QUMOND solution by odd symmetry. Only the long-only
solution uses this shortcut. The nonlinear sum is solved for both signs.
The observable is the three-axis average of half the inward acceleration
difference across a diameter of 0.78125 comoving Mpc/h. The entries in
measures.txt give grid size, seed, sign, Newtonian total, QUMOND total,
QUMOND long-only and fractional short response. Accelerations use a0 units.

Five of the sixteen signed cases gave an outward average in both theories.
This is an instantaneous differential force. It does not determine the
fate of a peak, and there are only eight independent long-wave draws.
The Newtonian control contains the identical baryons without CDM.
See [the decomposition](../peak_field_split_1772840/README.md).
