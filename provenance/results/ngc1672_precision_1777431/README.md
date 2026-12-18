# Three-radius precision over five NGC 1672 grids

Grammar 1777431 verified and analysed the 75 continuous-halo predictions
from 1777358, across five gas prescriptions, three geometries and five
combinations of mesh and box. It used revision 371abc99. No observed
velocity was a numerical input. See the
[kinematic exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md)
for the limits on treating future work by this analyst as blind.

For the 768³ mesh in a 192 kpc box, the smallest certified positive
three-radius contrast gap across gas prescriptions is 0.004881 dex for
PHANGS geometry, 0.002916 dex for H I geometry and 0.002214 dex for
infrared geometry. Within each comparison both models use the same gas
map. The halo mass and concentration range is defined in
[the continuous analysis](../ngc1672_continuous_1777343/README.md).
The minimum maximum equivalent speed mismatch across the three radii is
bounded by 1.2491–1.2499, 2.6507–2.6515 and 0.6326–0.6334 km/s,
respectively. The minima in the gap and speed columns may occur in
different gas cases.

For equal independent speed errors, the corresponding most stringent
three-sigma precision thresholds over the five gas cases are 0.351,
0.222 and 0.160 km/s. The derivative calculation uses each QUMOND speed.
These illustrative values require the conditions in
[the first forecast](../ngc1672_precision_1777377/README.md). In particular,
this is not a measurement of the observational uncertainties. Correlated
error examples for every case and grid appear in summary.json.

The grid comparison 1777329 found changes between cell sizes 375 and
250 pc, at 192 kpc box size, of up to 0.00103 dex in the PHANGS paired
gap, 0.00015 in H I and 0.00027 in infrared, over the discrete nine-halo
and five-gas cases. This is a finite-resolution sensitivity, not a bound
on the unknown continuum error. Different gas cases for the two models
allow the infrared contrast ranges to overlap. Geometry, gas, halo shape,
external field, beam and noncircular motion all require further treatment.
The spherical NFW model is not a hydrodynamic zoom prediction.
