# DDO 133 measurement plan before varying stellar mass or applying the beam

Use the [existing sources](../ddo133_maps_1753106/README.md),
[three grids](../ddo133_field_1753130/README.md), and the same
[finite halo families](../ddo133_joint_1753212/README.md).
Keep the observed rotation curve and channel velocities sealed.
The exploratory triplet at 110, 143, and 165 arcsec was chosen after
inspection of the earlier fixed mass calculation. Retain all four
outer triplets for the joint comparison. Do not select a replacement.

## Mass dependence

Use stellar M/L 0.3, 0.5, and 0.7 on each of the 16 source choices.
Compute the two Poisson solves again for every combination.
Treat M/L 0.5 as a reproduction test on the previous 15 rings at
64 angles, for both Newtonian baryons and QUMOND. Save the central
10 kpc square of the midplane force and the radial means from 64
and 256 directions on a half arcsecond grid. Do not store volumes.
Retain the original density prescription and periodic boundaries.
Reassign the population halo at each stellar mass. Also test a halo
assignment held at M/L 0.5, retaining the actual stellar mass in
the DC14 profile response. No halo may depend on a measured speed.

## Projection

Compare the intrinsic azimuthal mean with a synthetic first harmonic
of the projected circular speed. Use the native robust and natural
restoring beam covariances. Average the projected speed with positive
H I weights from the robust intensity map. Keep the tracer fixed when
changing the gas source for gravity. A restored brightness image is
only a proxy for the intrinsic tracer. Separately broaden the robust
map by the difference between the natural and robust covariances to
test the influence of the initial resolution. Check angular sampling
and compare with a spatially uniform tracer. Mask missing samples
explicitly. No treatment of pressure support or the full gas flow is
implied. Report the sensitivity of the signed excess, joint differences,
and speed scale to the choices. Test the published centre separately.
