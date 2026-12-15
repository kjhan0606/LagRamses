# Off-grid halo predictions for NGC 1744

Grammar 1759196 at 70e6ec34 ran 288 [isothermal annulus integrations](../../tools/ngc1744_offset.py) at the same 60 Myr endpoint as the [stationary and corotating grid](../ngc1744_inertial_1759139/README.md). The baryonic pattern speed stays at 10 km s⁻¹ kpc⁻¹. The shell contrast and endpoint orientation are inputs to the Newtonian calculation. They use neither observed velocities nor the QUMOND prediction.

* The 96 additional reference runs put the halo speed at 5 km s⁻¹ kpc⁻¹. They reuse the eight reference angles in steps of 22.5° and contrasts 0.10, 0.20 and 0.30.
* The 192 test runs use eight angles offset by 11.25° from the reference grid, contrasts 0.15 and 0.25 and halo speeds 0, 5 or 10 km s⁻¹ kpc⁻¹. All use 96 nominal steps per 10 Myr and each of the four stellar reconstructions.

These tests vary two parameters between grid points. They share the same galaxy, analytic halo family, damping model and gas solver. The parameter grid is deliberately balanced and carries no claim about cosmological halo frequencies.

[Ring predictions](products/rings.csv) · [Integration checks](products/checks.csv)
