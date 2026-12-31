# Motion of the gas tagged in G451

The [paired moments](moments.json) compare QUMOND and the [Newtonian gas control](../g451_fixed_n_1891724/README.md) only at step 160, redshift 84.471. Later entries follow QUMOND alone. We evaluate the velocity and acceleration relative to the centre of mass of all gas tagged in the padded high-resolution mask. The tag follows material that can leave the initial region.

The proper expansion rate of this gas, in units of the Hubble rate, is 1.0003993 under QUMOND and 1.0000544 under Newtonian gravity. Both values exceed unity. The [mass in a fixed comoving region](../g451_translation_1898963/README.md) can therefore decrease while the total tagged mass stays constant. The check on the 99 per cent tracer cut appears under `core` in the same file.
