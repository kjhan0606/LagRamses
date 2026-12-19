# Internal gravitational power on the pilot zoom

Grammar 1782802 used the recorded snapshots at a = 0.01007596192292711.
All branches cover the same tagged 128³ L14 cells starting at index 8160
on each axis. Partition this cube into contiguous blocks, subtract each
block's gas-mass-weighted mean peculiar velocity and acceleration, and
average their residual dot products over all gas mass. The analytic control
has unequal weights and oppositely directed fields. It checks invariance
under uniform velocity and acceleration offsets.

| Model | 4-cell block W/kg | 128-cell block W/kg | Unsubtracted W/kg |
|---|---:|---:|---:|
| QUMOND | 7.693e-15 | 8.400e-12 | 4.295e-8 |
| Newtonian baryon control | 8.838e-16 | 9.650e-13 | 4.459e-9 |
| ΛCDM | 1.949e-10 | 8.994e-8 | 1.542e-6 |

The 128-cell QUMOND value exceeds its Newtonian control by a factor of
8.70. The approximate quadratic width dependence motivates removing
linear gradients before interpreting this as small-scale growth.
The ΛCDM comparison also changes initial transfer functions, matter
content and expansion history. These are instantaneous snapshot products.
They do not measure integrated work, collapse, or a galaxy rotation curve.
Jobs 1782804 and 1782805 repeat the diagnostic with calibrated inputs at
the early and later matched expansion factors.
