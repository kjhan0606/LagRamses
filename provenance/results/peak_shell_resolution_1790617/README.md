# Sensitivity of the gas density response in the first pilot zoom

Grammar 1790617 (30c1b55d) read 14 existing snapshots. It used the
earlier pilot normalization throughout the resolution and time tests.
The [calibrated comparison](../peak_paired_shells_1790573/) at the
first epoch provides a separate check on the normalization. The two
sites do not enter this table together.

Let C be the mean gas density contrast inside R minus the mean in
the shell from R to 2R. Let D = C(QUMOND) − C(Newtonian baryons)
at the same expansion factor. Both simulations use the same initial
baryon fields and expansion history within each pair. The ΛCDM
measurements in summary.json use the separate gas and CDM inputs.

| R (comoving kpc/h) | D at L14, step 8 | L13/L14, step 8 | Full/half step, L13 | D at L14, step 160 | L13/L14, step 160 |
|---:|---:|---:|---:|---:|---:|
|24.414|3.707e−13|0.741|0.872|6.302e−10|3.446|
|48.828|2.132e−12|1.225|1.139|1.162e−9|1.160|
|97.656|9.400e−12|1.053|1.022|4.425e−9|0.795|
|195.313|4.230e−11|1.048|0.993|1.779e−8|0.893|

The time test uses 8 steps of 0.0425 or 16 of 0.02125 at the first
epoch. All the differences have the same positive sign. The amplitude
at the smallest radius changes substantially with resolution. This
radius spans only two L13 or four L14 cells. Even at the largest radius
the step-160 spatial ratio differs from unity by 10.7%. Halving the
step on L13 cannot establish time convergence on L14 or at step 160.
The largest fractional change after doubling the integration order was
0.0225%. This concerns the integration of the snapshots alone.

At the first epoch the ratio of D to the initial excess differs between
the calibrated and pilot L14 runs by factors of 1.605, 1.110, 1.036
and 0.997 in order of increasing radius. In particular, the near
agreement of the signs cannot support a precise amplitude at small R.
The windows overlap. The two meshes share inputs through L13 and L14
adds shorter wavelengths. The comparison mixes sampling and numerical
effects. It is not an estimate of a formal convergence order or an
observational test of gravity.

All input and artifact checks passed on Grammar. To verify the compact
record, run `sha256sum -c artifacts.sha256` in this directory.
