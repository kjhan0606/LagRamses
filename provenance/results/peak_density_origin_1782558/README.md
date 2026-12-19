# Sensitivity to the numerical settings of lagCAMB

Grammar 1782558 repeated [1782549](../peak_density_origin_1782549/) and
changed only the signed density transfer in the baryon-only reconstruction
through k = 4.021 h/Mpc. The three archived z = 99 tables come from
1758428 and use the same GR model and realization. Each row measures the
change relative to the reconstruction with the production input table,
divided by the corresponding zoom field norm.

| Case | Samples per ln k | Tolerance boost | Requested kmax per Mpc | Centered change | Detrended change |
|---|---:|---:|---:|---:|---:|
| coarse_fixed | 256 | 1.0 | 638.75 | 4.38e−4 | 1.72e−3 |
| fine | 512 | 1.0 | 640 | 3.28e−5 | 8.75e−4 |
| fine_tighter | 512 | 1.2 | 640 | 3.28e−5 | 8.75e−4 |

For all three tables the relative error against the measured centered
density field is below 0.00064 and the detrended error below 0.0079.
The spread measures sensitivity within this family. It does not bound
common errors, verify the short waves or validate the choice of cosmology.
For Paper IV, name the GR seed explicitly when attributing any subsequent
difference in structure growth to the model pair.
