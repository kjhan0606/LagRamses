# Spatial and mean thermal differences in the matched Group 434 runs

Grammar job 1765931 compared the three checksummed checkpoints at
z = 94.522 on the same native periodic AMR geometry. The reference
is QUMOND job 1764616 with timestep cap 0.085. Job 1765335 uses
0.170 for the final common interval. Newtonian baryon-only job
1765503 uses the finer interval. The analysis wrote no snapshots.

In each matched cell use the difference in natural logarithm of
specific internal energy (u). Split the difference into
((\gamma-1)\Delta\ln\rho) and the entropy proxy
(\Delta\ln(u/\rho^{\gamma-1})), with gamma = 5/3.
The compression term is a field identity for an ideal gas, not a
measured history of compressive heating along a trajectory. Report
both the complete volume-weighted RMS and the RMS about the
volume-weighted mean in each region.

|Field|Zoom total timestep/gravity RMS ratio|Zoom mean-subtracted ratio|Outside mean-subtracted ratio|
|---|---:|---:|---:|
|Log specific internal energy|5.833|0.00183|0.00290|
|Compression term|0.000220|0.000443|0.000174|
|Log entropy proxy|377.1|0.0911|0.1814|

For log internal energy in the zoom, the coarse-to-fine change
has mean 1.277e-4 and a spatial RMS of 1.121e-8. The mean
carries more than 0.99999999 of the squared RMS. Its origin is
not isolated by the endpoint comparison. At fixed timestep the
Newtonian-minus-QUMOND change in mean log energy is 2.101e-5.
The compression and entropy proxy terms contribute +2.134e-5
and -3.241e-7 respectively. The spatial RMS is likewise larger
for the compression term (6.231e-6) than for the entropy proxy
(9.812e-8), with a nonzero cross term between them.

After subtracting each region's sample mean, the level-10, 11,
and 12 entropy-proxy timestep-to-gravity ratios in the zoom are
0.119, 0.106, and 0.0851. The apparent aggregate value below
0.1 therefore does not establish spatial entropy convergence
on all occupied levels. Removing a mean also discards a
physical observable. The smaller spatial energy ratio does
not resolve the absolute thermal shift or determine the error
as the timestep tends to zero. See the
[matched gravity and timestep measurements](../g434_local_gravity_1765503_1765504/).
