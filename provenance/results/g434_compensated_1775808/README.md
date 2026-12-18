# Gas contrast on equal baryon mass scales in LCDM and QUMOND

Grammar 1775808 used LCDM snapshots 1765207 and 1765633 and QUMOND
snapshots 1764616 and 1765622. They span z = 94.52 to 85.87.
The [baryon-only control](../g434_compensated_1775802/) describes
the estimator. Here comparison_rms denotes LCDM. We checked that
both refinement masks and coordinates match. We also reproduced
the integrated gas mass changes in the original region for both
models. The two runs use the same nominal box size and baryon
density parameter for the radius calculation. Using the stored
header values in 1775802 changes the QUMOND RMS by about 1e-8
in relative terms.

| Baryon mass (solar masses) | QUMOND RMS | LCDM RMS | QUMOND / LCDM | Spatial correlation |
|---:|---:|---:|---:|---:|
| 1e9 | 1.148e-6 | 0.002154 | 0.000533 | 0.00047 |
| 1e10 | 2.445e-6 | 0.001896 | 0.001289 | 0.00335 |
| 1e11 | 5.355e-6 | 0.001536 | 0.003487 | −0.01123 |

These are RMS values of the time difference of the inner minus
outer mean gas contrast across the periodic box. The LCDM endpoints
come from separate integrations with CDM particles. Initial transfer
functions, expansion, matter content and numerical settings also
differ. A large ratio to the Newtonian baryon control can coexist
with a very small ratio to LCDM. This measures early gas redistribution.
It does not predict the later abundance of discs or their RAR.
