# How much does the density gauge affect the initial power of Group 451?

At redshift 99 the baryon-only model starts with weaker baryon fluctuations
than ΛCDM. Changing the density from synchronous to conformal Newtonian
gauge increases the ratio of the two expected density variances by
0.00705% on the parent lattice and 0.00789% at the finest input spacing.
The calculation holds the Newtonian baryon velocity fixed.

| Periodic lattice | Model | Change in density variance | rms correction / rms density | Normalized covariance change |
| --- | --- | ---: | ---: | ---: |
| 256³ | ΛCDM | +0.001405% | 2.965e-5 | +7.022e-6 |
| 256³ | Baryons only | +0.008456% | 4.288e-5 | +4.227e-5 |
| 8192³ | ΛCDM | +0.0005641% | 1.879e-5 | +2.892e-6 |
| 8192³ | Baryons only | +0.008456% | 4.288e-5 | +4.227e-5 |

The denominator for the variance change is the synchronous density
variance. For the covariance change we divide by the product of the
rms synchronous density contrast and rms Newtonian baryon velocity
convergence. The totals include all nonzero Fourier modes, including
Nyquist modes, of a periodic cube of side 25 comoving Mpc/h. On the
26 longest modes below 0.5 h/Mpc the ΛCDM variance increases by 0.03056%.
The totals therefore give no upper bound on individual bands.

The sums use the expected primordial power before filtering or assigning
nested grids. Each stored CAMB transfer includes the inverse square of
the wavenumber, so each product has weight proportional to k^0.965 per
mode. The 8192³ lattice represents the spacing of level 13. Neither sum
measures a particular realization over the traced patch. Both transfer
calculations use general relativity. The second supplies the input to
the subsequent QUMOND evolution. No measurement here constrains the
error in nonlinear growth or in a rotation curve.

## Gauge and velocity conventions

For baryon rest mass, equations (27a,b) of
[Ma & Bertschinger (1995)](https://arxiv.org/abs/astro-ph/9506072)
give δ_N − δ_S = 3 [F_ref / (ck)]² C_c. Here F_ref = aH/h uses the
CAMB expansion rate, k is in h/Mpc and c is in km/s.
[CAMB](https://camb.readthedocs.io/en/latest/transfer_variables.html)
computes the Newtonian CDM convergence C_c from the metric shear.
In the baryon-only solution the auxiliary velocity specifies a time
shift even at zero CDM density. Replaying CAMB with the two extra
velocity columns reproduced the archived baryon density and velocity
columns exactly. The relative rms residuals of the velocity identity
over the interval from the fundamental mode to 32 h/Mpc were 5.03e-8
for ΛCDM and 5.78e-8 for baryons alone.

## Verification

Grammar job 1919683 finished in 4,401 seconds on four CPUs. Both tests
passed in the job. No simulation fields, snapshots or backups were
written. The original [submission record](../README.md) gives the code
revision. The two compressed input tables, auxiliary CAMB transfers,
compressed replay log, job sources and [measurements](comparison.json)
are included here. The full CAMB environment and other parent files
remain on GPFS and have checksums in parents.sha256.

Run `python3 -I -B verify.py` in this directory with the Python standard
library. The check reads compressed files in memory, verifies the input
and output hashes, checks the mode counts and moment bounds, and prints
the variance changes without rerunning CAMB. For each grid the fractional
change of the variance ratio is (d_Q − d_L)/(1 + d_L), where d_Q and d_L
are the fractional variance changes for the two models.
