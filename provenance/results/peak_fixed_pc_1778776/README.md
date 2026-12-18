# Local peculiar accelerations at fixed proper radii

Grammar 1778776 compared six snapshots at a = 0.01007596192292711.
Job 1778774 stopped when a check used a standard Mpc in the code
length formula. The cuRamses patch uses 3.08e24 cm. The new check
reproduces both recorded cgs scales to relative tolerance 1e-12.
We convert the recorded length to pc with the standard SI parsec.
Every snapshot gives 91.130691 pc per L14 cell and twice that per L13
cell. The legacy four- and eight-cell windows reproduce the archived
LCDM vectors from [1778547](../peak_cut13_localforce_1778547/).

We average L14 octets to L13 and use the same 343 comoving centres.
At each centre we subtract the mean acceleration inside 1458 proper pc
from that inside R, weighting both by (1−r²/R²)³ within each sphere
with its own radius and normalization. This cancels uniform and linear
fields. Each percentage is the norm of the vector difference across
sites divided by the L14 norm. The last column is the ratio of the L14
rms magnitudes for QUMOND and the matched Newtonian gas control.

| R (pc) | LCDM | QUMOND | Newtonian gas | Q/N |
|---:|---:|---:|---:|---:|
| 365 | 13.666% | 0.04533% | 0.00705% | 6.84376 |
| 729 | 11.435% | 0.04496% | 0.00629% | 6.84375 |
| 1000 | 10.402% | 0.04463% | 0.00583% | 6.84374 |

At 729 pc the L14 rms values in m/s² are 6.112e-13, 2.332e-17
and 3.408e-18 respectively. The gas runs share baryon-only initial
fields. LCDM includes CDM particles and different transfer functions.
The Q/N vector cosine is 0.9373, so a scalar rescaling cannot reproduce
the full field. These overlapping windows sample one early peak.
The smallest radius spans only two coarse cells. This test cannot
establish a rotation curve or a minimum converged radius in a galaxy.
