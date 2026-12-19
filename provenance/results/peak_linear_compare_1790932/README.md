# Gas density and velocity convergence at z = 48.982

Grammar 1790932 compared the 256³ uniform parents in a 100 Mpc/h box
with [linear GR transfers](../peak_linear_epochs_1790915/) at the same
expansion factor. Both use the archived white noise. Each branch has
its own transfer function and expansion history. The table reports
RMS amplitudes divided by the corresponding linear GR amplitude, and
the real normalized Fourier inner product r. The first band spans
1 ≤ |n| < 4 or 0.06283 ≤ k < 0.25133 h/Mpc. The second spans 4 ≤ |n| < 8.

| Evolution | Band | Density ratio | r | Convergence ratio | r |
|---|---|---:|---:|---:|---:|
| ΛCDM | First | 1.011 | 0.99990 | 1.011 | 0.99988 |
| ΛCDM | Second | 1.009 | 0.99932 | 1.009 | 0.99912 |
| QUMOND | First | 3.611 | 0.98749 | 11.425 | 0.97463 |
| QUMOND | Second | 10.847 | 0.33632 | 47.528 | 0.24178 |

Despite the larger ratio, the QUMOND density RMS in the first band
is 0.00561, below the ΛCDM value of 0.0174. On the second band the weak
correlation rules out describing the difference by a simple amplitude
change. CAMB numerical sensitivity stays below 0.052% in both of these
bands across the two epochs and fields.

## Reliability and interpretation

The script checks all eight gas input files against archived hashes.
At z = 99, for 1 ≤ |n| < 32, the RMS mismatch with the original signed
input interpolation divided by its RMS is at most 1.01e-7. This tests
the file conversion. A fresh lagCAMB calculation exposes a separate
uncertainty. For the baryon-only seed at 16 ≤ |n| < 32 the two accuracy
settings differ by 77% of the fine density RMS and 84% of the fine
convergence RMS. The seed has very little power there. Avoid interpreting
large ratios to this small denominator as a physical amplification.
These measurements give no accuracy bound for the finer zoom levels.

In [modes.csv](modes.csv), epoch 0 denotes the initial field and epoch 1
the saved field. Compression is minus the comoving divergence of the
peculiar velocity in km/s per Mpc/h. Residual is the RMS of the field
difference divided by the fine GR RMS. The sensitivity column uses
the same denominator for the difference between GR settings. Both
include phase differences. Rows spanning 1 to 32 pool all four bands.

The reference includes radiation and uses CAMB's density and velocity
gauges. The hydro runs use a matter plus Λ expansion after initialization.
Pressure, mode coupling and discretization also enter. This comparison
cannot isolate the force law or test a disc rotation curve. The q
reference uses GR with baryons alone in the matter sector.

Grammar 1790952 will repeat the measurement near z = 9 after the
parent growth audit 1790865 and this early analysis succeed. It reads
the scheduled outputs and writes no snapshots.
