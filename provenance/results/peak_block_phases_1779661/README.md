# Long waves explain the low initial gas variance at the selected peak

Grammar 1779661 evaluated the [periodic parent](../peak_parent_music_1772889/)
density modes on the [zoom mask](../peak_seed_blocks_1779646/) at z = 99.
The position is fixed by the initial shift. No amplitudes or offsets were
fitted. The calculation includes partial blocks and weights each child by
its marked volume. We subtract each regional mean before differencing
second moments. This avoids the cancellation that failed the numerical
check in 1779658. The same relative tolerance of 1e−6 applies to the
measured RMS in both runs. Direct summation at three points checks
the separable Fourier evaluation for each field and cutoff.

The entries below give the norm of the difference between predicted and
measured child-minus-parent contrasts, divided by the measured norm.
The lower wavelength limits are comoving. Block sizes are proper.

| Block (pc) | Q ≥12.5 Mpc/h | Q ≥3.125 Mpc/h | LCDM ≥3.125 Mpc/h |
|---:|---:|---:|---:|
| 181 | 0.1383% | 0.0656% | 100.000% |
| 362 | 0.1369% | 0.0625% | 99.999% |
| 725 | 0.1350% | 0.0580% | 99.998% |
| 1450 | 0.1325% | 0.0523% | 99.993% |

At 725 pc, the [ensemble prediction](../peak_block_transfer_1779649/)
exceeds the measured Q seed RMS. The measured RMS divided by the
ensemble value is 0.676382. The long waves alone give 0.676441 at
the 12.5 Mpc/h cutoff and 0.676379 at 3.125 Mpc/h. The offset thus
already occurs in the parent realization at this position. It requires
no rescaling in the zoom. The corresponding LCDM long waves give
only 0.67% of the measured LCDM amplitude at the shorter cutoff.

This probes the gradient of the initial density across cells. It cannot
establish small-scale collapse or the late-time RAR. The parent and
zoom share the same transfer prescription, so this test cannot detect
a common normalization error. The Q seed uses baryon-only GR.
