# Uniform QUMOND gas evolution through the first failed transport update

Grammar 1774871 (../peak_retry_replay_b1774790) evolved 256³ cells through
311 steps at a fixed code timestep of 0.085, reaching a = 0.02003385347.
Job 1774872 matched the first 310 accepted steps to the earlier run.
At logged precision the RMS force, gas energy and minimum internal energy
density agreed at every common step. These comparisons precede the retry.

On update 311 (zero-based index 310), one cell had negative internal energy
density after transport. The minimum changed from 5.99947e-15 before transport
to −5.23294e-14 in the rejected trial. Repeating the full level at the same
timestep with zero slopes and HLLC gave a minimum of 8.26549e-15 in code
units, matching the independent local flux reconstruction at logged precision.
The retry used no thermal energy injection. The largest normalized imbalance
reported by the transport check across all trials was 2.09e-19.

The run produced no snapshots, stars or sinks. The whole level incurred extra
numerical diffusion on the retry. This test does not bound that effect on a
galaxy, test AMR interfaces, or establish stability beyond the retry. Compare
the half-step run over the same expansion interval before extrapolating.
