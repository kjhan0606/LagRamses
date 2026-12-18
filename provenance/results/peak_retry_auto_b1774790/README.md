# Periodic level reset before the gravity update

The isolated diagnostic build 1774790 rejects refinement and requires
the pending state to match the old state before transport. This prevents
a reset from discarding a pending feedback contribution. If a transport
trial produces nonpositive thermal energy, all ranks repeat the entire
level with zero slopes at unchanged dt using HLLC. The second attempt
must pass. The pressure fix stays off. The gate compares each conserved
field's global change with the L1 sum of its before and after values.

Grammar 1774801 reproduced the unmodified two-step summary without a
retry. In [1774802](../peak_retry_exercise_b1774790/checks.json) the
first step repeated deliberately. Both runs used 16 ranks and tested
all 16,777,216 cells. [1774828](../peak_retry_cross_1774828/README.md)
compares the forced step with the independent saved-state implementation.
The maxima of the normalized imbalances were 1.05e-20 and 1.32e-20.
These checks exclude source updates and do not establish AMR accuracy.
The diagnostic does not change the default solver.
