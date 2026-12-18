# Synchronized transport retry in the unrefined 100 Mpc/h box

Grammar 1774828 checked identical initial input hashes and effective
namelists for three two-step runs. All used 16 CPU ranks, 256³ active
cells, HLLC and a step of 0.085. The two diagnostic binaries changed
only the conservative transport sweep. They do not alter the production
executable. Both require a uniform periodic mesh.

In 1774802 the first sweep was discarded and set_unew restored the state
from uold after checking that uold and unew agreed before transport.
[1774803](../peak_parent_retry_forced_b1774791/retry.json) separately
saved and restored the active unew values. This distinction matters if
feedback modifies unew after set_unew. Neither stars nor sinks formed
here. Both builds recomputed the first sweep on all ranks using zero
slopes. Both resumed the original slopes on the next step.

The three logged minima, including the discarded trial, agreed at
reported precision. The largest normalized transport imbalance across
18 conserved fields was 1.32e-20 or less. This statistic divides the
absolute global sum of each field's change by the sum of absolute
initial and final values. It excludes gravitational work and cooling.
The copied-state run also checked pre- and post-kick minima on all
16 ranks. The accepted gas energy and rms gravity agreed between the
two implementations at the printed precision.

Relative to 1774801, which needed no retry, forcing the first retry
changed final gas energy by −1.23e−8 and rms gravity by −2.65e−7.
These are global diagnostics. They cannot bound local diffusion, verify
an AMR flux correction or establish recovery at step 311. The latter
requires a separate evolution. Only compact results and manifests are
archived. The copied-state logs remain in the Grammar run directory.
