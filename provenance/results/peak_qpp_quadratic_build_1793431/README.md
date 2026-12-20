# QUMOND initial guesses on a regular time grid

Grammar 1793431 built revision 3cfd1e72 with the qmpi19 options.
The two fixed-epoch fixtures passed with and without the FFT
preconditioner. Each invocation also tested a pair of quadratic
time histories. It checked the first secant prediction, the first
quadratic correction, a change in step size and a gap in the history.
The coordinate tests passed through level 24.

The epoch files contain the PASS lines from the original logs.
The full build manifest in build.sha256 refers to the GPFS build
directory. These tests do not measure speed or force errors in the
evolving zoom. Job 1793447 compares those against job 1793174.
