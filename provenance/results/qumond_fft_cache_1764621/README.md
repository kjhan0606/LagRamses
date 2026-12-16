# Cached QUMOND prolongation on a frozen mesh

Grammar job 1764621 compares the base FFT solver from edb71f4a with the
cached prolongation geometry in 4b909d5f. The test solves on the same
290,816-leaf mesh at one and four CPU ranks. Both executables use the
MPI FFT path. The solve and frozen-field comparisons report zero
difference at the precision of the recorded fields. The four-rank
two-solve times were 0.995 and 0.973 seconds. The one-rank times were
1.810 and 1.831 seconds. Each configuration ran once.

The isolated Group 434 profiling executable built in Grammar 1764622.
The full-size replay is 1764623. The frozen mesh timings do not
establish a speedup at the Group 434 scale.
